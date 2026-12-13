//! Compression into Zstandard frames.

use crate::bits::{rd32, rd64};
use crate::decode::{
    BLOCK_MAX, LL_BASE, LL_BITS, LL_DEFAULT, LL_DEFAULT_LOG, MAGIC, ML_BASE, ML_BITS, ML_DEFAULT,
    ML_DEFAULT_LOG, OF_DEFAULT, OF_DEFAULT_LOG,
};
use crate::fse::{self, highbit};
use crate::huf;
use core::ptr;

/// How matches are searched for.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Strategy {
    /// One hash table, one candidate per position.
    Fast,
    /// Two hash tables, of long and of short strings.
    DFast,
    /// Hash chains; take the first good match.
    Greedy,
    /// Hash chains; look one position ahead for a better match.
    Lazy,
    /// Hash chains; look two positions ahead.
    Lazy2,
}

#[derive(Clone, Copy, Debug)]
struct Params {
    window_log: u32,
    chain_log: u32,
    hash_log: u32,
    search_log: u32,
    min_match: u32,
    strategy: Strategy,
}

/// Parameters for a level, for input of a given size.
fn params(level: i32, src_len: usize) -> Params {
    use Strategy::*;
    const T: [(u32, u32, u32, u32, u32, u32, Strategy); 13] = [
        (19, 12, 13, 1, 6, 1, Fast),
        (19, 13, 14, 1, 7, 0, Fast),
        (20, 15, 16, 1, 6, 0, Fast),
        (21, 16, 17, 1, 5, 0, DFast),
        (21, 18, 18, 1, 5, 0, DFast),
        (21, 18, 19, 3, 5, 2, Greedy),
        (21, 18, 19, 3, 5, 4, Lazy),
        (21, 19, 20, 4, 5, 8, Lazy),
        (21, 19, 20, 4, 5, 16, Lazy2),
        (22, 20, 21, 4, 5, 16, Lazy2),
        (22, 21, 22, 5, 5, 16, Lazy2),
        (22, 21, 22, 6, 5, 16, Lazy2),
        (22, 22, 23, 6, 5, 32, Lazy2),
    ];
    let t = T[level.clamp(1, 12) as usize];
    let mut p = Params {
        window_log: t.0,
        chain_log: t.1,
        hash_log: t.2,
        search_log: t.3,
        min_match: t.4,
        strategy: t.6,
    };
    // Tables larger than the input are wasted.
    let need = highbit(src_len.max(64) as u32 - 1) + 1;
    p.window_log = p.window_log.min(need).max(10);
    p.hash_log = p.hash_log.min(p.window_log + 1);
    p.chain_log = p.chain_log.min(p.window_log);
    p
}

/// A match and the literals before it. `off` is the offset plus 3, or 1 to 3
/// for the first to third of the last offsets used.
#[derive(Clone, Copy)]
struct Seq {
    ll: u32,
    ml: u32,
    off: u32,
}

const fn code_table<const N: usize>(base: &[u32]) -> [u8; N] {
    let mut t = [0u8; N];
    let mut v = 0;
    let mut c = 0;
    while v < N {
        while c + 1 < base.len() && base[c + 1] as usize <= v {
            c += 1;
        }
        t[v] = c as u8;
        v += 1;
    }
    t
}

const fn ml_base0() -> [u32; 53] {
    let mut b = ML_BASE;
    let mut i = 0;
    while i < 53 {
        b[i] -= 3;
        i += 1;
    }
    b
}

static LL_CODE: [u8; 64] = code_table(&LL_BASE);
static ML_CODE: [u8; 128] = code_table(&ml_base0());

#[inline(always)]
fn ll_code(ll: u32) -> u8 {
    if ll < 64 {
        LL_CODE[ll as usize]
    } else {
        (highbit(ll) + 19) as u8
    }
}

/// The code of a match length, given the length less 3.
#[inline(always)]
fn ml_code(ml3: u32) -> u8 {
    if ml3 < 128 {
        ML_CODE[ml3 as usize]
    } else {
        (highbit(ml3) + 36) as u8
    }
}

/// Number of equal bytes at `a` and `b`, reading no further than `end`.
///
/// # Safety
/// `a..end` must be readable, and `b < a`.
#[inline(always)]
unsafe fn count(mut a: *const u8, mut b: *const u8, end: *const u8) -> usize {
    let start = a;
    let fast_end = end.wrapping_sub(7);
    while a < fast_end {
        let x = rd64(a) ^ rd64(b);
        if x != 0 {
            return a.offset_from(start) as usize + (x.trailing_zeros() >> 3) as usize;
        }
        a = a.add(8);
        b = b.add(8);
    }
    while a < end && *a == *b {
        a = a.add(1);
        b = b.add(1);
    }
    a.offset_from(start) as usize
}

const P4: u32 = 2654435761;
const P5: u64 = 889523592379;
const P6: u64 = 227718039650203;
const P7: u64 = 58295818150454627;
const P8: u64 = 0xCF1BBCDCB7A56463;

/// Hash of the first `mls` bytes of `v`, in `bits` bits.
#[inline(always)]
fn hash(v: u64, bits: u32, mls: u32) -> usize {
    (match mls {
        5 => (v << 24).wrapping_mul(P5) >> (64 - bits),
        6 => (v << 16).wrapping_mul(P6) >> (64 - bits),
        7 => (v << 8).wrapping_mul(P7) >> (64 - bits),
        8 => v.wrapping_mul(P8) >> (64 - bits),
        _ => ((v as u32).wrapping_mul(P4) >> (32 - bits)) as u64,
    }) as usize
}

/// What the entropy coder remembers from one block to the next.
struct Entropy {
    huf: huf::CTable,
    huf_ok: bool,
    ll: Box<fse::CTable>,
    of: Box<fse::CTable>,
    ml: Box<fse::CTable>,
    seq_ok: [bool; 3],
}

/// Compresses data into Zstandard frames. Reusing one value avoids
/// allocating the tables again for each call.
pub struct Compressor {
    level: i32,
    threads: usize,
    pipeline: bool,
    m: Matcher,
    c: Coder,
    /// A matcher and a coder for each thread after the first.
    more: Vec<(Matcher, Coder, Vec<u8>)>,
    /// What the first thread writes when a frame is compressed in parts.
    buf: Vec<u8>,
    pool: Option<Pool>,
}

/// Blocks in a part of a frame that one thread compresses on its own, at
/// most. Smaller parts keep the threads evenly loaded; each costs a little
/// in size where it starts.
const PART_MAX: usize = 32;

/// Finds a block's matches: the first half of compressing it.
struct Matcher {
    table_a: Vec<u32>,
    table_b: Vec<u32>,
    seqs: Vec<Seq>,
    lits: Vec<u8>,
    /// Where the last part searched here ended.
    filled: usize,
}

/// Writes a block from its literals and matches: the second half.
struct Coder {
    seqs: Vec<Seq>,
    lits: Vec<u8>,
    ent: Entropy,
    next: Entropy,
    defaults: [Box<fse::CTable>; 3],
    scratch: Vec<u8>,
    codes: [Vec<u8>; 3],
    /// The last offsets as a decoder has them after the blocks written.
    reps: [u32; 3],
}

fn new_entropy() -> Entropy {
    Entropy {
        huf: huf::CTable::new(),
        huf_ok: false,
        ll: fse::CTable::new(),
        of: fse::CTable::new(),
        ml: fse::CTable::new(),
        seq_ok: [false; 3],
    }
}

/// What the matcher hands to the coder for one block.
#[derive(Clone, Copy, Default)]
struct Found {
    at: usize,
    end: usize,
    /// 0 to store the block as it is, 1 if it is one byte repeated, 2 if
    /// there are sequences to write.
    kind: u8,
    /// The last offsets as the matcher had them before and after the block.
    before: [u32; 3],
    after: [u32; 3],
}

/// Blocks on their way from the matcher to the coder, when each has a thread.
struct Queue {
    slots: [core::cell::UnsafeCell<(Vec<Seq>, Vec<u8>, Found)>; QUEUE],
    made: core::sync::atomic::AtomicUsize,
    taken: core::sync::atomic::AtomicUsize,
}

const QUEUE: usize = 4;

// SAFETY: slot `i % QUEUE` is the matcher's while `made <= i < taken +
// QUEUE` and the coder's while `taken <= i < made`.
unsafe impl Sync for Queue {}

fn wait(spins: &mut u32) {
    *spins += 1;
    if *spins < 2000 {
        core::hint::spin_loop();
    } else {
        std::thread::yield_now();
    }
}

impl Compressor {
    /// A compressor for a level from 1 (fastest) to 12. Levels outside that
    /// range are taken as the nearest inside it.
    pub fn new(level: i32) -> Self {
        Compressor {
            level,
            threads: 1,
            pipeline: false,
            m: Matcher::new(),
            c: Coder::new(),
            more: Vec::new(),
            buf: Vec::new(),
            pool: None,
        }
    }

    /// How many threads a call may use (the default is one). With more, a
    /// frame is cut into parts of a few blocks that are compressed at the
    /// same time. The output is a little larger than one thread's, and is
    /// the same from run to run for a given number of threads.
    pub fn threads(&mut self, n: usize) -> &mut Self {
        self.threads = n.max(1);
        self
    }

    /// With two threads or more, has one thread find matches while a second
    /// writes the blocks before, instead of cutting the frame into parts.
    /// The output is then exactly one thread's.
    pub fn pipeline(&mut self, on: bool) -> &mut Self {
        self.pipeline = on;
        self
    }

    /// Compresses `src` into one frame, or several for input over 128 MiB:
    /// a frame's window is its whole content, and a streaming decoder may
    /// refuse a window larger than that.
    pub fn compress(&mut self, src: &[u8]) -> Vec<u8> {
        // Room for the worst case, so that the output never moves; memory
        // that is not written to costs nothing.
        let mut out = Vec::with_capacity(src.len() + (src.len() >> 8) + 64 + 32 * (src.len() >> 27));
        if src.is_empty() {
            self.frame(src, &mut out);
        }
        for part in src.chunks(1 << 27) {
            self.frame(part, &mut out);
        }
        out
    }

    fn frame(&mut self, src: &[u8], out: &mut Vec<u8>) {
        let p = params(self.level, src.len());
        out.extend_from_slice(&MAGIC.to_le_bytes());
        // Single segment: the window is the content, so any offset is valid.
        let n = src.len() as u64;
        if n < 256 {
            out.push(0x20);
            out.push(n as u8);
        } else if n < 65536 + 256 {
            out.push(0x60);
            out.extend_from_slice(&((n - 256) as u16).to_le_bytes());
        } else if n <= u32::MAX as u64 {
            out.push(0xA0);
            out.extend_from_slice(&(n as u32).to_le_bytes());
        } else {
            out.push(0xE0);
            out.extend_from_slice(&n.to_le_bytes());
        }
        if src.is_empty() {
            out.extend_from_slice(&[1, 0, 0]);
            return;
        }
        // The tables hold positions, with 0 for "nothing here yet". They
        // are emptied for each frame, so every entry is a position already
        // passed, and an empty slot is harmless because a candidate is
        // always compared with the input before it is used.
        let blocks = src.len().div_ceil(BLOCK_MAX);
        if self.threads >= 2 && !self.pipeline && blocks >= 4 {
            return self.parts(src, out, &p, blocks);
        }
        let (m, c) = (&mut self.m, &mut self.c);
        m.reset(&p);
        c.reset(true);
        let mut reps = [1u32, 4, 8];
        if self.threads < 2 || blocks < 2 {
            for i in 0..blocks {
                let f = m.block(src, i, &p, &mut reps);
                core::mem::swap(&mut m.seqs, &mut c.seqs);
                core::mem::swap(&mut m.lits, &mut c.lits);
                c.block(src, &f, &p, out);
            }
            return;
        }
        use core::sync::atomic::Ordering::{Acquire, Release};
        let q = Queue {
            slots: Default::default(),
            made: 0.into(),
            taken: 0.into(),
        };
        let (q, p) = (&q, &p);
        std::thread::scope(|s| {
            s.spawn(move || {
                for i in 0..blocks {
                    let mut spins = 0;
                    while q.made.load(Acquire) <= i {
                        wait(&mut spins);
                    }
                    // SAFETY: see `Queue`.
                    let slot = unsafe { &mut *q.slots[i % QUEUE].get() };
                    core::mem::swap(&mut slot.0, &mut c.seqs);
                    core::mem::swap(&mut slot.1, &mut c.lits);
                    let f = slot.2;
                    q.taken.store(i + 1, Release);
                    c.block(src, &f, p, out);
                }
            });
            for i in 0..blocks {
                let f = m.block(src, i, p, &mut reps);
                let mut spins = 0;
                while i >= q.taken.load(Acquire) + QUEUE {
                    wait(&mut spins);
                }
                // SAFETY: see `Queue`.
                let slot = unsafe { &mut *q.slots[i % QUEUE].get() };
                core::mem::swap(&mut slot.0, &mut m.seqs);
                core::mem::swap(&mut slot.1, &mut m.lits);
                slot.2 = f;
                q.made.store(i + 1, Release);
            }
        });
    }
}

impl Compressor {
    /// Compresses a frame's blocks in parts, each on one thread. A part is
    /// written so that it can follow whatever comes before it: its tables
    /// are described afresh, and its first offsets are written out in full.
    fn parts(&mut self, src: &[u8], out: &mut Vec<u8>, p: &Params, blocks: usize) {
        // As many parts for each thread as keeps a part within PART_MAX, and
        // the same number for every thread, so that none has more to do.
        let threads = self.threads.min(blocks / 2);
        let rounds = blocks.div_ceil(threads * PART_MAX);
        let per = blocks.div_ceil(threads * rounds);
        let n = blocks.div_ceil(per);
        while self.more.len() < threads - 1 {
            self.more.push((Matcher::new(), Coder::new(), Vec::new()));
        }
        // Thread `k` takes parts k, k + threads, ...: always the same ones,
        // so that what its tables hold, and so what it writes, does not
        // depend on timing.
        // Each thread writes its parts one after another into a buffer it
        // keeps from call to call, and returns where each ends.
        let run = |m: &mut Matcher, c: &mut Coder, o: &mut Vec<u8>, k: usize| -> Vec<usize> {
            m.reset(p);
            o.clear();
            let mut outs = Vec::new();
            for part in (k..n).step_by(threads) {
                let (b0, b1) = (part * per, ((part + 1) * per).min(blocks));
                let bytes = (b1 * BLOCK_MAX).min(src.len()) - b0 * BLOCK_MAX;
                o.reserve(bytes + (bytes >> 8) + 64);
                c.reset(part == 0);
                if part > 0 {
                    // The small tables are emptied: what they hold from
                    // this thread's last part is far back, and following
                    // it there costs more in time than it finds. Chains
                    // are left, since they are not followed that far.
                    if p.strategy < Strategy::Greedy && part >= threads {
                        m.reset(p);
                    }
                    m.prime(src, b0 * BLOCK_MAX, p);
                }
                m.filled = (b1 * BLOCK_MAX).min(src.len());
                let mut reps = [1u32, 4, 8];
                for i in b0..b1 {
                    let f = m.block(src, i, p, &mut reps);
                    core::mem::swap(&mut m.seqs, &mut c.seqs);
                    core::mem::swap(&mut m.lits, &mut c.lits);
                    c.block(src, &f, p, o);
                }
                outs.push(o.len());
            }
            outs
        };
        // The parts are then put together in order, each thread copying
        // its own: where they go is known only once all are written, and
        // for data that compresses little one thread would spend as long
        // on copying as the rest took.
        use std::sync::atomic::{AtomicUsize, Ordering::{Acquire, Release}};
        use std::sync::{Mutex, OnceLock};
        struct To(*mut u8);
        // SAFETY: the threads write to ranges that do not overlap.
        unsafe impl Sync for To {}
        unsafe impl Send for To {}
        let ends: Vec<Mutex<Vec<usize>>> = (0..threads).map(|_| Mutex::new(Vec::new())).collect();
        let written = AtomicUsize::new(0);
        // `None` if the parts will not be put together, because a thread
        // panicked.
        let place: OnceLock<Option<(Vec<usize>, To)>> = OnceLock::new();
        let failed = std::sync::atomic::AtomicBool::new(false);
        let failed = &failed;
        // Counts a thread as having written its parts, however it ended.
        struct Written<'a>(&'a AtomicUsize, &'a std::sync::atomic::AtomicBool);
        impl Drop for Written<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    self.1.store(true, Release);
                }
                self.0.fetch_add(1, Release);
            }
        }
        // Lets the other threads go if this one does not get as far as
        // saying where the parts go.
        struct Place<'a>(&'a OnceLock<Option<(Vec<usize>, To)>>);
        impl Drop for Place<'_> {
            fn drop(&mut self) {
                let _ = self.0.set(None);
            }
        }
        let (run, ends, written, place) = (&run, &ends, &written, &place);
        let copy = move |o: &[u8], k: usize| {
            let mut spins = 0;
            let (starts, to) = loop {
                match place.get() {
                    Some(Some(v)) => break v,
                    Some(None) => return,
                    None => wait(&mut spins),
                }
            };
            let ends = ends[k].lock().unwrap();
            for (i, &end) in ends.iter().enumerate() {
                let from = if i == 0 { 0 } else { ends[i - 1] };
                // SAFETY: room for all the parts was reserved, and this
                // one has its own place in it.
                unsafe {
                    ptr::copy_nonoverlapping(o.as_ptr().add(from), to.0.add(starts[k + i * threads]), end - from)
                };
            }
        };
        let pool = self.pool.take().filter(|pl| pl.size() >= threads - 1).unwrap_or_else(|| Pool::new(self.threads - 1));
        let (m, c, buf, more) = (&mut self.m, &mut self.c, &mut self.buf, &mut self.more);
        let jobs: Vec<Box<dyn FnOnce() + Send + '_>> = more[..threads - 1]
            .iter_mut()
            .enumerate()
            .map(|(j, (m, c, o))| {
                Box::new(move || {
                    {
                        let _w = Written(written, failed);
                        *ends[j + 1].lock().unwrap() = run(m, c, o, j + 1);
                    }
                    copy(o, j + 1);
                }) as Box<dyn FnOnce() + Send + '_>
            })
            .collect();
        let total = pool.run(jobs, || {
            let _p = Place(place);
            *ends[0].lock().unwrap() = run(m, c, buf, 0);
            let mut spins = 0;
            while written.load(Acquire) < threads - 1 {
                wait(&mut spins);
            }
            assert!(!failed.load(Acquire), "a compression thread panicked");
            let mut starts = vec![0usize; n + 1];
            for part in 0..n {
                let e = ends[part % threads].lock().unwrap();
                let i = part / threads;
                starts[part + 1] = starts[part] + e[i] - if i == 0 { 0 } else { e[i - 1] };
            }
            let total = starts[n];
            out.reserve(total);
            // SAFETY: inside what was just reserved.
            let to = To(unsafe { out.as_mut_ptr().add(out.len()) });
            let _ = place.set(Some((starts, to)));
            copy(buf, 0);
            total
        });
        self.pool = Some(pool);
        // SAFETY: every byte up to here has been written.
        unsafe { out.set_len(out.len() + total) };
    }
}

/// Threads that wait for work, so that a call does not have to start any.
struct Pool {
    work: Vec<std::sync::mpsc::Sender<Box<dyn FnOnce() + Send>>>,
    done: std::sync::mpsc::Receiver<()>,
}

impl Pool {
    fn new(n: usize) -> Self {
        let (tell, done) = std::sync::mpsc::channel();
        let work = (0..n)
            .map(|_| {
                let (tx, rx) = std::sync::mpsc::channel::<Box<dyn FnOnce() + Send>>();
                let tell = tell.clone();
                std::thread::spawn(move || {
                    // Ends when the pool, and with it the sender, is dropped.
                    while let Ok(job) = rx.recv() {
                        // Whether the job ran to its end or not, say so.
                        struct Tell<'a>(&'a std::sync::mpsc::Sender<()>);
                        impl Drop for Tell<'_> {
                            fn drop(&mut self) {
                                let _ = self.0.send(());
                            }
                        }
                        let _t = Tell(&tell);
                        job();
                    }
                });
                tx
            })
            .collect();
        Pool { work, done }
    }

    fn size(&self) -> usize {
        self.work.len()
    }

    /// Runs each job on a thread of the pool and `here` on this one, and
    /// returns when all are over.
    fn run<'a, R>(&self, jobs: Vec<Box<dyn FnOnce() + Send + 'a>>, here: impl FnOnce() -> R) -> R {
        // Waits for the jobs even if `here` panics: they borrow from the
        // caller, who must not go on before they are over.
        struct Wait<'p>(&'p Pool, usize);
        impl Drop for Wait<'_> {
            fn drop(&mut self) {
                for _ in 0..self.1 {
                    let _ = self.0.done.recv();
                }
            }
        }
        assert!(jobs.len() <= self.work.len());
        let mut w = Wait(self, 0);
        for (tx, job) in self.work.iter().zip(jobs) {
            // SAFETY: `w` keeps this call from returning before the job
            // is over, so what the job borrows outlives it.
            let job: Box<dyn FnOnce() + Send + 'static> = unsafe { core::mem::transmute(job) };
            tx.send(job).expect("a pool thread is gone");
            w.1 += 1;
        }
        here()
    }
}

impl Matcher {
    fn new() -> Self {
        Matcher { table_a: Vec::new(), table_b: Vec::new(), seqs: Vec::new(), lits: Vec::new(), filled: 0 }
    }

    /// Empties the tables, for a new frame.
    fn reset(&mut self, p: &Params) {
        self.filled = 0;
        self.table_a.clear();
        self.table_a.resize(1 << p.hash_log, 0);
        self.table_b.clear();
        if p.strategy != Strategy::Fast {
            self.table_b.resize(1 << p.chain_log, 0);
        }
    }

    /// Puts the positions shortly before `start` into the tables, as they
    /// would be had the blocks before been searched here.
    fn prime(&mut self, src: &[u8], start: usize, p: &Params) {
        let span = match p.strategy {
            Strategy::Fast => BLOCK_MAX,
            Strategy::DFast => 2 * BLOCK_MAX,
            _ => 4 * BLOCK_MAX,
        };
        // Not what is in the tables already: a chain would loop.
        let from = start.saturating_sub(span).max(self.filled).max(1);
        let base = src.as_ptr();
        let a = self.table_a.as_mut_ptr();
        let b = self.table_b.as_mut_ptr();
        // SAFETY: a part has more than eight bytes, so each position read
        // is inside `src`; hashes index inside their tables.
        unsafe {
            match p.strategy {
                Strategy::Fast => {
                    let mls = if (5..=7).contains(&p.min_match) { p.min_match } else { 4 };
                    for at in from..start {
                        *a.add(hash(rd64(base.add(at)), p.hash_log, mls)) = at as u32;
                    }
                }
                Strategy::DFast => {
                    let mls = if (5..=7).contains(&p.min_match) { p.min_match } else { 4 };
                    for at in from..start {
                        let v = rd64(base.add(at));
                        *a.add(hash(v, p.hash_log, 8)) = at as u32;
                        *b.add(hash(v, p.chain_log, mls)) = at as u32;
                    }
                }
                _ => {
                    let mls = p.min_match.clamp(4, 6);
                    let cmask = (1usize << p.chain_log) - 1;
                    for at in from..start {
                        let h = hash(rd64(base.add(at)), p.hash_log, mls);
                        *b.add(at & cmask) = *a.add(h);
                        *a.add(h) = at as u32;
                    }
                }
            }
        }
    }

    /// Finds the matches of block `i`. `reps` are the last offsets used,
    /// and are carried on whatever becomes of the block.
    fn block(&mut self, src: &[u8], i: usize, p: &Params, reps: &mut [u32; 3]) -> Found {
        let at = i * BLOCK_MAX;
        let end = (at + BLOCK_MAX).min(src.len());
        let size = end - at;
        let block = &src[at..end];
        let mut f = Found { at, end, kind: 0, before: *reps, after: *reps };
        if size >= 4 && at > 0 && block.iter().all(|&b| b == block[0]) {
            // (A decoder older than 1.4 cannot take a first block of this
            // kind, so the first is never written this way.)
            f.kind = 1;
        } else if size >= 16 {
            self.seqs.clear();
            self.lits.clear();
            // A match is at least 4 bytes; literals are copied 16 bytes at
            // a time.
            self.seqs.reserve(BLOCK_MAX / 4 + 8);
            self.lits.reserve(BLOCK_MAX + 32);
            #[cfg(feature = "prof")]
            let t0 = unsafe { core::arch::x86_64::_rdtsc() };
            // SAFETY: `at..end` is inside `src`.
            unsafe {
                match p.strategy {
                    Strategy::Fast => match p.min_match {
                        5 => self.find_fast::<5>(src, at, end, p, reps),
                        6 => self.find_fast::<6>(src, at, end, p, reps),
                        7 => self.find_fast::<7>(src, at, end, p, reps),
                        _ => self.find_fast::<4>(src, at, end, p, reps),
                    },
                    Strategy::DFast => match p.min_match {
                        5 => self.find_dfast::<5>(src, at, end, p, reps),
                        6 => self.find_dfast::<6>(src, at, end, p, reps),
                        7 => self.find_dfast::<7>(src, at, end, p, reps),
                        _ => self.find_dfast::<4>(src, at, end, p, reps),
                    },
                    _ => self.find_lazy(src, at, end, p, reps),
                }
            }
            #[cfg(feature = "prof")]
            crate::decode::PROF[0].fetch_add(unsafe { core::arch::x86_64::_rdtsc() } - t0, std::sync::atomic::Ordering::Relaxed);
            f.kind = 2;
            f.after = *reps;
        }
        f
    }

    /// Records a match of `ml` bytes at `ip`, after the literals from
    /// `anchor`.
    ///
    /// # Safety
    /// 16 bytes past `ip` must be readable. The caller has reserved room for
    /// a block's worth of literals and sequences.
    #[inline(always)]
    unsafe fn emit(&mut self, base: *const u8, anchor: usize, ip: usize, off: u32, ml: usize) {
        let ll = ip - anchor;
        let at = self.lits.len();
        let d = self.lits.as_mut_ptr().add(at);
        let s = base.add(anchor);
        ptr::copy_nonoverlapping(s, d, 16);
        if ll > 16 {
            let mut k = 16;
            while k < ll {
                ptr::copy_nonoverlapping(s.add(k), d.add(k), 16);
                k += 16;
            }
        }
        self.lits.set_len(at + ll);
        let n = self.seqs.len();
        debug_assert!(n < self.seqs.capacity());
        self.seqs.as_mut_ptr().add(n).write(Seq { ll: ll as u32, ml: ml as u32, off });
        self.seqs.set_len(n + 1);
    }

    /// One hash table. `reps` are the last offsets used, updated on return.
    /// Two positions are looked up at a time, and the last offset is tried
    /// at the one after them.
    unsafe fn find_fast<const MLS: u32>(&mut self, src: &[u8], start: usize, end: usize, p: &Params, reps: &mut [u32; 3]) {
        let base = src.as_ptr();
        let iend = base.add(end);
        let hlog = p.hash_log;
        let table = self.table_a.as_mut_ptr();
        // No match starts in the last 16 bytes, so reads are in bounds.
        let limit = end.saturating_sub(16).max(start);
        let mut ip = start + (start == 0) as usize;
        let mut anchor = start;
        let (mut r1, mut r2) = (reps[0] as usize, reps[1] as usize);
        let (mut save1, mut save2) = (0, 0);
        if r2 > ip {
            save2 = r2;
            r2 = 0;
        }
        if r1 > ip {
            save1 = r1;
            r1 = 0;
        }
        while ip < limit {
            let v0 = rd64(base.add(ip));
            let h0 = hash(v0, hlog, MLS);
            let m0 = *table.add(h0) as usize;
            *table.add(h0) = ip as u32;
            let v1 = rd64(base.add(ip + 1));
            let h1 = hash(v1, hlog, MLS);
            let m1 = *table.add(h1) as usize;
            *table.add(h1) = (ip + 1) as u32;
            let (ml, off);
            if r1 != 0 && rd32(base.add(ip + 2)) == rd32(base.add(ip + 2 - r1)) {
                ip += 2;
                let mut len = 4 + count(base.add(ip + 4), base.add(ip + 4 - r1), iend);
                if *base.add(ip - 1) == *base.add(ip - 1 - r1) {
                    ip -= 1;
                    len += 1;
                }
                ml = len;
                off = 1;
            } else {
                let mut m;
                if rd32(base.add(m0)) == v0 as u32 {
                    m = m0;
                } else if rd32(base.add(m1)) == v1 as u32 {
                    m = m1;
                    ip += 1;
                } else {
                    ip += 2 + ((ip - anchor) >> 7);
                    continue;
                }
                let mut len = 4 + count(base.add(ip + 4), base.add(m + 4), iend);
                while ip > anchor && m > 0 && *base.add(ip - 1) == *base.add(m - 1) {
                    ip -= 1;
                    m -= 1;
                    len += 1;
                }
                ml = len;
                r2 = r1;
                r1 = ip - m;
                off = r1 as u32 + 3;
            }
            self.emit(base, anchor, ip, off, ml);
            let from = ip;
            ip += ml;
            anchor = ip;
            if ip < limit {
                *table.add(hash(rd64(base.add(from + 2)), hlog, MLS)) = (from + 2) as u32;
                *table.add(hash(rd64(base.add(ip - 2)), hlog, MLS)) = (ip - 2) as u32;
                while ip < limit && r2 != 0 && rd32(base.add(ip)) == rd32(base.add(ip - r2)) {
                    let len = 4 + count(base.add(ip + 4), base.add(ip + 4 - r2), iend);
                    core::mem::swap(&mut r1, &mut r2);
                    *table.add(hash(rd64(base.add(ip)), hlog, MLS)) = ip as u32;
                    self.emit(base, ip, ip, 1, len);
                    ip += len;
                    anchor = ip;
                }
            }
        }
        self.lits.extend_from_slice(&src[anchor..end]);
        reps[0] = if r1 != 0 { r1 as u32 } else { save1 as u32 };
        reps[1] = if r2 != 0 { r2 as u32 } else { save2 as u32 };
    }

    /// Two hash tables: one of 8-byte strings, one of shorter ones.
    unsafe fn find_dfast<const MLS: u32>(&mut self, src: &[u8], start: usize, end: usize, p: &Params, reps: &mut [u32; 3]) {
        let base = src.as_ptr();
        let iend = base.add(end);
        let (hl, hs, mls) = (p.hash_log, p.chain_log, MLS);
        let long = self.table_a.as_mut_ptr();
        let short = self.table_b.as_mut_ptr();
        let limit = end.saturating_sub(16).max(start);
        let mut ip = start + (start == 0) as usize;
        let mut anchor = start;
        let (mut r1, mut r2) = (reps[0] as usize, reps[1] as usize);
        let (mut save1, mut save2) = (0, 0);
        if r2 > ip {
            save2 = r2;
            r2 = 0;
        }
        if r1 > ip {
            save1 = r1;
            r1 = 0;
        }
        'scan: while ip < limit {
            let v = rd64(base.add(ip));
            let (h8, h5) = (hash(v, hl, 8), hash(v, hs, mls));
            let ml_at = *long.add(h8) as usize;
            let ms_at = *short.add(h5) as usize;
            *long.add(h8) = ip as u32;
            *short.add(h5) = ip as u32;
            let (ml, off);
            'found: {
                if r1 != 0 && rd32(base.add(ip + 1)) == rd32(base.add(ip + 1 - r1)) {
                    ip += 1;
                    ml = 4 + count(base.add(ip + 4), base.add(ip + 4 - r1), iend);
                    off = 1;
                    break 'found;
                }
                let mut m;
                let mut len;
                if rd64(base.add(ml_at)) == v {
                    m = ml_at;
                    len = 8 + count(base.add(ip + 8), base.add(m + 8), iend);
                } else if rd32(base.add(ms_at)) == v as u32 {
                    // A short match here; a long one may start one byte on.
                    let v1 = rd64(base.add(ip + 1));
                    let h = hash(v1, hl, 8);
                    let m3 = *long.add(h) as usize;
                    *long.add(h) = (ip + 1) as u32;
                    if rd64(base.add(m3)) == v1 {
                        ip += 1;
                        m = m3;
                        len = 8 + count(base.add(ip + 8), base.add(m + 8), iend);
                    } else {
                        m = ms_at;
                        len = 4 + count(base.add(ip + 4), base.add(m + 4), iend);
                    }
                } else {
                    ip += ((ip - anchor) >> 8) + 1;
                    continue 'scan;
                }
                while ip > anchor && m > 0 && *base.add(ip - 1) == *base.add(m - 1) {
                    ip -= 1;
                    m -= 1;
                    len += 1;
                }
                ml = len;
                r2 = r1;
                r1 = ip - m;
                off = r1 as u32 + 3;
            }
            self.emit(base, anchor, ip, off, ml);
            let from = ip;
            ip += ml;
            anchor = ip;
            if ip < limit {
                let v = rd64(base.add(from + 2));
                *long.add(hash(v, hl, 8)) = (from + 2) as u32;
                *short.add(hash(v, hs, mls)) = (from + 2) as u32;
                *long.add(hash(rd64(base.add(ip - 2)), hl, 8)) = (ip - 2) as u32;
                *short.add(hash(rd64(base.add(ip - 1)), hs, mls)) = (ip - 1) as u32;
                while ip < limit && r2 != 0 && rd32(base.add(ip)) == rd32(base.add(ip - r2)) {
                    let len = 4 + count(base.add(ip + 4), base.add(ip + 4 - r2), iend);
                    core::mem::swap(&mut r1, &mut r2);
                    let v = rd64(base.add(ip));
                    *short.add(hash(v, hs, mls)) = ip as u32;
                    *long.add(hash(v, hl, 8)) = ip as u32;
                    self.emit(base, ip, ip, 1, len);
                    ip += len;
                    anchor = ip;
                }
            }
        }
        self.lits.extend_from_slice(&src[anchor..end]);
        reps[0] = if r1 != 0 { r1 as u32 } else { save1 as u32 };
        reps[1] = if r2 != 0 { r2 as u32 } else { save2 as u32 };
    }

    /// Hash chains, with a look ahead of 0, 1 or 2 positions for a better
    /// match before one is taken.
    unsafe fn find_lazy(&mut self, src: &[u8], start: usize, end: usize, p: &Params, reps: &mut [u32; 3]) {
        let base = src.as_ptr();
        let iend = base.add(end);
        let (hlog, clog) = (p.hash_log, p.chain_log);
        let mls = p.min_match.clamp(4, 6);
        let head = self.table_a.as_mut_ptr();
        let chain = self.table_b.as_mut_ptr();
        let cmask = (1usize << clog) - 1;
        let attempts = 1usize << p.search_log;
        let depth = match p.strategy {
            Strategy::Greedy => 0,
            Strategy::Lazy => 1,
            _ => 2,
        };
        let limit = end.saturating_sub(16).max(start);
        let mut ip = start + (start == 0) as usize;
        let mut anchor = start;
        // Positions before this one are in the chains.
        let mut filled = start;
        let (mut r1, mut r2) = (reps[0] as usize, reps[1] as usize);
        let (mut save1, mut save2) = (0, 0);
        if r2 > ip {
            save2 = r2;
            r2 = 0;
        }
        if r1 > ip {
            save1 = r1;
            r1 = 0;
        }
        // Gain of a match: four bits a byte, less the cost of its offset.
        // Longest match at `at` by walking the chain. Returns (length,
        // offset), with length 0 if there is none of at least 4 bytes.
        macro_rules! search {
            ($at:expr) => {{
                let at: usize = $at;
                while filled < at {
                    let h = hash(rd64(base.add(filled)), hlog, mls);
                    *chain.add(filled & cmask) = *head.add(h);
                    *head.add(h) = filled as u32;
                    filled += 1;
                }
                let lowest = at.saturating_sub(cmask);
                let v = rd32(base.add(at));
                let mut m = *head.add(hash(rd64(base.add(at)), hlog, mls)) as usize;
                let (mut best, mut best_off) = (3usize, 0usize);
                let mut tries = attempts;
                while m < at && m >= lowest && tries > 0 {
                    // A longer match must agree at the byte after the best.
                    if rd32(base.add(m)) == v && *base.add(m + best) == *base.add(at + best) {
                        let len = 4 + count(base.add(at + 4), base.add(m + 4), iend);
                        if len > best {
                            best = len;
                            best_off = at - m;
                            if at + len >= end {
                                break;
                            }
                        }
                    }
                    if m == 0 {
                        break;
                    }
                    m = *chain.add(m & cmask) as usize;
                    tries -= 1;
                }
                if best > 3 {
                    (best, best_off)
                } else {
                    (0, 0)
                }
            }};
        }
        while ip < limit {
            // The last offset, one byte on, is tried first.
            let (mut ml, mut off, mut at) = (0usize, 0usize, ip);
            if r1 != 0 && rd32(base.add(ip + 1)) == rd32(base.add(ip + 1 - r1)) {
                ml = 4 + count(base.add(ip + 5), base.add(ip + 5 - r1), iend);
                at = ip + 1;
                if depth == 0 {
                    self.emit(base, anchor, at, 1, ml);
                    ip = at + ml;
                    anchor = ip;
                    continue;
                }
            }
            {
                let (len, o) = search!(ip);
                if len > ml {
                    (ml, off, at) = (len, o, ip);
                }
            }
            if ml < 4 {
                ip += ((ip - anchor) >> 8) + 1;
                continue;
            }
            // Look ahead for something better.
            let mut d = 0;
            while d < depth && ip + 1 < limit {
                ip += 1;
                d += 1;
                let gain = |ml: usize, off: usize| (ml * 4) as i64 - highbit(off as u32 + 4) as i64;
                let mut better = false;
                if off != 0 && r1 != 0 && rd32(base.add(ip)) == rd32(base.add(ip - r1)) {
                    let len = 4 + count(base.add(ip + 4), base.add(ip + 4 - r1), iend);
                    if (len * 3) as i64 > (ml * 3) as i64 - highbit(off as u32 + 4) as i64 + 1 {
                        (ml, off, at) = (len, 0, ip);
                        better = true;
                    }
                }
                let (len, o) = search!(ip);
                if len >= 4 && gain(len, o) > gain(ml, off) + 4 + 3 * (d as i64 - 1) {
                    (ml, off, at) = (len, o, ip);
                    better = true;
                }
                if better {
                    d = 0;
                }
            }
            let mut ip2 = at;
            let code;
            if off != 0 {
                let mut m = ip2 - off;
                while ip2 > anchor && m > 0 && *base.add(ip2 - 1) == *base.add(m - 1) {
                    ip2 -= 1;
                    m -= 1;
                    ml += 1;
                }
                r2 = r1;
                r1 = off;
                code = off as u32 + 3;
            } else {
                code = 1;
            }
            self.emit(base, anchor, ip2, code, ml);
            ip = ip2 + ml;
            anchor = ip;
            while ip < limit && r2 != 0 && rd32(base.add(ip)) == rd32(base.add(ip - r2)) {
                let len = 4 + count(base.add(ip + 4), base.add(ip + 4 - r2), iend);
                core::mem::swap(&mut r1, &mut r2);
                self.emit(base, ip, ip, 1, len);
                ip += len;
                anchor = ip;
            }
        }
        // Keep the chains complete for the next block.
        let stop = end.saturating_sub(8);
        while filled < stop {
            let h = hash(rd64(base.add(filled)), hlog, mls);
            *chain.add(filled & cmask) = *head.add(h);
            *head.add(h) = filled as u32;
            filled += 1;
        }
        self.lits.extend_from_slice(&src[anchor..end]);
        reps[0] = if r1 != 0 { r1 as u32 } else { save1 as u32 };
        reps[1] = if r2 != 0 { r2 as u32 } else { save2 as u32 };
    }

}

impl Coder {
    fn new() -> Self {
        let mut d = [fse::CTable::new(), fse::CTable::new(), fse::CTable::new()];
        d[0].build(&LL_DEFAULT, LL_DEFAULT_LOG);
        d[1].build(&OF_DEFAULT, OF_DEFAULT_LOG);
        d[2].build(&ML_DEFAULT, ML_DEFAULT_LOG);
        Coder {
            seqs: Vec::new(),
            lits: Vec::new(),
            ent: new_entropy(),
            next: new_entropy(),
            defaults: d,
            scratch: Vec::new(),
            codes: [Vec::new(), Vec::new(), Vec::new()],
            reps: [1, 4, 8],
        }
    }

    /// Forgets the tables of the blocks before. `first` says whether what
    /// is written next starts a frame; if not, the decoder's last offsets
    /// are not known here, and zero stands for that: it is no offset, so
    /// nothing is written as a repeat of it.
    fn reset(&mut self, first: bool) {
        self.ent.huf_ok = false;
        self.ent.seq_ok = [false; 3];
        self.reps = if first { [1, 4, 8] } else { [0; 3] };
    }

    /// Writes a block whose literals and sequences are in `self`.
    fn block(&mut self, src: &[u8], f: &Found, p: &Params, out: &mut Vec<u8>) {
        let block = &src[f.at..f.end];
        let size = block.len();
        let last = (f.end == src.len()) as u32;
        let header = out.len();
        out.extend_from_slice(&[0, 0, 0]);
        let mut kind = 0; // as it is
        if f.kind == 1 {
            out.push(block[0]);
            kind = 1;
        } else if f.kind == 2 {
            // The matcher wrote its offsets for a decoder that has read
            // every block before this one. One that was stored as it is
            // left the decoder's last offsets where they were.
            let after = if f.before[..2] == self.reps[..2] { f.after } else { self.recode(f.before) };
            let before = out.len();
            if self.entropy(out, size, p) {
                kind = 2;
                self.reps = after;
                core::mem::swap(&mut self.ent, &mut self.next);
            } else {
                out.truncate(before);
            }
        }
        if kind == 0 {
            out.extend_from_slice(block);
        }
        let stored = if kind == 1 { size } else { out.len() - header - 3 };
        let h = last | kind << 1 | (stored as u32) << 3;
        out[header..header + 3].copy_from_slice(&h.to_le_bytes()[..3]);
    }

    /// Rewrites the offsets of sequences found with `from` as the last
    /// offsets for a decoder whose last offsets are `self.reps`. Returns
    /// what the decoder's will be after them.
    fn recode(&mut self, from: [u32; 3]) -> [u32; 3] {
        let (mut f1, mut f2) = (from[0], from[1]);
        let (mut d1, mut d2) = (self.reps[0], self.reps[1]);
        for s in &mut self.seqs {
            // The matchers write an offset, or 1 for the last one (after
            // literals) or the one before it (after none).
            let real;
            if s.off > 3 {
                real = s.off - 3;
                f2 = f1;
                f1 = real;
            } else if s.ll > 0 {
                real = f1;
            } else {
                real = f2;
                core::mem::swap(&mut f1, &mut f2);
            }
            if s.ll > 0 && real == d1 {
                s.off = 1;
            } else if real == d2 {
                s.off = if s.ll > 0 { 2 } else { 1 };
                core::mem::swap(&mut d1, &mut d2);
            } else {
                s.off = real + 3;
                d2 = d1;
                d1 = real;
            }
        }
        [d1, d2, self.reps[2]]
    }

    /// Writes the block's literals and sequences. Returns false if that
    /// would not be smaller than the block itself.
    fn entropy(&mut self, out: &mut Vec<u8>, size: usize, p: &Params) -> bool {
        let begin = out.len();
        let most = size - ((size >> 6) + 2);
        self.next.huf_ok = self.ent.huf_ok;
        if self.ent.huf_ok {
            self.next.huf = self.ent.huf.clone();
        }
        #[cfg(feature = "prof")]
        let t0 = unsafe { core::arch::x86_64::_rdtsc() };
        self.literals(out, p);
        #[cfg(feature = "prof")]
        let t1 = unsafe { core::arch::x86_64::_rdtsc() };
        #[cfg(feature = "prof")]
        crate::decode::PROF[1].fetch_add(t1 - t0, std::sync::atomic::Ordering::Relaxed);
        if out.len() - begin >= most {
            return false;
        }
        self.sequences(out, p);
        #[cfg(feature = "prof")]
        crate::decode::PROF[2].fetch_add(unsafe { core::arch::x86_64::_rdtsc() } - t1, std::sync::atomic::Ordering::Relaxed);
        out.len() - begin < most
    }

    fn literals(&mut self, out: &mut Vec<u8>, p: &Params) {
        let n = self.lits.len();
        let raw = |out: &mut Vec<u8>, lits: &[u8], kind: u32, body: &[u8]| {
            let n = lits.len() as u32;
            if n < 32 {
                out.push((kind | n << 3) as u8);
            } else if n < 4096 {
                out.extend_from_slice(&((kind | 1 << 2 | n << 4) as u16).to_le_bytes());
            } else {
                out.extend_from_slice(&(kind | 3 << 2 | n << 4).to_le_bytes()[..3]);
            }
            out.extend_from_slice(body);
        };
        let min = if self.ent.huf_ok { 6 } else { 63 };
        if n <= min {
            return raw(out, &self.lits, 0, &self.lits);
        }
        let header = 3 + (n >= 1024) as usize + (n >= 16384) as usize;
        let mut desc = core::mem::take(&mut self.scratch);
        desc.clear();
        #[cfg(feature = "prof")]
        let t0 = unsafe { core::arch::x86_64::_rdtsc() };
        #[cfg(feature = "prof")]
        let mut t1 = t0;
        // Counting every literal costs about as much as encoding them. If
        // the last table has a code for every byte, a quarter of them are
        // counted first; where the last table does nearly as well on those
        // as one made for them, it is kept and the rest are not counted.
        let mut use_old = false;
        if self.ent.huf_ok && n >= 8192 && self.ent.huf.len.iter().all(|&l| l != 0) {
            let part = n / 16;
            let mut some = [0u32; 256];
            let mut max_sym = 0;
            for k in 0..4 {
                let mut h = [0u32; 256];
                let (m, _) = huf::histogram(&self.lits[k * (n / 4)..][..part], &mut h);
                max_sym = max_sym.max(m);
                for s in 0..256 {
                    some[s] += h[s];
                }
            }
            let old = self.ent.huf.cost_bits(&some).unwrap();
            let t = &mut self.next.huf;
            t.build(&some, max_sym, huf::optimal_log(4 * part, max_sym));
            let new = t.cost_bits(&some).unwrap();
            use_old = old <= new + new / 128 && old < (4 * part as u64) * 15 / 2;
        }
        if !use_old {
            let mut hist = [0u32; 256];
            let (max_sym, most) = huf::histogram(&self.lits, &mut hist);
            #[cfg(feature = "prof")]
            {
                t1 = unsafe { core::arch::x86_64::_rdtsc() };
                crate::decode::PROF[3].fetch_add(t1 - t0, std::sync::atomic::Ordering::Relaxed);
            }
            if most as usize == n {
                self.scratch = desc;
                return raw(out, &self.lits, 1, &self.lits[..1]);
            }
            if most as usize <= (n >> 7) + 4 {
                self.scratch = desc;
                return raw(out, &self.lits, 0, &self.lits);
            }
            let prefer_old = p.strategy < Strategy::Lazy && n <= 1024;
            let old_bits = if self.ent.huf_ok { self.ent.huf.cost_bits(&hist) } else { None };
            // A new table, unless the old one is to be kept for a small input.
            use_old = prefer_old && old_bits.is_some();
            if !use_old {
                let t = &mut self.next.huf;
                t.build(&hist, max_sym, huf::optimal_log(n, max_sym));
                let ok = t.write(&mut desc);
                let new_bits = t.cost_bits(&hist).unwrap();
                if let Some(old) = old_bits {
                    if !ok || old / 8 <= desc.len() as u64 + new_bits / 8 || desc.len() + 12 >= n {
                        use_old = true;
                    }
                }
                if !use_old && (!ok || desc.len() + 12 >= n) {
                    self.scratch = desc;
                    self.next.huf_ok = self.ent.huf_ok;
                    if self.ent.huf_ok {
                        self.next.huf = self.ent.huf.clone();
                    }
                    return raw(out, &self.lits, 0, &self.lits);
                }
            }
        }
        if use_old {
            desc.clear();
            self.next.huf = self.ent.huf.clone();
        }
        let four = !(n < 256 || (use_old && header == 3));
        let at = out.len();
        let hsize = desc.len();
        #[cfg(feature = "prof")]
        let t2 = unsafe { core::arch::x86_64::_rdtsc() };
        #[cfg(feature = "prof")]
        crate::decode::PROF[4].fetch_add(t2 - t1, std::sync::atomic::Ordering::Relaxed);
        out.resize(at + header, 0);
        out.extend_from_slice(&desc);
        out.reserve(n + 64);
        // SAFETY: that many bytes were just reserved.
        let written = unsafe { huf::encode(&self.next.huf, &self.lits, out.as_mut_ptr().add(at + header + hsize), n + 64, four) };
        self.scratch = desc;
        #[cfg(feature = "prof")]
        crate::decode::PROF[5].fetch_add(unsafe { core::arch::x86_64::_rdtsc() } - t2, std::sync::atomic::Ordering::Relaxed);
        let csize = match written {
            Some(w) if hsize + w < n - ((n >> 6) + 2) => hsize + w,
            _ => {
                out.truncate(at);
                self.next.huf_ok = self.ent.huf_ok;
                if self.ent.huf_ok {
                    self.next.huf = self.ent.huf.clone();
                }
                return raw(out, &self.lits, 0, &self.lits);
            }
        };
        self.next.huf_ok = true;
        let kind = if use_old { 3u64 } else { 2 };
        let (n64, c64) = (n as u64, csize as u64);
        let h = match header {
            3 => kind | (four as u64) << 2 | n64 << 4 | c64 << 14,
            4 => kind | 2 << 2 | n64 << 4 | c64 << 18,
            _ => kind | 3 << 2 | n64 << 4 | c64 << 22,
        };
        out[at..at + header].copy_from_slice(&h.to_le_bytes()[..header]);
        // SAFETY: the encoder wrote this many bytes.
        unsafe { out.set_len(at + header + csize) };
    }

    fn sequences(&mut self, out: &mut Vec<u8>, p: &Params) {
        let n = self.seqs.len();
        if n < 128 {
            out.push(n as u8);
        } else if n < 0x7F00 {
            out.push((n >> 8) as u8 + 128);
            out.push(n as u8);
        } else {
            out.push(255);
            out.extend_from_slice(&((n - 0x7F00) as u16).to_le_bytes());
        }
        self.next.seq_ok = self.ent.seq_ok;
        if n == 0 {
            // No tables are written, so the old ones stay as they are.
            self.next.ll.clone_from(&self.ent.ll);
            self.next.of.clone_from(&self.ent.of);
            self.next.ml.clone_from(&self.ent.ml);
            return;
        }
        // Codes.
        let [llc, ofc, mlc] = &mut self.codes;
        llc.resize(n, 0);
        ofc.resize(n, 0);
        mlc.resize(n, 0);
        let mut hist = [[0u32; 64]; 3];
        {
            let [h0, h1, h2] = &mut hist;
            for (((s, a), b), c) in self.seqs.iter().zip(llc.iter_mut()).zip(ofc.iter_mut()).zip(mlc.iter_mut()) {
                (*a, *b, *c) = (ll_code(s.ll), highbit(s.off) as u8, ml_code(s.ml - 3));
                h0[(*a & 63) as usize] += 1;
                h1[(*b & 63) as usize] += 1;
                h2[(*c & 63) as usize] += 1;
            }
        }
        let modes_at = out.len();
        out.push(0);
        let mut modes = 0u8;
        let spec: [(usize, u32, u32, &[i16]); 3] = [
            (35, 9, LL_DEFAULT_LOG, &LL_DEFAULT),
            (31, 8, OF_DEFAULT_LOG, &OF_DEFAULT),
            (52, 9, ML_DEFAULT_LOG, &ML_DEFAULT),
        ];
        for k in 0..3 {
            let (max_code, max_log, def_log, def) = spec[k];
            let h = &hist[k];
            let max = (0..=max_code).rev().find(|&s| h[s] != 0).unwrap();
            let most = *h.iter().max().unwrap() as usize;
            let codes = &self.codes[k];
            let (prev, next) = match k {
                0 => (&self.ent.ll, &mut self.next.ll),
                1 => (&self.ent.of, &mut self.next.of),
                _ => (&self.ent.ml, &mut self.next.ml),
            };
            // The predefined table has no code above this one.
            let default_ok = max < def.len();
            let mode = if most == n {
                if default_ok && n <= 2 {
                    0
                } else {
                    1
                }
            } else if p.strategy < Strategy::Lazy && default_ok {
                let mult = 10 - p.strategy as usize - 1;
                let dynamic_min = ((1usize << def_log) * mult) >> 3;
                if self.ent.seq_ok[k] && n < 1000 && prev.cost(h, max).is_some() {
                    3
                } else if n < dynamic_min || most < (n >> (def_log - 1)) {
                    0
                } else {
                    2
                }
            } else {
                // Take whichever of the three costs least.
                let fresh = {
                    let mut bits = 0f64;
                    for s in 0..=max {
                        if h[s] != 0 {
                            bits += h[s] as f64 * (n as f64 / h[s] as f64).log2();
                        }
                    }
                    bits as u64 + 8 * (max as u64 + 3) / 2
                };
                let basic = if default_ok { self.defaults[k].cost(h, max) } else { None };
                let repeat = if self.ent.seq_ok[k] { prev.cost(h, max) } else { None };
                let mut best = (fresh, 2);
                if let Some(c) = basic {
                    if c <= best.0 {
                        best = (c, 0);
                    }
                }
                if let Some(c) = repeat {
                    if c <= best.0 {
                        best = (c, 3);
                    }
                }
                best.1
            };
            match mode {
                0 => {
                    next.clone_from(&self.defaults[k]);
                    self.next.seq_ok[k] = false;
                }
                1 => {
                    out.push(codes[0]);
                    next.build_rle(codes[0]);
                    self.next.seq_ok[k] = false;
                }
                2 => {
                    let mut counts = [0u32; 64];
                    counts[..=max].copy_from_slice(&h[..=max]);
                    let mut total = n;
                    let lastc = codes[n - 1] as usize;
                    if counts[lastc] > 1 {
                        counts[lastc] -= 1;
                        total -= 1;
                    }
                    let log = fse::optimal_log(max_log, n, max);
                    let mut norm = [0i16; 64];
                    fse::normalize(&mut norm[..=max], log, &counts[..=max], total as u64, total >= 2048);
                    fse::write_ncount(out, &norm[..=max], log);
                    next.build(&norm[..=max], log);
                    self.next.seq_ok[k] = true;
                }
                _ => {
                    next.clone_from(prev);
                }
            }
            modes |= mode << (6 - 2 * k);
        }
        out[modes_at] = modes;

        // The stream is written from the last sequence to the first.
        let at = out.len();
        out.reserve(n * 12 + 16);
        let (llt, oft, mlt) = (&*self.next.ll, &*self.next.of, &*self.next.ml);
        let (llc, ofc, mlc) = (&self.codes[0], &self.codes[1], &self.codes[2]);
        // SAFETY: a sequence adds at most 89 bits, and 12 bytes each are
        // set aside, with 16 to spare; codes index inside their tables.
        unsafe {
            let start = out.as_mut_ptr().add(at);
            let mut p = start;
            let (mut c, mut nb) = (0u64, 0u32);
            macro_rules! add {
                ($v:expr, $n:expr) => {
                    c |= ($v as u64) << (nb & 63);
                    nb += $n as u32;
                };
            }
            // Writes the whole bytes; `nb` may be anything up to 64.
            macro_rules! flush {
                () => {
                    ptr::write_unaligned(p as *mut u64, c.to_le());
                    let bytes = nb >> 3;
                    p = p.add(bytes as usize);
                    c = c >> (bytes * 4) >> (bytes * 4);
                    nb &= 7;
                };
            }
            let s = self.seqs[n - 1];
            let (a, b, k) = (llc[n - 1] as usize, ofc[n - 1] as usize, mlc[n - 1] as usize);
            let mut ml_s = mlt.init(k as u8);
            let mut of_s = oft.init(b as u8);
            let mut ll_s = llt.init(a as u8);
            add!(s.ll - LL_BASE[a], LL_BITS[a]);
            add!(s.ml - ML_BASE[k], ML_BITS[k]);
            flush!();
            add!(s.off - (1 << b), b);
            flush!();
            macro_rules! step {
                ($t:ident, $st:ident, $sym:expr) => {
                    let tt = *$t.tt.get_unchecked($sym);
                    let bits = ($st + tt.delta_bits) >> 16;
                    add!($st & ((1u32 << bits) - 1), bits);
                    $st = *$t.states.get_unchecked((($st >> bits) as i32 + tt.delta_state) as usize & (fse::MAX_SIZE - 1)) as u32;
                };
            }
            for i in (0..n - 1).rev() {
                let s = *self.seqs.get_unchecked(i);
                let a = *llc.get_unchecked(i) as usize & 63;
                let b = *ofc.get_unchecked(i) as usize & 31;
                let k = *mlc.get_unchecked(i) as usize & 63;
                // The states take at most 26 bits, on top of at most 7.
                step!(oft, of_s, b);
                step!(mlt, ml_s, k);
                step!(llt, ll_s, a);
                let (lb, mb) = (*LL_BITS.get_unchecked(a) as u32, *ML_BITS.get_unchecked(k) as u32);
                if lb + mb > 24 {
                    flush!();
                }
                add!(s.ll - *LL_BASE.get_unchecked(a), lb);
                add!(s.ml - *ML_BASE.get_unchecked(k), mb);
                if nb + b as u32 > 64 {
                    flush!();
                }
                add!(s.off - (1u32 << b), b);
                flush!();
            }
            add!(ml_s & ((1 << mlt.log) - 1), mlt.log);
            flush!();
            add!(of_s & ((1 << oft.log) - 1), oft.log);
            flush!();
            add!(ll_s & ((1 << llt.log) - 1), llt.log);
            add!(1u32, 1);
            flush!();
            let _ = c;
            let written = p.offset_from(start) as usize + (nb > 0) as usize;
            out.set_len(at + written);
        }
    }
}

/// Compresses `src` at a level from 1 (fastest) to 12.
pub fn compress(src: &[u8], level: i32) -> Vec<u8> {
    Compressor::new(level).compress(src)
}

//! Decoding one frame on several threads.
//!
//! A block's size is in its header, so the blocks of a frame can be found
//! without decoding any. Decoding a block's literals and sequences then needs
//! nothing from the blocks before it except
//!
//! - tables a block says to use again, which are built from the block that
//!   described them, by whichever thread wants them first, and
//! - the three offsets a block starts with, which are left as markers
//!   (`SENT`) and filled in later.
//!
//! Worker threads do that for blocks ahead of the calling thread, which
//! follows in order: it fills in the offsets and copies literals and matches
//! into the output.

use super::*;
use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// The offsets a block starts with stand as 1, 2 and 3 times this while they
/// are unknown. "The last offset less one" can be asked for again and again,
/// so a marker may come out a little below its multiple.
const SENT: u64 = 1 << 40;

/// Frames with fewer compressed blocks than this are decoded on one thread.
const MIN_BLOCKS: usize = 4;

const NONE: u32 = u32::MAX;

/// Microseconds a worker sleeps for when there is nothing for it to do.
const REST: u64 = 50;

/// Ticks the copying thread spends waiting (0), filling in offsets (1) and
/// copying (2); then sequences (3) and blocks (4).
#[cfg(feature = "prof")]
pub static PAR_PROF: [std::sync::atomic::AtomicU64; 6] = [const { std::sync::atomic::AtomicU64::new(0) }; 6];

#[cfg(feature = "prof")]
fn tick() -> u64 {
    unsafe { core::arch::x86_64::_rdtsc() }
}
#[cfg(feature = "prof")]
fn tock(k: usize, t0: u64) {
    PAR_PROF[k].fetch_add(tick().wrapping_sub(t0), Ordering::Relaxed);
}

/// Where a block's table comes from.
#[derive(Clone, Copy, PartialEq)]
enum From {
    Nothing,
    Default,
    /// The block of this number, which may be the block itself.
    Block(u32),
}

struct Block {
    /// 0 raw, 1 one byte repeated, 2 compressed.
    ty: u8,
    /// Where the block's bytes are in the frame and how many. For a repeated
    /// byte, `size` is how many times.
    at: usize,
    size: usize,
    // The rest is for compressed blocks.
    lit_ty: u8,
    four: bool,
    /// Length of the literals header.
    hl: usize,
    regen: usize,
    comp: usize,
    nseq: usize,
    modes: u8,
    /// Where table descriptions start, within the block.
    seq_at: usize,
    huf: From,
    tabs: [From; 3],
    /// A later block uses this block's Huffman table / sequence tables.
    share_huf: bool,
    share_seq: bool,
    /// Blocks whose tables nothing after this block uses.
    drop_huf: u32,
    drop_seq: [u32; 3],
}

/// Finds the blocks of a frame. Returns them and where the last one ends.
fn scan(src: &[u8], mut pos: usize, block_max: usize) -> Result<(Vec<Block>, usize)> {
    let mut blocks: Vec<Block> = Vec::new();
    let mut cur_huf = From::Nothing;
    let mut cur = [From::Nothing; 3];
    loop {
        if src.len() < pos + 3 {
            return Err(Error::Truncated);
        }
        let h = src[pos] as usize | (src[pos + 1] as usize) << 8 | (src[pos + 2] as usize) << 16;
        pos += 3;
        let size = h >> 3;
        let ty = ((h >> 1) & 3) as u8;
        if ty == 3 {
            return Err(Error::Corrupt("reserved block type"));
        }
        let stored = if ty == 1 { 1 } else { size };
        if src.len() < pos + stored {
            return Err(Error::Truncated);
        }
        if size > block_max {
            return Err(Error::Corrupt("block larger than the frame allows"));
        }
        let mut b = Block {
            ty,
            at: pos,
            size,
            lit_ty: 0,
            four: false,
            hl: 0,
            regen: 0,
            comp: 0,
            nseq: 0,
            modes: 0,
            seq_at: 0,
            huf: From::Nothing,
            tabs: [From::Nothing; 3],
            share_huf: false,
            share_seq: false,
            drop_huf: NONE,
            drop_seq: [NONE; 3],
        };
        if ty == 2 {
            let i = blocks.len() as u32;
            compressed(&src[pos..pos + size], &mut b)?;
            if b.lit_ty == 2 {
                if let From::Block(m) = cur_huf {
                    b.drop_huf = m;
                }
                cur_huf = From::Block(i);
                b.huf = cur_huf;
            } else if b.lit_ty == 3 {
                match cur_huf {
                    From::Block(m) => blocks[m as usize].share_huf = true,
                    _ => return Err(Error::Corrupt("repeated Huffman table with none before it")),
                }
                b.huf = cur_huf;
            }
            if b.nseq != 0 {
                let mut new = cur;
                for (k, shift) in [6, 4, 2].into_iter().enumerate() {
                    match (b.modes >> shift) & 3 {
                        0 => new[k] = From::Default,
                        1 | 2 => new[k] = From::Block(i),
                        _ => match cur[k] {
                            From::Nothing => {
                                return Err(Error::Corrupt("repeated table with none before it"))
                            }
                            From::Default => {}
                            From::Block(m) => blocks[m as usize].share_seq = true,
                        },
                    }
                }
                for k in 0..3 {
                    if let From::Block(m) = cur[k] {
                        if !new.contains(&cur[k]) && !b.drop_seq.contains(&m) {
                            b.drop_seq[k] = m;
                        }
                    }
                }
                cur = new;
                b.tabs = new;
            }
        }
        blocks.push(b);
        pos += stored;
        if h & 1 != 0 {
            return Ok((blocks, pos));
        }
    }
}

/// Reads the headers of a compressed block's two sections.
fn compressed(blk: &[u8], b: &mut Block) -> Result<()> {
    let get = |i: usize| blk.get(i).map(|&b| b as usize).ok_or(Error::Truncated);
    let b0 = get(0)?;
    let sf = (b0 >> 2) & 3;
    b.lit_ty = (b0 & 3) as u8;
    if b.lit_ty < 2 {
        (b.hl, b.regen) = match sf {
            1 => (2, (b0 >> 4) + (get(1)? << 4)),
            3 => (3, (b0 >> 4) + (get(1)? << 4) + (get(2)? << 12)),
            _ => (1, b0 >> 3),
        };
        b.comp = if b.lit_ty == 0 { b.regen } else { 1 };
    } else {
        (b.hl, b.regen, b.comp, b.four) = match sf {
            0 | 1 => {
                let v = b0 | get(1)? << 8 | get(2)? << 16;
                (3, (v >> 4) & 0x3ff, v >> 14, sf == 1)
            }
            2 => {
                let v = b0 | get(1)? << 8 | get(2)? << 16 | get(3)? << 24;
                (4, (v >> 4) & 0x3fff, v >> 18, true)
            }
            _ => {
                let v = b0 | get(1)? << 8 | get(2)? << 16 | get(3)? << 24 | get(4)? << 32;
                (5, (v >> 4) & 0x3ffff, v >> 22, true)
            }
        };
    }
    if b.regen > BLOCK_MAX {
        return Err(Error::Corrupt("too many literals"));
    }
    let lit_end = b.hl + b.comp;
    if blk.len() < lit_end {
        return Err(Error::Truncated);
    }
    let rest = &blk[lit_end..];
    let n0 = *rest.first().ok_or(Error::Truncated)? as usize;
    let (nseq, mut at) = if n0 < 128 {
        (n0, 1)
    } else if n0 < 255 {
        (((n0 - 128) << 8) + *rest.get(1).ok_or(Error::Truncated)? as usize, 2)
    } else {
        if rest.len() < 3 {
            return Err(Error::Truncated);
        }
        (rest[1] as usize + ((rest[2] as usize) << 8) + 0x7F00, 3)
    };
    b.nseq = nseq;
    if nseq == 0 {
        if rest.len() != at {
            return Err(Error::Corrupt("bytes after an empty sequence section"));
        }
        return Ok(());
    }
    b.modes = *rest.get(at).ok_or(Error::Truncated)?;
    at += 1;
    if b.modes & 3 != 0 {
        return Err(Error::Corrupt("reserved sequence mode bits are set"));
    }
    b.seq_at = lit_end + at;
    Ok(())
}

/// The sequence tables one block describes.
struct SeqDefs {
    t: [Option<Box<SeqTable>>; 3],
    /// Bytes the descriptions take.
    used: usize,
}

const KINDS: [Kind; 3] = [Kind::LitLen, Kind::Offset, Kind::MatchLen];

/// A block as its worker leaves it: literals and sequences, not yet copied.
struct Decoded {
    buf: Vec<u8>,
    seqs: Vec<Seq>,
    lit: *const u8,
    lit_len: usize,
    /// Bytes readable from `lit`.
    lit_cap: usize,
    nseq: usize,
    /// The last three offsets after the block; any may still be a marker.
    reps: [usize; 3],
    err: Option<Error>,
}

struct Slot {
    ready: AtomicBool,
    d: UnsafeCell<Decoded>,
}

// SAFETY: a slot's content is touched by one thread at a time: the worker
// that has its block until `ready` is set, then the copying thread until it
// moves `done` past the block.
unsafe impl Sync for Slot {}
unsafe impl Send for Slot {}

struct Shared<'a> {
    src: &'a [u8],
    blocks: &'a [Block],
    slots: Vec<Slot>,
    /// The next block no thread has taken.
    next: AtomicUsize,
    /// Blocks copied so far. Block `i` may be decoded once `i < done +
    /// slots.len()`, which is when its slot is free.
    done: AtomicUsize,
    stop: AtomicBool,
    /// A worker thread panicked.
    gone: AtomicBool,
    huf: Vec<Mutex<Option<Arc<(huf::DTable, usize)>>>>,
    seq: Vec<Mutex<Option<Arc<SeqDefs>>>>,
    run: unsafe fn(&mut SeqState, &Tables, &mut [Seq]) -> usize,
}

/// Tables a thread decodes with, and which blocks' tables they hold.
struct Worker {
    huf: huf::DTable,
    huf_of: u32,
    tabs: Box<Tables>,
    tabs_of: [From; 3],
}

impl Worker {
    fn new() -> Self {
        Worker {
            huf: huf::DTable::new(),
            huf_of: NONE,
            tabs: Box::new(Tables { ll: SeqTable::new(), ml: SeqTable::new(), of: SeqTable::new() }),
            tabs_of: [From::Nothing; 3],
        }
    }

    fn table(&mut self, k: usize) -> &mut SeqTable {
        match k {
            0 => &mut self.tabs.ll,
            1 => &mut self.tabs.of,
            _ => &mut self.tabs.ml,
        }
    }
}

impl Shared<'_> {
    fn block(&self, i: usize) -> &[u8] {
        let b = &self.blocks[i];
        &self.src[b.at..b.at + b.size]
    }

    /// The Huffman table block `m` describes, and the bytes its description
    /// takes.
    fn huf_of(&self, m: usize) -> Result<Arc<(huf::DTable, usize)>> {
        let mut cell = self.huf[m].lock().unwrap();
        if let Some(t) = &*cell {
            return Ok(t.clone());
        }
        let b = &self.blocks[m];
        let mut t = huf::DTable::new();
        let used = t.read(&self.block(m)[b.hl..b.hl + b.comp])?;
        let t = Arc::new((t, used));
        *cell = Some(t.clone());
        Ok(t)
    }

    /// The sequence tables block `m` describes.
    fn seq_of(&self, m: usize) -> Result<Arc<SeqDefs>> {
        let mut cell = self.seq[m].lock().unwrap();
        if let Some(t) = &*cell {
            return Ok(t.clone());
        }
        let b = &self.blocks[m];
        let rest = &self.block(m)[b.seq_at..];
        let mut defs = SeqDefs { t: [None, None, None], used: 0 };
        for (k, shift) in [6, 4, 2].into_iter().enumerate() {
            let mode = (b.modes >> shift) & 3;
            if mode == 1 || mode == 2 {
                let mut t = Box::new(SeqTable::new());
                defs.used += t.set(KINDS[k], mode, &rest[defs.used.min(rest.len())..])?;
                defs.t[k] = Some(t);
            }
        }
        let defs = Arc::new(defs);
        *cell = Some(defs.clone());
        Ok(defs)
    }

    /// Decodes block `i` into `d`.
    unsafe fn entropy(&self, w: &mut Worker, i: usize, d: &mut Decoded) -> Result<()> {
        let b = &self.blocks[i];
        let blk = self.block(i);
        let me = From::Block(i as u32);
        d.lit_len = b.regen;
        d.nseq = b.nseq;
        match b.lit_ty {
            0 => {
                d.lit = blk.as_ptr().add(b.hl);
                d.lit_cap = blk.len() - b.hl;
            }
            1 => {
                d.buf[..b.regen].fill(blk[b.hl]);
                d.lit = d.buf.as_ptr();
                d.lit_cap = d.buf.len();
            }
            _ => {
                let mut data = &blk[b.hl..b.hl + b.comp];
                if b.lit_ty == 2 && !b.share_huf {
                    w.huf_of = NONE;
                    let used = w.huf.read(data)?;
                    w.huf_of = i as u32;
                    data = &data[used..];
                } else {
                    let From::Block(m) = b.huf else {
                        return Err(Error::Corrupt("repeated Huffman table with none before it"));
                    };
                    if w.huf_of != m || m as usize == i {
                        let t = self.huf_of(m as usize)?;
                        if w.huf_of != m {
                            w.huf.load(&t.0);
                            w.huf_of = m;
                        }
                        if m as usize == i {
                            data = &data[t.1..];
                        }
                    }
                }
                let dst = &mut d.buf[..b.regen];
                if b.four {
                    huf::decode4(&mut w.huf, data, dst)?;
                } else {
                    huf::decode1(&mut w.huf, data, dst)?;
                }
                d.lit = d.buf.as_ptr();
                d.lit_cap = d.buf.len();
            }
        }
        d.reps = [SENT as usize, 2 * SENT as usize, 3 * SENT as usize];
        if b.nseq == 0 {
            return Ok(());
        }

        let rest = &blk[b.seq_at..];
        let mut at = 0;
        if b.tabs.contains(&me) {
            if b.share_seq {
                at = self.seq_of(i)?.used;
            } else {
                for (k, shift) in [6, 4, 2].into_iter().enumerate() {
                    let mode = (b.modes >> shift) & 3;
                    if mode == 1 || mode == 2 {
                        w.tabs_of[k] = From::Nothing;
                        at += w.table(k).set(KINDS[k], mode, &rest[at.min(rest.len())..])?;
                        w.tabs_of[k] = me;
                    }
                }
            }
        }
        for k in 0..3 {
            if w.tabs_of[k] == b.tabs[k] {
                continue;
            }
            match b.tabs[k] {
                From::Nothing => return Err(Error::Corrupt("repeated table with none before it")),
                From::Default => {
                    let t = w.table(k);
                    t.have = Have::Nothing;
                    t.set(KINDS[k], 0, &[])?;
                }
                From::Block(m) => {
                    let defs = self.seq_of(m as usize)?;
                    let from = defs.t[k].as_ref().ok_or(Error::Corrupt("repeated table with none before it"))?;
                    let n = 1usize << from.log;
                    let t = w.table(k);
                    t.t[..n].copy_from_slice(&from.t[..n]);
                    t.log = from.log;
                    t.have = Have::Custom;
                }
            }
            w.tabs_of[k] = b.tabs[k];
        }
        if at >= rest.len() {
            return Err(Error::Truncated);
        }

        let stream = &rest[at..];
        let first = RevBits::new(stream)?;
        let mut st = SeqState {
            c: first.c,
            used: first.used,
            p: stream.as_ptr().add(first.pos),
            start: stream.as_ptr(),
            ll_s: 0,
            ml_s: 0,
            of_s: 0,
            reps: d.reps,
        };
        st.ll_s = st.read(w.tabs.ll.log);
        st.of_s = st.read(w.tabs.of.log);
        st.ml_s = st.read(w.tabs.ml.log);
        st.reload();
        let nseq = b.nseq;
        if d.seqs.len() < nseq {
            d.seqs.resize(nseq, Seq { ll: 0, ml: 0, off: 0 });
        }
        let tables: &Tables = &w.tabs;
        let buf = &mut d.seqs[..nseq];
        let mut n = 0;
        while n < nseq {
            // The last sequence of a block is never decoded by the run.
            n += (self.run)(&mut st, tables, &mut buf[n..(nseq - 1).max(n)]);
            if n < nseq {
                buf[n] = st.one(tables, n == nseq - 1);
                n += 1;
            }
        }
        st.reload();
        if st.p != st.start || st.used != 64 {
            return Err(Error::Corrupt("sequence stream length is wrong"));
        }
        d.reps = st.reps;
        Ok(())
    }

    unsafe fn decode(&self, w: &mut Worker, i: usize) {
        if self.blocks[i].ty != 2 {
            return;
        }
        let slot = &self.slots[i % self.slots.len()];
        let d = &mut *slot.d.get();
        d.err = self.entropy(w, i, d).err();
        slot.ready.store(true, Ordering::Release);
    }

    /// Takes the next block if its slot is free.
    fn take(&self) -> Option<usize> {
        loop {
            let i = self.next.load(Ordering::Relaxed);
            if i >= self.blocks.len() || i >= self.done.load(Ordering::Acquire) + self.slots.len() {
                return None;
            }
            if self.next.compare_exchange_weak(i, i + 1, Ordering::Relaxed, Ordering::Relaxed).is_ok() {
                return Some(i);
            }
        }
    }

    /// What a worker thread runs.
    fn work(&self) {
        // If this thread panics, the copying thread must not wait for it.
        struct Gone<'a>(&'a AtomicBool);
        impl Drop for Gone<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() {
                    self.0.store(true, Ordering::Release);
                }
            }
        }
        let _g = Gone(&self.gone);
        let mut w = Worker::new();
        let mut spins = 0u32;
        while !self.stop.load(Ordering::Relaxed) {
            if let Some(i) = self.take() {
                // SAFETY: block `i` is this thread's, and its slot is free.
                unsafe { self.decode(&mut w, i) };
                spins = 0;
            } else if self.next.load(Ordering::Relaxed) >= self.blocks.len() {
                return;
            } else {
                rest(&mut spins);
            }
        }
    }

    /// Puts the blocks together in order. Returns the new output length.
    unsafe fn copy(&self, w: &mut Worker, out: *mut u8, cap: usize, base: usize, mut op: usize, block_max: usize) -> Result<usize> {
        let mut reps = [1u64, 4, 8];
        for (i, b) in self.blocks.iter().enumerate() {
            match b.ty {
                0 => {
                    if b.size > cap - op {
                        return Err(Error::OutputTooSmall);
                    }
                    ptr::copy_nonoverlapping(self.src.as_ptr().add(b.at), out.add(op), b.size);
                    op += b.size;
                }
                1 => {
                    if b.size > cap - op {
                        return Err(Error::OutputTooSmall);
                    }
                    ptr::write_bytes(out.add(op), self.src[b.at], b.size);
                    op += b.size;
                }
                _ => {
                    let slot = &self.slots[i % self.slots.len()];
                    let mut spins = 0u32;
                    #[cfg(feature = "prof")]
                    let t0 = tick();
                    while !slot.ready.load(Ordering::Acquire) {
                        // Rather than wait, decode a block here.
                        assert!(!self.gone.load(Ordering::Relaxed), "a decoding thread panicked");
                        match self.take() {
                            Some(j) => self.decode(w, j),
                            None => pause(&mut spins),
                        }
                    }
                    #[cfg(feature = "prof")]
                    tock(0, t0);
                    let d = &mut *slot.d.get();
                    if let Some(e) = d.err.take() {
                        return Err(e);
                    }
                    let end = execute(d, &mut reps, out, cap, base, op)?;
                    if end - op > block_max {
                        return Err(Error::Corrupt("block larger than the frame allows"));
                    }
                    op = end;
                    slot.ready.store(false, Ordering::Release);
                }
            }
            self.done.store(i + 1, Ordering::Release);
            if b.drop_huf != NONE {
                self.huf[b.drop_huf as usize].lock().unwrap().take();
            }
            for m in b.drop_seq {
                if m != NONE {
                    self.seq[m as usize].lock().unwrap().take();
                }
            }
        }
        Ok(op)
    }
}

/// Waits a little, as a worker with no free slot does. A worker that spun
/// for long would take power from the thread it is waiting for.
fn rest(spins: &mut u32) {
    *spins += 1;
    if *spins < 100 {
        std::hint::spin_loop();
    } else {
        std::thread::sleep(std::time::Duration::from_micros(REST));
    }
}

#[inline]
fn pause(spins: &mut u32) {
    *spins += 1;
    if *spins < 200 {
        std::hint::spin_loop();
    } else {
        std::thread::yield_now();
    }
}

/// What an offset from a worker means, given the offsets its block started
/// with (`r[1..]`; `r[0]` is zero). An offset that is not a marker is
/// itself. A marker that does not lead to a valid offset comes out as zero
/// or as something huge, and both are refused when copied.
#[inline(always)]
fn resolve(v: u64, r: &[u64; 4]) -> u64 {
    let k = v.wrapping_add(SENT / 2) >> 40;
    let below = (k << 40).wrapping_sub(v);
    r[(k & 3) as usize].wrapping_sub(below)
}

/// Sequences whose offsets are filled in, and whose sources are asked for,
/// at one go.
const GROUP: usize = 64;

#[inline(always)]
fn fetch(p: *const u8) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: asking for an address to be cached reads nothing.
    unsafe {
        core::arch::x86_64::_mm_prefetch(p as *const i8, core::arch::x86_64::_MM_HINT_T0)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// Copies a decoded block into the output. Returns the new output length.
unsafe fn execute(d: &mut Decoded, reps: &mut [u64; 3], out: *mut u8, cap: usize, base: usize, op: usize) -> Result<usize> {
    let (lit_ptr, lit_len, nseq) = (d.lit, d.lit_len, d.nseq);
    if nseq == 0 {
        if lit_len > cap - op {
            return Err(Error::OutputTooSmall);
        }
        ptr::copy_nonoverlapping(lit_ptr, out.add(op), lit_len);
        return Ok(op + lit_len);
    }
    let r = [0, reps[0], reps[1], reps[2]];
    #[cfg(feature = "prof")]
    {
        PAR_PROF[3].fetch_add(nseq as u64, Ordering::Relaxed);
        PAR_PROF[4].fetch_add(1, Ordering::Relaxed);
    }
    *reps = d.reps.map(|v| resolve(v as u64, &r));
    let mut cp = Copy {
        lit: lit_ptr,
        lit_fast: lit_ptr.add(lit_len.min(d.lit_cap.saturating_sub(SLACK))),
        lit_end: lit_ptr.add(lit_len),
        o: out.add(op),
        o_fast: out.add(cap.saturating_sub(SLACK)),
        o_end: out.add(cap),
        frame: out.add(base),
    };
    let copy: unsafe fn(&mut Copy, &[Seq]) -> usize =
        if lit_len > 24 * nseq { copy_run_long } else { copy_run };
    // Offsets are filled in a group of sequences ahead of the copying, and
    // where each match will read from is asked for then, so that it is in
    // the cache by the time it is copied.
    let seqs = &mut d.seqs[..nseq];
    let ahead = |group: &mut [Seq], mut at: usize| {
        #[cfg(feature = "prof")]
        let t0 = tick();
        for s in group.iter_mut() {
            s.off = resolve(s.off, &r);
            at = at.wrapping_add(s.ll as usize);
            fetch(at.wrapping_sub(s.off as usize) as *const u8);
            at = at.wrapping_add(s.ml as usize);
        }
        #[cfg(feature = "prof")]
        tock(1, t0);
        at
    };
    let mut at = ahead(&mut seqs[..nseq.min(GROUP)], cp.o as usize);
    let mut from = 0;
    while from < nseq {
        let to = (from + GROUP).min(nseq);
        at = ahead(&mut seqs[to..(to + GROUP).min(nseq)], at);
        #[cfg(feature = "prof")]
        let t0 = tick();
        let mut done = from;
        while done < to {
            done += copy(&mut cp, &seqs[done..to]);
            if done < to {
                let s = seqs[done];
                (cp.lit, cp.o) = exec_slow(
                    cp.lit, cp.lit_end, cp.o, cp.o_end, cp.frame, s.ll as usize, s.ml as usize,
                    s.off as usize,
                )?;
                done += 1;
            }
        }
        #[cfg(feature = "prof")]
        tock(2, t0);
        from = to;
    }
    let op = cp.o.offset_from(out) as usize;
    let tail = lit_len - cp.lit.offset_from(lit_ptr) as usize;
    if tail > cap - op {
        return Err(Error::OutputTooSmall);
    }
    ptr::copy_nonoverlapping(cp.lit, out.add(op), tail);
    Ok(op + tail)
}

/// Decodes one frame with `dec.threads` threads, or hands it to the
/// one-thread decoder if it is too small to gain. Returns (bytes of `src`
/// used, new output length).
pub(super) unsafe fn frame(
    dec: &mut Decompressor,
    src: &[u8],
    out: *mut u8,
    cap: usize,
    op: usize,
) -> Result<(usize, usize)> {
    let Head::Frame { pos, block_max, fcs, checksum } = frame_head(src)? else {
        return dec.frame(src, out, cap, op);
    };
    let (blocks, mut pos) = scan(src, pos, block_max)?;
    let compressed = blocks.iter().filter(|b| b.ty == 2).count();
    if compressed < MIN_BLOCKS {
        return dec.frame(src, out, cap, op);
    }
    let workers = (dec.threads - 1).min(compressed - 1);
    let slots = 2 * workers + 2;
    let sh = Shared {
        src,
        blocks: &blocks,
        slots: (0..slots)
            .map(|_| Slot {
                ready: AtomicBool::new(false),
                d: UnsafeCell::new(Decoded {
                    buf: vec![0u8; BLOCK_MAX + SLACK],
                    seqs: Vec::new(),
                    lit: ptr::null(),
                    lit_len: 0,
                    lit_cap: 0,
                    nseq: 0,
                    reps: [0; 3],
                    err: None,
                }),
            })
            .collect(),
        next: AtomicUsize::new(0),
        done: AtomicUsize::new(0),
        stop: AtomicBool::new(false),
        gone: AtomicBool::new(false),
        huf: blocks.iter().map(|_| Mutex::new(None)).collect(),
        seq: blocks.iter().map(|_| Mutex::new(None)).collect(),
        run: dec.run,
    };
    let base = op;
    let op = std::thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| sh.work());
        }
        let mut w = Worker::new();
        // Workers stop when this is dropped, however the copying ends.
        struct Stop<'a>(&'a AtomicBool);
        impl Drop for Stop<'_> {
            fn drop(&mut self) {
                self.0.store(true, Ordering::Relaxed);
            }
        }
        let _s = Stop(&sh.stop);
        sh.copy(&mut w, out, cap, base, op, block_max)
    })?;
    if fcs.is_some_and(|n| (op - base) as u64 != n) {
        return Err(Error::Corrupt("frame content size is wrong"));
    }
    if checksum {
        if src.len() < pos + 4 {
            return Err(Error::Truncated);
        }
        let want = u32::from_le_bytes(src[pos..pos + 4].try_into().unwrap());
        pos += 4;
        if dec.verify {
            let data = core::slice::from_raw_parts(out.add(base), op - base);
            if xxh64(data, 0) as u32 != want {
                return Err(Error::ChecksumMismatch);
            }
        }
    }
    Ok((pos, op))
}

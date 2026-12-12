//! Huffman coding of literals.

use crate::bits::{rd64, BitWriter, RevBits};
use crate::fse::{self, highbit};
use crate::{Error, Result};

pub(crate) const MAX_BITS: u32 = 11;
const SIZE: usize = 1 << MAX_BITS;
/// Shift that leaves the top `MAX_BITS` bits.
const TOP: u32 = 64 - MAX_BITS;

/// Decoding tables. Both are indexed by the next 11 bits of the stream,
/// whatever the depth of the tree, so that the hot loops shift by a constant.
pub(crate) struct DTable {
    /// One byte per lookup: `symbol << 8 | bits`.
    t: [u16; SIZE],
    /// Up to two bytes per lookup: `bits | bytes << 8 | first << 16 |
    /// second << 24`. A shift takes its count from the low six bits of its
    /// operand, so an entry can be used as the count as it is.
    t2: [u32; SIZE],
    have2: bool,
}

impl DTable {
    pub fn new() -> Self {
        DTable { t: [0; SIZE], t2: [0; SIZE], have2: false }
    }

    /// Reads a tree description and builds the table. Returns bytes read.
    pub fn read(&mut self, src: &[u8]) -> Result<usize> {
        let h = *src.first().ok_or(Error::Truncated)? as usize;
        let mut w = [0u8; 256];
        let (mut n, used);
        if h >= 128 {
            n = h - 127;
            let bytes = (n + 1) / 2;
            let body = src.get(1..1 + bytes).ok_or(Error::Truncated)?;
            for i in 0..n {
                w[i] = if i & 1 == 0 { body[i / 2] >> 4 } else { body[i / 2] & 15 };
            }
            used = 1 + bytes;
        } else {
            let body = src.get(1..1 + h).ok_or(Error::Truncated)?;
            n = fse::decode_weights(body, &mut w)?;
            used = 1 + h;
        }
        let mut rank = [0u32; 13];
        let mut total = 0u32;
        for &x in &w[..n] {
            if x as u32 > MAX_BITS {
                return Err(Error::Corrupt("Huffman weight too large"));
            }
            rank[x as usize] += 1;
            if x > 0 {
                total += 1 << (x - 1);
            }
        }
        if total == 0 {
            return Err(Error::Corrupt("Huffman tree is empty"));
        }
        let log = highbit(total) + 1;
        if log > MAX_BITS {
            return Err(Error::Corrupt("Huffman tree too deep"));
        }
        let rest = (1u32 << log) - total;
        if !rest.is_power_of_two() {
            return Err(Error::Corrupt("Huffman weights do not add up"));
        }
        let last = highbit(rest) + 1;
        w[n] = last as u8;
        rank[last as usize] += 1;
        n += 1;
        if rank[1] < 2 || rank[1] & 1 != 0 {
            return Err(Error::Corrupt("Huffman weights do not add up"));
        }
        // A code of weight x fills 2^(x-1) slots of a table of depth `log`,
        // and `scale` times that in the 11-bit table.
        let scale = MAX_BITS - log;
        let mut start = [0usize; 13];
        let mut next = 0usize;
        for x in 1..=log as usize {
            start[x] = next;
            next += (rank[x] as usize) << (x - 1) << scale;
        }
        for (s, &x) in w[..n].iter().enumerate() {
            if x == 0 {
                continue;
            }
            let len = 1usize << (x - 1) << scale;
            let e = ((s as u16) << 8) | (log + 1 - x as u32) as u16;
            let at = start[x as usize];
            self.t[at..at + len].fill(e);
            start[x as usize] += len;
        }
        self.have2 = false;
        Ok(used)
    }

    /// Takes the codes of another table.
    pub fn load(&mut self, from: &DTable) {
        self.t = from.t;
        self.have2 = false;
    }

    /// Builds the two-byte table from the one-byte table.
    fn build2(&mut self) {
        let (t, t2) = (&self.t, &mut self.t2);
        // Each code fills a run of the table; so does each pair of codes.
        let mut a = 0;
        while a < SIZE {
            let e1 = t[a] as u32;
            let (s1, l1) = (e1 >> 8, e1 & 0xff);
            let w = MAX_BITS - l1;
            let one = l1 | 1 << 8 | s1 << 16;
            let run = 1usize << w;
            let mut j = 0;
            while j < run {
                let e2 = t[j << l1] as u32;
                let l2 = e2 & 0xff;
                if l2 <= w {
                    let n = 1usize << (w - l2);
                    t2[a + j..a + j + n].fill(one + (l2 | 1 << 8 | (e2 >> 8) << 24));
                    j += n;
                } else {
                    t2[a + j] = one;
                    j += 1;
                }
            }
            a += run;
        }
        self.have2 = true;
    }
}

/// One stream in the middle of being decoded: `bits` holds the unread bits
/// of the eight bytes at `ip`, left-aligned, above a set bit that marks
/// where they end.
#[derive(Clone, Copy)]
#[repr(C)]
struct Stream {
    bits: u64,
    ip: *const u8,
    op: *mut u8,
}

macro_rules! refill {
    ($b:ident, $i:ident) => {
        let z = $b.trailing_zeros();
        $i = $i.sub((z >> 3) as usize);
        $b = (rd64($i) | 1) << (z & 7);
    };
}

macro_rules! sym1 {
    ($t:ident, $b:ident, $o:ident, $k:expr) => {
        let e = *$t.get_unchecked(($b >> TOP) as usize);
        $b = $b.wrapping_shl(e as u32);
        *$o.add($k) = (e >> 8) as u8;
    };
}

macro_rules! sym2 {
    ($t:ident, $b:ident, $o:ident) => {
        let e = *$t.get_unchecked(($b >> TOP) as usize);
        $b = $b.wrapping_shl(e);
        core::ptr::write_unaligned($o as *mut u16, (e >> 16) as u16);
        $o = $o.add((e >> 8) as usize & 3);
    };
}

/// Runs `iters` passes over four streams, five lookups per stream a pass.
/// These loops make no calls, so that their state stays in registers.
///
/// # Safety
/// Each pass reads eight bytes at each `ip`, which then moves down by at
/// most seven, and writes at most five bytes (one-byte table) or ten
/// (two-byte table) at each `op`. The caller picks `iters` so that this
/// stays in bounds.
#[inline(always)]
unsafe fn pass4_x1(t: &[u16; SIZE], s: &mut [Stream; 4], iters: usize) {
    let [Stream { bits: mut b0, ip: mut i0, op: mut o0 }, Stream { bits: mut b1, ip: mut i1, op: mut o1 }, Stream { bits: mut b2, ip: mut i2, op: mut o2 }, Stream { bits: mut b3, ip: mut i3, op: mut o3 }] =
        *s;
    for _ in 0..iters {
        for k in 0..5 {
            sym1!(t, b0, o0, k);
            sym1!(t, b1, o1, k);
            sym1!(t, b2, o2, k);
            sym1!(t, b3, o3, k);
        }
        o0 = o0.add(5);
        o1 = o1.add(5);
        o2 = o2.add(5);
        o3 = o3.add(5);
        refill!(b0, i0);
        refill!(b1, i1);
        refill!(b2, i2);
        refill!(b3, i3);
    }
    *s = [
        Stream { bits: b0, ip: i0, op: o0 },
        Stream { bits: b1, ip: i1, op: o1 },
        Stream { bits: b2, ip: i2, op: o2 },
        Stream { bits: b3, ip: i3, op: o3 },
    ];
}

#[inline(always)]
unsafe fn pass4_x2(t: &[u32; SIZE], s: &mut [Stream; 4], iters: usize) {
    let [Stream { bits: mut b0, ip: mut i0, op: mut o0 }, Stream { bits: mut b1, ip: mut i1, op: mut o1 }, Stream { bits: mut b2, ip: mut i2, op: mut o2 }, Stream { bits: mut b3, ip: mut i3, op: mut o3 }] =
        *s;
    for _ in 0..iters {
        for _ in 0..5 {
            sym2!(t, b0, o0);
            sym2!(t, b1, o1);
            sym2!(t, b2, o2);
            sym2!(t, b3, o3);
        }
        refill!(b0, i0);
        refill!(b1, i1);
        refill!(b2, i2);
        refill!(b3, i3);
    }
    *s = [
        Stream { bits: b0, ip: i0, op: o0 },
        Stream { bits: b1, ip: i1, op: o1 },
        Stream { bits: b2, ip: i2, op: o2 },
        Stream { bits: b3, ip: i3, op: o3 },
    ];
}

/// The same for one stream.
#[inline(always)]
unsafe fn pass1_x1(t: &[u16; SIZE], s: &mut Stream, iters: usize) {
    let Stream { bits: mut b, ip: mut i, op: mut o } = *s;
    for _ in 0..iters {
        for k in 0..5 {
            sym1!(t, b, o, k);
        }
        o = o.add(5);
        refill!(b, i);
    }
    *s = Stream { bits: b, ip: i, op: o };
}

#[inline(always)]
unsafe fn pass1_x2(t: &[u32; SIZE], s: &mut Stream, iters: usize) {
    let Stream { bits: mut b, ip: mut i, op: mut o } = *s;
    for _ in 0..iters {
        for _ in 0..5 {
            sym2!(t, b, o);
        }
        refill!(b, i);
    }
    *s = Stream { bits: b, ip: i, op: o };
}

unsafe fn passes(dt: &DTable, double: bool, s: &mut [Stream], iters: usize) {
    match (s.len(), double) {
        (4, false) => pass4_x1(&dt.t, &mut *(s.as_mut_ptr() as *mut [Stream; 4]), iters),
        (4, true) => pass4_x2(&dt.t2, &mut *(s.as_mut_ptr() as *mut [Stream; 4]), iters),
        (_, false) => pass1_x1(&dt.t, &mut s[0], iters),
        (_, true) => pass1_x2(&dt.t2, &mut s[0], iters),
    }
}

/// [`pass4_x2`] in assembly, for x86-64 with BMI2, run for as long as every
/// stream is sure to have input and room for a whole pass. The loop needs
/// fifteen registers; a compiler leaves one of the bit buffers on the
/// stack, which stalls its stream and so all four.
///
/// # Safety
/// The streams must read at or above `lowest` and write below their `oend`;
/// the CPU must have BMI2.
#[cfg(target_arch = "x86_64")]
unsafe fn run4_x2_asm(t: &[u32; SIZE], s: &mut [Stream; 4], lowest: *const u8, oend: [*const u8; 4]) {
    #[repr(C)]
    struct Ctx {
        s: [Stream; 4],
        t: *const u32,
        lowest: *const u8,
        oend: [*const u8; 4],
    }
    let mut ctx = Ctx { s: *s, t: t.as_ptr(), lowest, oend };
    // Passes that can be made without looking again: one uses less than 8
    // bytes of input and writes at most 10 bytes, and may write one byte
    // past those.
    macro_rules! least {
        ($first:literal, $($ip:literal, $op:literal, $end:literal);*) => {
            concat!(
                "mov rax, ", $first, "\n",
                "sub rax, qword ptr [rsp + 8]\n",
                "shr rax, 3\n",
                $(
                    "mov rbx, ", $ip, "\n",
                    "sub rbx, qword ptr [rsp + 8]\n",
                    "shr rbx, 3\n",
                    "cmp rbx, rax\n",
                    "cmovb rax, rbx\n",
                    "mov rbx, qword ptr [rsp + ", $end, "]\n",
                    "sub rbx, ", $op, "\n",
                    "shr rbx, 4\n",
                    "cmp rbx, rax\n",
                    "cmovb rax, rbx\n",
                )*
            )
        };
    }
    // Shifts run on two of the processor's ports only, and are what
    // limits this loop, so the fields are taken without any: the symbols
    // by a second load, the byte count as the second byte of a register.
    macro_rules! lookup {
        ($b:literal, $o:literal) => {
            concat!(
                "shrx rax, ", $b, ", rbp\n",
                "mov ebx, dword ptr [rsp + rax*4 + 48]\n",
                "movzx eax, word ptr [rsp + rax*4 + 50]\n",
                "shlx ", $b, ", ", $b, ", rbx\n",
                "mov word ptr [", $o, "], ax\n",
                "movzx ebx, bh\n",
                "add ", $o, ", rbx"
            )
        };
    }
    macro_rules! all4 {
        () => {
            concat!(
                lookup!("r8", "rdi"), "\n",
                lookup!("r9", "rsi"), "\n",
                lookup!("r10", "rdx"), "\n",
                lookup!("r11", "rcx")
            )
        };
    }
    macro_rules! refill {
        ($b:literal, $i:literal) => {
            concat!(
                "xor eax, eax\n",
                "tzcnt rax, ", $b, "\n",
                "mov ", $b, ", rax\n",
                "shr ", $b, ", 3\n",
                "sub ", $i, ", ", $b, "\n",
                "mov ", $b, ", qword ptr [", $i, "]\n",
                "or ", $b, ", 1\n",
                "and eax, 7\n",
                "shlx ", $b, ", ", $b, ", rax"
            )
        };
    }
    // r8..r11: bit buffers   r12..r15: input positions
    // rdi, rsi, rdx, rcx: output positions   rbp: 53, the shift that leaves
    // a table index   rax, rbx: scratch   [rsp]: passes left
    // [rsp + 8]: lowest input position   [rsp + 16]: the four output ends
    // [rsp + 48]: a copy of the table, there because no register is left
    // to point at it
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "push rax",
        // Room for the table, touching each page on the way down.
        "sub rsp, 4096",
        "or qword ptr [rsp], 0",
        "sub rsp, 4144",
        "or qword ptr [rsp], 0",
        "mov rsi, qword ptr [rax + 96]",
        "lea rdi, [rsp + 48]",
        "mov ecx, 1024",
        "rep movsq",
        "lea rsi, [rax + 104]",
        "lea rdi, [rsp + 8]",
        "mov ecx, 5",
        "rep movsq",
        "mov r8, qword ptr [rax]",
        "mov r12, qword ptr [rax + 8]",
        "mov rdi, qword ptr [rax + 16]",
        "mov r9, qword ptr [rax + 24]",
        "mov r13, qword ptr [rax + 32]",
        "mov rsi, qword ptr [rax + 40]",
        "mov r10, qword ptr [rax + 48]",
        "mov r14, qword ptr [rax + 56]",
        "mov rdx, qword ptr [rax + 64]",
        "mov r11, qword ptr [rax + 72]",
        "mov r15, qword ptr [rax + 80]",
        "mov rcx, qword ptr [rax + 88]",
        "mov ebp, 53",
        "3:",
        least!("r12", "r12", "rdi", "16"; "r13", "rsi", "24"; "r14", "rdx", "32"; "r15", "rcx", "40"),
        "test rax, rax",
        "jz 4f",
        "mov qword ptr [rsp], rax",
        ".p2align 5",
        "2:",
        all4!(),
        all4!(),
        all4!(),
        all4!(),
        all4!(),
        refill!("r8", "r12"),
        refill!("r9", "r13"),
        refill!("r10", "r14"),
        refill!("r11", "r15"),
        "dec qword ptr [rsp]",
        "jnz 2b",
        "jmp 3b",
        "4:",
        "add rsp, 8240",
        "pop rax",
        "mov qword ptr [rax], r8",
        "mov qword ptr [rax + 8], r12",
        "mov qword ptr [rax + 16], rdi",
        "mov qword ptr [rax + 24], r9",
        "mov qword ptr [rax + 32], r13",
        "mov qword ptr [rax + 40], rsi",
        "mov qword ptr [rax + 48], r10",
        "mov qword ptr [rax + 56], r14",
        "mov qword ptr [rax + 64], rdx",
        "mov qword ptr [rax + 72], r11",
        "mov qword ptr [rax + 80], r15",
        "mov qword ptr [rax + 88], rcx",
        "pop rbp",
        "pop rbx",
        inout("rax") &mut ctx as *mut Ctx => _,
        out("rcx") _, out("rdx") _, out("rsi") _, out("rdi") _,
        out("r8") _, out("r9") _, out("r10") _, out("r11") _,
        out("r12") _, out("r13") _, out("r14") _, out("r15") _,
    );
    *s = ctx.s;
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2,lzcnt")]
unsafe fn passes_bmi2(dt: &DTable, double: bool, s: &mut [Stream], iters: usize) {
    match (s.len(), double) {
        (4, false) => pass4_x1(&dt.t, &mut *(s.as_mut_ptr() as *mut [Stream; 4]), iters),
        (4, true) => pass4_x2(&dt.t2, &mut *(s.as_mut_ptr() as *mut [Stream; 4]), iters),
        (_, false) => pass1_x1(&dt.t, &mut s[0], iters),
        (_, true) => pass1_x2(&dt.t2, &mut s[0], iters),
    }
}

type Passes = unsafe fn(&DTable, bool, &mut [Stream], usize);

fn pick_passes() -> Passes {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("bmi2") && std::is_x86_feature_detected!("lzcnt") {
        return passes_bmi2;
    }
    passes
}

#[cfg(feature = "prof")]
pub static HPROF: [std::sync::atomic::AtomicU64; 4] = [const { std::sync::atomic::AtomicU64::new(0) }; 4];

/// Literals below this size are not worth the two-byte table, which takes
/// some fifteen thousand cycles to build with nothing of it in the cache.
const X2_MIN: usize = 40_000;
/// The two-byte table is used when the literals compress to less than this
/// many sixteenths of their size: short codes are what make it pay.
const X2_RATIO: usize = 13;

/// Decodes the streams of `src`, whose bounds are in `b`, into the parts of
/// `dst` that end at `oend`.
fn decode_streams(
    dt: &mut DTable,
    src: &[u8],
    b: &[usize],
    dst: &mut [u8],
    oend: &[usize],
) -> Result<()> {
    let n = oend.len();
    let lowest = b[0];
    let fast = (0..n).all(|s| b[s + 1] - b[s] >= 8);
    let double = fast && dst.len() >= X2_MIN && src.len() * 16 < dst.len() * X2_RATIO;
    if double && !dt.have2 {
        #[cfg(feature = "prof")]
        let t0 = unsafe { core::arch::x86_64::_rdtsc() };
        dt.build2();
        #[cfg(feature = "prof")]
        crate::decode::PROF[6].fetch_add(unsafe { core::arch::x86_64::_rdtsc() } - t0, std::sync::atomic::Ordering::Relaxed);
    }
    let per_pass = if double { 10 } else { 5 };
    let sp = src.as_ptr();
    let dp = dst.as_mut_ptr();
    // Where each stream stands: the window's position in `src`, the bits of
    // it already used, and the position in `dst`.
    let mut pos = [0usize; 4];
    let mut used = [0u32; 4];
    let mut op = [0usize; 4];
    for s in 0..n {
        let last = src[b[s + 1] - 1];
        if last == 0 {
            return Err(Error::Corrupt("bit stream has no end mark"));
        }
        used[s] = last.leading_zeros() + 1;
        op[s] = if s == 0 { 0 } else { oend[s - 1] };
    }
    if fast {
        let run = pick_passes();
        // SAFETY: a stream is at least 8 bytes, so its window can be read.
        // `passes` is given a count that keeps every read at or above
        // `lowest` and every write inside the stream's part of `dst`.
        unsafe {
            let mut st = [Stream { bits: 0, ip: sp, op: dp }; 4];
            for s in 0..n {
                let ip = sp.add(b[s + 1] - 8);
                st[s] = Stream { bits: (rd64(ip) | 1) << used[s], ip, op: dp.add(op[s]) };
            }
            let room = |st: &Stream, s: usize| {
                let left_in = st.ip.offset_from(sp) as usize - lowest;
                let left_out = oend[s] - st.op.offset_from(dp) as usize;
                // A two-byte write may go one byte past what it decodes.
                (left_in / 7).min(left_out.saturating_sub(double as usize) / per_pass)
            };
            #[cfg(feature = "prof")]
            let t0 = core::arch::x86_64::_rdtsc();
            #[cfg(feature = "prof")]
            HPROF[2].fetch_add(src.len() as u64, std::sync::atomic::Ordering::Relaxed);
            #[cfg(target_arch = "x86_64")]
            if n == 4 && double && std::is_x86_feature_detected!("bmi2") {
                let ends = [dp.add(oend[0]), dp.add(oend[1]), dp.add(oend[2]), dp.add(oend[3])].map(|p| p as *const u8);
                let low = sp.add(lowest);
                run4_x2_asm(&dt.t2, &mut *(st.as_mut_ptr() as *mut [Stream; 4]), low, ends);
                // The streams do not end together. The loop is fast only
                // with four, so those that have ended are replaced by one
                // that decodes zeros into a scratch buffer, 128 passes at
                // a time, until the others end too.
                const PASSES: usize = 128;
                let zeros = [0u8; PASSES * 8 + 8];
                let mut scratch = [0u8; PASSES * 16 + 32];
                loop {
                    let live: [bool; 4] = core::array::from_fn(|s| {
                        st[s].ip.offset_from(low) >= 8 && ends[s].offset_from(st[s].op) >= 16
                    });
                    if live == [false; 4] {
                        break;
                    }
                    let idle = Stream { bits: 1, ip: zeros.as_ptr().add(PASSES * 8), op: scratch.as_mut_ptr() };
                    let mut with: [Stream; 4] = core::array::from_fn(|s| if live[s] { st[s] } else { idle });
                    let stop: [*const u8; 4] = core::array::from_fn(|s| {
                        if live[s] { ends[s] } else { scratch.as_ptr().add(PASSES * 16) }
                    });
                    run4_x2_asm(&dt.t2, &mut with, low, stop);
                    let mut moved = false;
                    for s in 0..4 {
                        if live[s] {
                            moved |= with[s].op != st[s].op;
                            st[s] = with[s];
                        }
                    }
                    if !moved {
                        break;
                    }
                }
            }
            if n == 4 {
                loop {
                    let iters = (0..4).map(|s| room(&st[s], s)).min().unwrap();
                    if iters == 0 {
                        break;
                    }
                    #[cfg(feature = "prof")]
                    HPROF[3].fetch_add(iters as u64, std::sync::atomic::Ordering::Relaxed);
                    run(dt, double, &mut st[..], iters);
                }
            }
            #[cfg(feature = "prof")]
            {
                use std::sync::atomic::Ordering::Relaxed;
                HPROF[0].fetch_add(core::arch::x86_64::_rdtsc() - t0, Relaxed);
                HPROF[1].fetch_add((0..n).map(|s| st[s].op.offset_from(dp) as usize - op[s]).sum::<usize>() as u64, Relaxed);
            }
            // What is left of each stream, on its own.
            #[cfg(feature = "prof")]
            let t1 = core::arch::x86_64::_rdtsc();
            for s in 0..n {
                loop {
                    let iters = room(&st[s], s);
                    if iters == 0 {
                        break;
                    }
                    run(dt, double, &mut st[s..s + 1], iters);
                }
                #[cfg(feature = "prof")]
                if s == n - 1 {
                    crate::decode::PROF[7].fetch_add(core::arch::x86_64::_rdtsc() - t1, std::sync::atomic::Ordering::Relaxed);
                }
                pos[s] = st[s].ip.offset_from(sp) as usize;
                used[s] = st[s].bits.trailing_zeros();
                op[s] = st[s].op.offset_from(dp) as usize;
                // The window may start up to 8 bytes before the stream
                // does, once fewer than 8 bytes of the stream are left.
                if pos[s] < b[s] {
                    used[s] += 8 * (b[s] - pos[s]) as u32;
                    pos[s] = b[s];
                    if used[s] > 64 {
                        return Err(Error::Corrupt("Huffman stream length is wrong"));
                    }
                }
            }
        }
    }
    // The last few bytes of each stream, with every read checked.
    for s in 0..n {
        let stream = &src[b[s]..b[s + 1]];
        let mut br = if fast {
            RevBits::at(stream, pos[s] - b[s], used[s])
        } else {
            RevBits::new(stream)?
        };
        for byte in &mut dst[op[s]..oend[s]] {
            br.reload();
            let e = dt.t[br.peek(MAX_BITS)];
            br.skip((e & 0xff) as u32);
            *byte = (e >> 8) as u8;
        }
        if !br.finished() {
            return Err(Error::Corrupt("Huffman stream length is wrong"));
        }
    }
    Ok(())
}

/// Decodes one stream into `dst`.
pub(crate) fn decode1(dt: &mut DTable, src: &[u8], dst: &mut [u8]) -> Result<()> {
    if src.is_empty() {
        return Err(Error::Corrupt("empty bit stream"));
    }
    let n = dst.len();
    decode_streams(dt, src, &[0, src.len()], dst, &[n])
}

/// Decodes four streams, preceded by their jump table, into `dst`.
pub(crate) fn decode4(dt: &mut DTable, src: &[u8], dst: &mut [u8]) -> Result<()> {
    #[cfg(feature = "prof")]
    let t0 = unsafe { core::arch::x86_64::_rdtsc() };
    let r = decode4_inner(dt, src, dst);
    #[cfg(feature = "prof")]
    let _ = t0;
    r
}

fn decode4_inner(dt: &mut DTable, src: &[u8], dst: &mut [u8]) -> Result<()> {
    let n = dst.len();
    if src.len() < 10 {
        return Err(Error::Corrupt("Huffman streams too short"));
    }
    let l0 = u16::from_le_bytes([src[0], src[1]]) as usize;
    let l1 = u16::from_le_bytes([src[2], src[3]]) as usize;
    let l2 = u16::from_le_bytes([src[4], src[5]]) as usize;
    let b = [6, 6 + l0, 6 + l0 + l1, 6 + l0 + l1 + l2, src.len()];
    if b[3] >= src.len() || l0 == 0 || l1 == 0 || l2 == 0 {
        return Err(Error::Corrupt("Huffman stream sizes are wrong"));
    }
    let seg = (n + 3) / 4;
    if seg * 3 > n {
        return Err(Error::Corrupt("too few literals for four streams"));
    }
    decode_streams(dt, src, &b, dst, &[seg, 2 * seg, 3 * seg, n])
}

// ------------------------------------------------------------------ encoder

/// Encoding table: code and length for each byte.
#[derive(Clone)]
pub(crate) struct CTable {
    pub code: [u16; 256],
    pub len: [u8; 256],
    pub max_sym: usize,
    pub log: u32,
}

impl CTable {
    pub fn new() -> Self {
        CTable { code: [0; 256], len: [0; 256], max_sym: 0, log: 0 }
    }

    /// Bits needed to code a histogram with this table, or `None` if a byte
    /// that occurs has no code.
    pub fn cost_bits(&self, hist: &[u32; 256]) -> Option<u64> {
        let mut bits = 0u64;
        for s in 0..256 {
            if hist[s] != 0 {
                if self.len[s] == 0 {
                    return None;
                }
                bits += hist[s] as u64 * self.len[s] as u64;
            }
        }
        Some(bits)
    }

    /// Builds length-limited codes for a histogram with at least two bytes
    /// present.
    pub fn build(&mut self, hist: &[u32; 256], max_sym: usize, limit: u32) {
        // Symbols present, by increasing count.
        let mut order: [u16; 256] = [0; 256];
        let mut n = 0;
        for s in 0..=max_sym {
            if hist[s] != 0 {
                order[n] = s as u16;
                n += 1;
            }
        }
        let order = &mut order[..n];
        order.sort_unstable_by_key(|&s| (hist[s as usize], s));
        // Two-queue Huffman construction; nodes 0..n are leaves.
        let mut weight = [0u64; 512];
        let mut parent = [0u16; 512];
        for (i, &s) in order.iter().enumerate() {
            weight[i] = hist[s as usize] as u64;
        }
        let (mut leaf, mut node, mut made) = (0usize, n, n);
        while made < 2 * n - 1 {
            let mut pick = || {
                if leaf < n && (node >= made || weight[leaf] <= weight[node]) {
                    leaf += 1;
                    leaf - 1
                } else {
                    node += 1;
                    node - 1
                }
            };
            let a = pick();
            let b = pick();
            weight[made] = weight[a] + weight[b];
            parent[a] = made as u16;
            parent[b] = made as u16;
            made += 1;
        }
        let mut depth = [0u8; 512];
        for i in (0..2 * n - 2).rev() {
            depth[i] = depth[parent[i] as usize] + 1;
        }
        // Limit the lengths: cut at `limit`, then lengthen the cheapest
        // shorter codes until the code is valid again, then use up any slack.
        let mut len = [0u32; 256];
        let mut kraft = 0u64;
        let one = 1u64 << limit;
        for i in 0..n {
            len[i] = (depth[i] as u32).min(limit);
            kraft += one >> len[i];
        }
        while kraft > one {
            // The rarest symbol whose code can still grow.
            let i = (0..n).find(|&i| len[i] < limit).unwrap();
            let mut best = i;
            for j in i..n {
                if len[j] < limit && len[j] >= len[best] {
                    best = j;
                    if len[j] == limit - 1 {
                        break;
                    }
                }
            }
            kraft -= one >> (len[best] + 1);
            len[best] += 1;
        }
        for i in (0..n).rev() {
            while len[i] > 1 && kraft + (one >> len[i]) <= one {
                kraft += one >> len[i];
                len[i] -= 1;
            }
        }
        let log = (0..n).map(|i| len[i]).max().unwrap();
        // Codes in the order the decoder lays them out: longest first, then
        // by byte value.
        self.len = [0; 256];
        self.code = [0; 256];
        let mut rank = [0u32; 13];
        for (i, &s) in order.iter().enumerate() {
            self.len[s as usize] = len[i] as u8;
            rank[len[i] as usize] += 1;
        }
        let mut start = [0u32; 13];
        let mut next = 0u32;
        for l in (1..=log).rev() {
            start[l as usize] = next;
            next += rank[l as usize] << (log - l);
        }
        for s in 0..=max_sym {
            let l = self.len[s] as u32;
            if l != 0 {
                self.code[s] = (start[l as usize] >> (log - l)) as u16;
                start[l as usize] += 1 << (log - l);
            }
        }
        self.max_sym = max_sym;
        self.log = log;
    }

    /// Appends the tree description. Returns false if it cannot be written.
    pub fn write(&self, out: &mut Vec<u8>) -> bool {
        let n = self.max_sym; // the last weight is implied
        let mut w = [0u8; 256];
        for s in 0..n {
            w[s] = if self.len[s] == 0 { 0 } else { (self.log + 1 - self.len[s] as u32) as u8 };
        }
        let at = out.len();
        out.push(0);
        if n > 1 && compress_weights(out, &w[..n]) {
            let size = out.len() - at - 1;
            if size > 1 && size < n / 2 && size < 128 {
                out[at] = size as u8;
                return true;
            }
        }
        out.truncate(at + 1);
        if n > 128 {
            out.truncate(at);
            return false;
        }
        out[at] = (127 + n) as u8;
        for pair in w[..n].chunks(2) {
            out.push((pair[0] << 4) | pair.get(1).copied().unwrap_or(0));
        }
        true
    }
}

/// FSE-codes the weights with two states. Returns false if that is not
/// possible or not worthwhile.
fn compress_weights(out: &mut Vec<u8>, w: &[u8]) -> bool {
    let mut hist = [0u32; 13];
    let mut max = 0usize;
    for &x in w {
        hist[x as usize] += 1;
        max = max.max(x as usize);
    }
    let most = *hist.iter().max().unwrap() as usize;
    if most == w.len() || most == 1 {
        return false;
    }
    let log = fse::optimal_log(6, w.len(), max);
    let mut norm = [0i16; 13];
    fse::normalize(&mut norm[..=max], log, &hist[..=max], w.len() as u64, false);
    fse::write_ncount(out, &norm[..=max], log);
    let mut ct = fse::CTable::new();
    ct.build(&norm[..=max], log);
    let mut buf = [0u8; 300];
    // SAFETY: `buf` outlives the writer; 255 weights of at most 6 bits fit.
    let mut bw = unsafe { BitWriter::new(buf.as_mut_ptr(), buf.len()) };
    let mut st = [0u32; 2];
    let mut started = [false; 2];
    for i in (0..w.len()).rev() {
        let k = i & 1;
        if !started[k] {
            st[k] = ct.init(w[i]);
            started[k] = true;
        } else {
            let t = ct.tt[w[i] as usize];
            let nb = (st[k] + t.delta_bits) >> 16;
            bw.add((st[k] & ((1 << nb) - 1)) as u64, nb);
            st[k] = ct.states[((st[k] >> nb) as i32 + t.delta_state) as usize] as u32;
            bw.flush();
        }
    }
    let mask = (1u32 << log) - 1;
    bw.add((st[1] & mask) as u64, log);
    bw.flush();
    bw.add((st[0] & mask) as u64, log);
    bw.flush();
    match bw.finish() {
        Some(n) => {
            out.extend_from_slice(&buf[..n]);
            true
        }
        None => false,
    }
}

/// Encodes `src` as one stream at `dst`. Returns the length, or `None` if
/// it does not fit in `cap` bytes.
///
/// # Safety
/// `dst` must be valid for `cap` bytes.
/// Encodes `src`, last byte first, as one stream. Returns the length, or
/// `None` if `dst` is too small.
///
/// `t` holds, for each byte, its code in the top bits of a word and the
/// code's length in the low byte. Codes go in at the top of `c`, pushing the
/// earlier ones down, so that one shift and one OR add a code; the length
/// that the OR leaves in the low bits is below everything in use as long as
/// no more than 60 bits are held. `n` counts the bits held in its low byte.
///
/// # Safety
/// `dst` must be valid for `cap` bytes.
#[inline(always)]
unsafe fn encode1_body(t: &[u64; 256], five: bool, src: &[u8], dst: *mut u8, cap: usize) -> Option<usize> {
    if cap < 24 {
        return None;
    }
    let end = dst.add(cap - 16);
    let mut p = dst;
    let (mut c, mut n) = (0u64, 0u64);
    let mut i = src.len();
    macro_rules! put {
        ($c:ident, $n:ident) => {
            i -= 1;
            let e = *t.get_unchecked(*src.get_unchecked(i) as usize);
            $c = ($c >> (e & 63)) | e;
            $n = $n.wrapping_add(e);
        };
    }
    macro_rules! flush {
        () => {
            let held = (n & 0xff) as u32;
            core::ptr::write_unaligned(p as *mut u64, (c >> (64u32.wrapping_sub(held) & 63)).to_le());
            p = p.add((held >> 3) as usize);
            n = (held & 7) as u64;
        };
    }
    // A flush leaves up to 7 bits; four codes of 11 bits or five of 10 keep
    // the total within 60.
    let per = if five { 10 } else { 8 };
    while i % per != 0 {
        if p > end {
            return None;
        }
        put!(c, n);
        flush!();
    }
    // Codes are gathered in two words by turns, since each code added to a
    // word has to wait for the one before it.
    while i > 0 {
        if p > end {
            return None;
        }
        let (mut c1, mut n1) = (0u64, 0u64);
        if five {
            put!(c, n);
            put!(c, n);
            put!(c, n);
            put!(c, n);
            put!(c, n);
            put!(c1, n1);
            put!(c1, n1);
            put!(c1, n1);
            put!(c1, n1);
            put!(c1, n1);
        } else {
            put!(c, n);
            put!(c, n);
            put!(c, n);
            put!(c, n);
            put!(c1, n1);
            put!(c1, n1);
            put!(c1, n1);
            put!(c1, n1);
        }
        flush!();
        // The second word goes on top of the few bits left of the first.
        let held = n1 & 0xff;
        c = (c >> held) | c1;
        n += held;
        flush!();
    }
    // The end mark.
    c = (c >> 1) | 1 << 63;
    n += 1;
    flush!();
    Some(p.offset_from(dst) as usize + (n > 0) as usize)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn encode1_bmi2(t: &[u64; 256], five: bool, src: &[u8], dst: *mut u8, cap: usize) -> Option<usize> {
    encode1_body(t, five, src, dst, cap)
}

unsafe fn encode1(t: &[u64; 256], five: bool, src: &[u8], dst: *mut u8, cap: usize) -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("bmi2") {
            return encode1_bmi2(t, five, src, dst, cap);
        }
    }
    encode1_body(t, five, src, dst, cap)
}

/// Encodes `src` into `dst` as one stream or as four with a jump table.
/// Returns the length, or `None` if `dst` is too small.
///
/// # Safety
/// `dst` must be valid for writing `cap` bytes.
pub(crate) unsafe fn encode(ct: &CTable, src: &[u8], dst: *mut u8, cap: usize, four: bool) -> Option<usize> {
    let mut t = [0u64; 256];
    let mut longest = 0;
    for s in 0..256 {
        let len = ct.len[s] as u32;
        if len != 0 {
            t[s] = (ct.code[s] as u64) << (64 - len) | len as u64;
            longest = longest.max(len);
        }
    }
    let (t, five) = (&t, longest <= 10);
    if !four {
        return encode1(t, five, src, dst, cap);
    }
    if cap < 6 + 4 * 16 {
        return None;
    }
    let seg = (src.len() + 3) / 4;
    let mut at = 6;
    for s in 0..4 {
        let part = &src[(s * seg).min(src.len())..((s + 1) * seg).min(src.len())];
        let n = encode1(t, five, part, dst.add(at), cap - at)?;
        if s < 3 {
            if n > u16::MAX as usize {
                return None;
            }
            dst.add(s * 2).copy_from_nonoverlapping((n as u16).to_le_bytes().as_ptr(), 2);
        }
        at += n;
    }
    Some(at)
}

/// Counts bytes. Returns (largest byte present, highest count).
///
/// Eight tables are used in turn: adding to a count that was just added to
/// has to wait for it, and literals are often runs of few distinct bytes.
/// The tables are padded so that no two counts of one byte are a multiple
/// of 4096 bytes apart, which the processor would take for the same place.
pub(crate) fn histogram(src: &[u8], hist: &mut [u32; 256]) -> (usize, u32) {
    let mut h = [[0u32; 320]; 8];
    let mut chunks = src.chunks_exact(8);
    for c in &mut chunks {
        let v = u64::from_le_bytes(c.try_into().unwrap());
        h[0][v as u8 as usize] += 1;
        h[1][(v >> 8) as u8 as usize] += 1;
        h[2][(v >> 16) as u8 as usize] += 1;
        h[3][(v >> 24) as u8 as usize] += 1;
        h[4][(v >> 32) as u8 as usize] += 1;
        h[5][(v >> 40) as u8 as usize] += 1;
        h[6][(v >> 48) as u8 as usize] += 1;
        h[7][(v >> 56) as usize] += 1;
    }
    for &b in chunks.remainder() {
        h[0][b as usize] += 1;
    }
    let (mut max_sym, mut most) = (0, 0);
    for s in 0..256 {
        let c = h[0][s] + h[1][s] + h[2][s] + h[3][s] + h[4][s] + h[5][s] + h[6][s] + h[7][s];
        hist[s] = c;
        if c != 0 {
            max_sym = s;
            most = most.max(c);
        }
    }
    (max_sym, most)
}

/// The table log to use for `n` literals.
pub(crate) fn optimal_log(n: usize, max_sym: usize) -> u32 {
    let n32 = n.max(2) as u32;
    let max_bits_src = highbit(n32 - 1).saturating_sub(1);
    let min_bits = (highbit(n32) + 1).min(highbit(max_sym.max(1) as u32) + 2);
    MAX_BITS.min(max_bits_src).max(min_bits).clamp(5, MAX_BITS)
}

//! Decompression of Zstandard frames (RFC 8878).

use crate::bits::{rd64, RevBits};
use crate::fse::{self, MAX_SYMS};
use crate::huf;
use crate::xxh::xxh64;
use crate::{Error, Result};
use core::ptr;

mod par;
#[cfg(feature = "prof")]
pub use par::PAR_PROF;

pub(crate) const MAGIC: u32 = 0xFD2F_B528;
pub(crate) const BLOCK_MAX: usize = 128 * 1024;
/// Bytes a fast copy may touch beyond what it was asked for.
const SLACK: usize = 64;

pub(crate) const LL_BASE: [u32; 36] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 24, 28, 32, 40, 48, 64,
    0x80, 0x100, 0x200, 0x400, 0x800, 0x1000, 0x2000, 0x4000, 0x8000, 0x10000,
];
pub(crate) const LL_BITS: [u8; 36] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 6, 7, 8, 9, 10, 11,
    12, 13, 14, 15, 16,
];
pub(crate) const ML_BASE: [u32; 53] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27,
    28, 29, 30, 31, 32, 33, 34, 35, 37, 39, 41, 43, 47, 51, 59, 67, 83, 99, 0x83, 0x103, 0x203,
    0x403, 0x803, 0x1003, 0x2003, 0x4003, 0x8003, 0x10003,
];
pub(crate) const ML_BITS: [u8; 53] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16,
];
pub(crate) const LL_DEFAULT: [i16; 36] = [
    4, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 2, 1, 1, 1, 1,
    1, -1, -1, -1, -1,
];
pub(crate) const ML_DEFAULT: [i16; 53] = [
    1, 4, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1, -1,
];
pub(crate) const OF_DEFAULT: [i16; 29] = [
    1, 1, 1, 1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1,
];
pub(crate) const LL_DEFAULT_LOG: u32 = 6;
pub(crate) const ML_DEFAULT_LOG: u32 = 6;
pub(crate) const OF_DEFAULT_LOG: u32 = 5;
pub(crate) const LL_MAX_LOG: u32 = 9;
pub(crate) const ML_MAX_LOG: u32 = 9;
pub(crate) const OF_MAX_LOG: u32 = 8;
pub(crate) const OF_MAX_CODE: usize = 31;

#[cfg(feature = "prof")]
pub static PROF: [std::sync::atomic::AtomicU64; 8] = [const { std::sync::atomic::AtomicU64::new(0) }; 8];

/// One state of a sequence decoding table: where the next state starts, how
/// many extra bits the code takes, how many bits the next state takes, and
/// the code's base value. Eight bytes, so a table index scales to an address.
#[derive(Clone, Copy, Default)]
#[repr(C, align(8))]
struct SeqEntry {
    next: u16,
    extra: u8,
    bits: u8,
    base: u32,
}

#[inline(always)]
fn pack(base: u32, next: u16, extra: u8, bits: u8) -> SeqEntry {
    SeqEntry { next, extra, bits, base }
}

/// A decoded sequence, waiting to be copied.
#[derive(Clone, Copy)]
#[repr(C)]
struct Seq {
    ll: u32,
    ml: u32,
    /// Sixty-four bits so that an offset can also name one of the three
    /// offsets a block starts with, when those are not yet known (see
    /// `par`).
    off: u64,
}

/// Sequences decoded before any is copied.
const BATCH: usize = 64;

/// What the sequence decoder carries from one sequence to the next: the bit
/// reader (`c` is the eight bytes at `p`, of which the top `used` bits are
/// spent), the three FSE states and the last three offsets.
struct SeqState {
    c: u64,
    used: u32,
    p: *const u8,
    start: *const u8,
    ll_s: usize,
    ml_s: usize,
    of_s: usize,
    reps: [usize; 3],
}

impl SeqState {
    #[inline(always)]
    fn read(&mut self, n: u32) -> usize {
        let v = ((self.c << (self.used & 63)) >> 1 >> (63 - n)) as usize;
        self.used += n;
        v
    }

    /// # Safety
    /// `p` and `start` must describe a stream as [`RevBits`] holds it.
    unsafe fn reload(&mut self) {
        let room = self.p.offset_from(self.start) as usize;
        if self.used > 64 || room == 0 {
            return;
        }
        let nb = ((self.used >> 3) as usize).min(room);
        self.p = self.p.sub(nb);
        self.used -= (nb as u32) * 8;
        self.c = rd64(self.p);
    }

    /// The offset a sequence means: a new one, or one of the last three.
    /// Written without branches, since which it is can rarely be predicted.
    #[inline(always)]
    fn offset(reps: &mut [usize; 3], ofb: u32, raw: usize, ll: usize) -> usize {
        let sel = core::hint::select_unpredictable::<usize>;
        let [r1, r2, r3] = *reps;
        let is_new = ofb > 1;
        let idx = raw + (ll == 0) as usize;
        let mut cand = sel(idx == 1, r2, r1);
        cand = sel(idx == 2, r3, cand);
        cand = sel(idx == 3, r1.wrapping_sub(1), cand);
        let offset = sel(is_new, raw, cand);
        *reps = [offset, sel(is_new | (idx >= 1), r1, r2), sel(is_new | (idx >= 2), r2, r3)];
        offset
    }

    /// Decodes one sequence with no assumption about how many bits are on
    /// hand. `last` is true for the final sequence of a block, which is not
    /// followed by a state update.
    ///
    /// # Safety
    /// As for [`SeqState::reload`].
    unsafe fn one(&mut self, t: &Tables, last: bool) -> Seq {
        let le = t.ll.t[self.ll_s & 511];
        let me = t.ml.t[self.ml_s & 511];
        let oe = t.of.t[self.of_s & 511];
        let (llb, mlb, ofb) = (le.extra as u32, me.extra as u32, oe.extra as u32);
        let raw = oe.base as usize + self.read(ofb);
        let ml = me.base as usize + self.read(mlb);
        if ofb + mlb + llb >= 31 {
            self.reload();
        }
        let ll = le.base as usize + self.read(llb);
        if !last {
            self.ll_s = le.next as usize + self.read(le.bits as u32);
            self.ml_s = me.next as usize + self.read(me.bits as u32);
            self.of_s = oe.next as usize + self.read(oe.bits as u32);
        }
        self.reload();
        let off = Self::offset(&mut self.reps, ofb, raw, ll);
        Seq { ll: ll as u32, ml: ml as u32, off: off as u64 }
    }
}

/// The three sequence tables, laid out so that one pointer reaches all.
#[repr(C)]
struct Tables {
    ll: SeqTable,
    ml: SeqTable,
    of: SeqTable,
}

const ML_AT: usize = core::mem::offset_of!(Tables, ml);
const OF_AT: usize = core::mem::offset_of!(Tables, of);

/// Decodes sequences into `out` for as long as each can be read from the
/// eight bytes on hand, with at least eight bytes of the stream still ahead.
/// Returns how many were decoded. The loop makes no calls, so that its state
/// stays in registers.
///
/// `room` counts the unread bits of `c`, which are its low bits. A field of
/// `n` bits is `(c >> (room - n))` cut to `n` bits, which costs the same
/// whether `n` is zero or not. If a sequence needs more bits than are left,
/// `room` goes negative; nothing of that sequence is kept and the caller
/// decodes it the slow way.
///
/// # Safety
/// As for [`SeqState::reload`].
#[inline(always)]
unsafe fn decode_run_body(st: &mut SeqState, t: &Tables, out: &mut [Seq]) -> usize {
    let (mut c, mut p, start) = (st.c, st.p, st.start);
    let (mut ll_s, mut ml_s, mut of_s) = (st.ll_s, st.ml_s, st.of_s);
    let mut reps = st.reps;
    if st.used > 64 {
        return 0;
    }
    let mut room = 64 - st.used as i32;
    let limit = start.wrapping_add(8);
    let mut done = 0;
    macro_rules! take {
        ($n:expr) => {{
            let n = $n as u32;
            room -= n as i32;
            (c >> (room as u32 & 63)) & ((1u64 << n) - 1)
        }};
    }
    for slot in out.iter_mut() {
        if p < limit {
            break;
        }
        let le = &t.ll.t[ll_s & 511];
        let me = &t.ml.t[ml_s & 511];
        let oe = &t.of.t[of_s & 511];
        let before = room;
        let ofb = oe.extra;
        let raw = oe.base.wrapping_add(take!(ofb) as u32);
        let ml = me.base.wrapping_add(take!(me.extra) as u32);
        let ll = le.base.wrapping_add(take!(le.extra) as u32);
        let ll_n = le.next as usize + take!(le.bits) as usize;
        let ml_n = me.next as usize + take!(me.bits) as usize;
        let of_n = oe.next as usize + take!(oe.bits) as usize;
        if room < 0 {
            room = before;
            break;
        }
        (ll_s, ml_s, of_s) = (ll_n, ml_n, of_n);
        // Step back over the bytes that are used up.
        p = p.sub(((64 - room) >> 3) as usize);
        room = 57 + ((room - 1) & 7);
        c = rd64(p);
        let off = SeqState::offset(&mut reps, ofb as u32, raw as usize, ll as usize);
        *slot = Seq { ll, ml, off: off as u64 };
        done += 1;
    }
    (st.c, st.used, st.p) = (c, (64 - room) as u32, p);
    (st.ll_s, st.ml_s, st.of_s) = (ll_s, ml_s, of_s);
    st.reps = reps;
    done
}

unsafe fn decode_run(st: &mut SeqState, t: &Tables, out: &mut [Seq]) -> usize {
    decode_run_body(st, t, out)
}

/// [`decode_run`] in assembly, for x86-64 with BMI2. Compilers keep this
/// loop's dozen live values on the stack; written by hand they fit the
/// registers, and the loop is about half as long.
///
/// # Safety
/// As for [`SeqState::reload`]; the CPU must have BMI2. States must index
/// inside their tables, which [`fse::build_dtable`] guarantees.
#[cfg(target_arch = "x86_64")]
unsafe fn decode_run_bmi2(st: &mut SeqState, t: &Tables, out: &mut [Seq]) -> usize {
    if st.used > 64 || out.is_empty() {
        return 0;
    }
    const _: () = assert!(core::mem::size_of::<SeqEntry>() == 8 && core::mem::size_of::<Seq>() == 16);
    let first = out.as_mut_ptr();
    let mut cur = first;
    let end = first.add(out.len());
    let limit = st.start.wrapping_add(8);
    let mut room = 64 - st.used;
    let [mut r1, mut r2, mut r3] = st.reps;
    // rdi: where the next sequence goes     rdx: position in the stream
    // r8, r9, r10: literal length, match length and offset states
    // r11: the eight bytes at rdx           ecx: unread bits in r11 (low)
    // r12: tables                           r13, r14, r15: last three offsets
    // [rsp]: end of output  [rsp+8]: lowest position to read at
    //
    // Nothing is changed for good until all of a sequence's bits are known
    // to be on hand, so that leaving early needs nothing undone.
    core::arch::asm!(
        "push rbx",
        "push rbp",
        "push {limit}",
        "push {end}",
        ".p2align 5",
        "2:",
        "cmp rdx, qword ptr [rsp + 8]",
        "jb 3f",
        "mov dword ptr [rdi + 8], ecx",
        // Offset code and its extra bits.
        "movzx eax, byte ptr [r12 + r10*8 + {of} + 2]",
        "sub ecx, eax",
        "shrx rsi, r11, rcx",
        "bzhi rsi, rsi, rax",
        "add esi, dword ptr [r12 + r10*8 + {of} + 4]",
        // Match length.
        "movzx eax, byte ptr [r12 + r9*8 + {ml} + 2]",
        "sub ecx, eax",
        "shrx rbx, r11, rcx",
        "bzhi rbx, rbx, rax",
        "add ebx, dword ptr [r12 + r9*8 + {ml} + 4]",
        "mov dword ptr [rdi + 4], ebx",
        // Literal length.
        "movzx eax, byte ptr [r12 + r8*8 + 2]",
        "sub ecx, eax",
        "shrx rbx, r11, rcx",
        "bzhi rbx, rbx, rax",
        "add ebx, dword ptr [r12 + r8*8 + 4]",
        "mov dword ptr [rdi], ebx",
        // Bits of the next states: literal length, match length, offset.
        "movzx eax, byte ptr [r12 + r8*8 + 3]",
        "sub ecx, eax",
        "shrx rbp, r11, rcx",
        "bzhi rbp, rbp, rax",
        "movzx eax, byte ptr [r12 + r9*8 + {ml} + 3]",
        "sub ecx, eax",
        "shrx rbx, r11, rcx",
        "bzhi rbx, rbx, rax",
        "movzx eax, byte ptr [r12 + r10*8 + {of} + 3]",
        "sub ecx, eax",
        "jl 4f",
        "movzx r8d, word ptr [r12 + r8*8]",
        "add r8, rbp",
        "movzx r9d, word ptr [r12 + r9*8 + {ml}]",
        "add r9, rbx",
        "shrx rbp, r11, rcx",
        "bzhi rbp, rbp, rax",
        "movzx eax, word ptr [r12 + r10*8 + {of}]",
        "cmp byte ptr [r12 + r10*8 + {of} + 2], 2",
        "lea r10, [rax + rbp]",
        "jb 6f",
        // A new offset, as most are.
        "mov r15, r14",
        "mov r14, r13",
        "mov r13, rsi",
        "5:",
        "mov qword ptr [rdi + 8], rsi",
        // Step back over the bytes that are used up.
        "lea eax, [rcx + 7]",
        "shr eax, 3",
        "lea rdx, [rdx + rax - 8]",
        "dec ecx",
        "and ecx, 7",
        "add ecx, 57",
        "mov r11, qword ptr [rdx]",
        "add rdi, 16",
        "cmp rdi, qword ptr [rsp]",
        "jne 2b",
        "jmp 3f",
        // One of the last three offsets: eax says which (3 = the last one,
        // less one).
        "6:",
        "cmp dword ptr [rdi], 1",
        "adc esi, 0",
        "mov eax, esi",
        "lea rbx, [r13 - 1]",
        "mov rsi, r13",
        "cmp eax, 1",
        "cmove rsi, r14",
        "cmp eax, 2",
        "cmove rsi, r15",
        "cmovae r15, r14",
        "cmp eax, 3",
        "cmove rsi, rbx",
        "test eax, eax",
        "cmovne r14, r13",
        "mov r13, rsi",
        "jmp 5b",
        // Not enough bits: as things were before this sequence.
        "4:",
        "mov ecx, dword ptr [rdi + 8]",
        "3:",
        "add rsp, 16",
        "pop rbp",
        "pop rbx",
        ml = const ML_AT,
        of = const OF_AT,
        limit = in(reg) limit,
        end = in(reg) end,
        inout("rdi") cur,
        inout("rdx") st.p,
        inout("r8") st.ll_s,
        inout("r9") st.ml_s,
        inout("r10") st.of_s,
        inout("r11") st.c,
        inout("ecx") room,
        in("r12") t as *const Tables,
        inout("r13") r1,
        inout("r14") r2,
        inout("r15") r3,
        lateout("rax") _,
        lateout("rsi") _,
    );
    st.used = 64 - room;
    st.reps = [r1, r2, r3];
    cur.offset_from(first) as usize
}

/// Where the copying of a block's sequences stands.
struct Copy {
    lit: *const u8,
    /// Literals up to here can be copied sixteen bytes at a time.
    lit_fast: *const u8,
    lit_end: *const u8,
    o: *mut u8,
    /// Output up to here can be written sixteen bytes at a time.
    o_fast: *mut u8,
    o_end: *mut u8,
    frame: *const u8,
}

/// Copies a match of `ml` bytes from `offset` bytes back, in pieces that may
/// write up to 31 bytes past its end.
///
/// # Safety
/// The source must be readable and 32 bytes past the match's end writable.
#[inline(always)]
unsafe fn match_wild(mstart: *mut u8, ml: usize, offset: usize) {
    let m = mstart.sub(offset) as *const u8;
    if offset >= 16 {
        // Most matches are under 32 bytes; copying that many whatever
        // the length leaves one branch, and a predictable one.
        copy16(m, mstart);
        copy16(m.add(16), mstart.add(16));
        if ml > 32 {
            let mut k = 32;
            while k < ml {
                copy16(m.add(k), mstart.add(k));
                copy16(m.add(k + 16), mstart.add(k + 16));
                k += 32;
            }
        }
    } else {
        let mut m = m;
        if offset < 8 {
            const ADD: [usize; 8] = [0, 1, 2, 1, 4, 4, 4, 4];
            const SUB: [usize; 8] = [8, 8, 8, 7, 8, 9, 10, 11];
            *mstart = *m;
            *mstart.add(1) = *m.add(1);
            *mstart.add(2) = *m.add(2);
            *mstart.add(3) = *m.add(3);
            m = m.add(ADD[offset]);
            ptr::copy_nonoverlapping(m, mstart.add(4), 4);
            m = m.sub(SUB[offset]);
        } else {
            copy8(m, mstart);
        }
        let mut k = 8;
        while k < ml {
            copy8(m.add(k), mstart.add(k));
            k += 8;
        }
    }
}

/// Copies sequences for as long as none comes near the end of a buffer or
/// is invalid. Returns how many were copied. The loop makes no calls.
///
/// # Safety
/// The pointers in `cp` must describe the literal and output buffers, with
/// `SLACK` bytes readable or writable beyond the two `fast` marks.
///
/// With `LONG`, 64 bytes of literals are copied whatever their number, so
/// that there is no hard-to-predict branch on it; that is worth its cost
/// only where the runs of literals are long.
#[inline(always)]
unsafe fn copy_run_body<const LONG: bool>(cp: &mut Copy, seqs: &[Seq]) -> usize {
    let (mut lit, mut o) = (cp.lit, cp.o);
    let (lit_fast, o_fast, frame) = (cp.lit_fast, cp.o_fast, cp.frame);
    let mut done = 0;
    for s in seqs {
        let (ll, ml, offset) = (s.ll as usize, s.ml as usize, s.off as usize);
        let lit_next = lit.wrapping_add(ll);
        let mstart = o.wrapping_add(ll);
        let end = mstart.wrapping_add(ml);
        if lit_next > lit_fast
            || end > o_fast
            || offset.wrapping_sub(1) >= (mstart as usize).wrapping_sub(frame as usize)
        {
            break;
        }
        copy16(lit, o);
        if LONG {
            copy16(lit.add(16), o.add(16));
            copy16(lit.add(32), o.add(32));
            copy16(lit.add(48), o.add(48));
            if ll > 64 {
                let mut k = 64;
                while k < ll {
                    copy16(lit.add(k), o.add(k));
                    copy16(lit.add(k + 16), o.add(k + 16));
                    k += 32;
                }
            }
        } else if ll > 16 {
            let mut k = 16;
            while k < ll {
                copy16(lit.add(k), o.add(k));
                k += 16;
            }
        }
        match_wild(mstart, ml, offset);
        lit = lit_next;
        o = end;
        done += 1;
    }
    cp.lit = lit;
    cp.o = o;
    done
}

unsafe fn copy_run(cp: &mut Copy, seqs: &[Seq]) -> usize {
    copy_run_body::<false>(cp, seqs)
}

unsafe fn copy_run_long(cp: &mut Copy, seqs: &[Seq]) -> usize {
    copy_run_body::<true>(cp, seqs)
}

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    LitLen,
    Offset,
    MatchLen,
}

#[derive(Clone, Copy, PartialEq)]
enum Have {
    Nothing,
    Default,
    Custom,
}

#[repr(C)]
struct SeqTable {
    t: [SeqEntry; 512],
    log: u32,
    have: Have,
}

impl SeqTable {
    fn new() -> Self {
        SeqTable { t: [SeqEntry::default(); 512], log: 0, have: Have::Nothing }
    }

    fn entry(kind: Kind, sym: u8, bits: u8, next: u16) -> SeqEntry {
        let s = sym as usize;
        let (base, extra) = match kind {
            Kind::LitLen => (LL_BASE[s], LL_BITS[s]),
            Kind::MatchLen => (ML_BASE[s], ML_BITS[s]),
            Kind::Offset => (if s < 2 { s as u32 } else { (1u32 << s) - 3 }, sym),
        };
        pack(base, next, extra, bits)
    }

    fn build(&mut self, kind: Kind, counts: &[i16], log: u32) -> Result<()> {
        let t = &mut self.t;
        fse::build_dtable(counts, log, |i, sym, bits, next| {
            t[i] = Self::entry(kind, sym, bits, next)
        })?;
        self.log = log;
        Ok(())
    }

    /// Sets the table up for a block. Returns the bytes read from `src`.
    fn set(&mut self, kind: Kind, mode: u8, src: &[u8]) -> Result<usize> {
        let (max_sym, max_log) = match kind {
            Kind::LitLen => (35, LL_MAX_LOG),
            Kind::Offset => (OF_MAX_CODE, OF_MAX_LOG),
            Kind::MatchLen => (52, ML_MAX_LOG),
        };
        match mode {
            0 => {
                if self.have != Have::Default {
                    match kind {
                        Kind::LitLen => self.build(kind, &LL_DEFAULT, LL_DEFAULT_LOG)?,
                        Kind::Offset => self.build(kind, &OF_DEFAULT, OF_DEFAULT_LOG)?,
                        Kind::MatchLen => self.build(kind, &ML_DEFAULT, ML_DEFAULT_LOG)?,
                    }
                    self.have = Have::Default;
                }
                Ok(0)
            }
            1 => {
                let sym = *src.first().ok_or(Error::Truncated)?;
                if sym as usize > max_sym {
                    return Err(Error::Corrupt("sequence code out of range"));
                }
                self.t[0] = Self::entry(kind, sym, 0, 0);
                self.log = 0;
                self.have = Have::Custom;
                Ok(1)
            }
            2 => {
                let mut counts = [0i16; MAX_SYMS];
                let (used, log, n) = fse::read_ncount(src, max_sym, max_log, &mut counts)?;
                self.have = Have::Nothing;
                self.build(kind, &counts[..n], log)?;
                self.have = Have::Custom;
                Ok(used)
            }
            _ => {
                if self.have == Have::Nothing {
                    return Err(Error::Corrupt("repeated table with none before it"));
                }
                Ok(0)
            }
        }
    }
}

/// Decompresses Zstandard frames. Reusing one value avoids setting the
/// tables up again for each call.
pub struct Decompressor {
    huf: huf::DTable,
    huf_ok: bool,
    tabs: Box<Tables>,
    reps: [usize; 3],
    lit: Vec<u8>,
    verify: bool,
    threads: usize,
    run: unsafe fn(&mut SeqState, &Tables, &mut [Seq]) -> usize,
}

impl Default for Decompressor {
    fn default() -> Self {
        Self::new()
    }
}

#[inline(always)]
unsafe fn copy16(s: *const u8, d: *mut u8) {
    ptr::copy_nonoverlapping(s, d, 16);
}

#[inline(always)]
unsafe fn copy8(s: *const u8, d: *mut u8) {
    ptr::copy_nonoverlapping(s, d, 8);
}

/// Copies one sequence with exact bounds. Returns the new literal and output
/// positions.
///
/// # Safety
/// The pointers must describe the literal buffer and the output buffer.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
unsafe fn exec_slow(
    lit: *const u8,
    lit_end: *const u8,
    o: *mut u8,
    o_end: *mut u8,
    frame: *const u8,
    ll: usize,
    ml: usize,
    offset: usize,
) -> Result<(*const u8, *mut u8)> {
    if ll > lit_end.offset_from(lit) as usize {
        return Err(Error::Corrupt("sequence needs more literals than the block has"));
    }
    let room = o_end.offset_from(o) as usize;
    if ll > room || ml > room - ll {
        return Err(Error::OutputTooSmall);
    }
    let mstart = o.add(ll);
    if offset == 0 || offset > mstart.offset_from(frame) as usize {
        return Err(Error::Corrupt("offset reaches before the start of the frame"));
    }
    ptr::copy_nonoverlapping(lit, o, ll);
    let m = mstart.sub(offset);
    if offset >= ml {
        ptr::copy_nonoverlapping(m, mstart, ml);
    } else {
        for k in 0..ml {
            *mstart.add(k) = *m.add(k);
        }
    }
    Ok((lit.add(ll), mstart.add(ml)))
}

/// What the start of a frame says.
enum Head {
    /// A skippable frame of this many bytes in all.
    Skip(usize),
    /// A frame whose first block starts at `pos`.
    Frame { pos: usize, block_max: usize, fcs: Option<u64>, checksum: bool },
}

fn frame_head(src: &[u8]) -> Result<Head> {
    let need = |n: usize| if src.len() < n { Err(Error::Truncated) } else { Ok(()) };
    need(4)?;
    let magic = u32::from_le_bytes(src[..4].try_into().unwrap());
    if magic & 0xFFFF_FFF0 == 0x184D_2A50 {
        need(8)?;
        let n = u32::from_le_bytes(src[4..8].try_into().unwrap()) as usize;
        need(8 + n)?;
        return Ok(Head::Skip(8 + n));
    }
    if magic != MAGIC {
        return Err(Error::BadMagic);
    }
    need(5)?;
    let fhd = src[4];
    if fhd & 8 != 0 {
        return Err(Error::Corrupt("reserved frame header bit is set"));
    }
    let single = fhd & 0x20 != 0;
    let mut pos = 5;
    let mut window = 0u64;
    if !single {
        need(pos + 1)?;
        let wd = src[pos];
        pos += 1;
        let wlog = 10 + (wd >> 3) as u32;
        if wlog > 31 {
            return Err(Error::Unsupported("window larger than 2 GiB"));
        }
        window = (1u64 << wlog) + ((1u64 << wlog) / 8) * (wd & 7) as u64;
    }
    let did_len = [0, 1, 2, 4][(fhd & 3) as usize];
    need(pos + did_len)?;
    if src[pos..pos + did_len].iter().any(|&b| b != 0) {
        return Err(Error::Unsupported("frame needs a dictionary"));
    }
    pos += did_len;
    let fcs_len = match fhd >> 6 {
        0 => single as usize,
        1 => 2,
        2 => 4,
        _ => 8,
    };
    need(pos + fcs_len)?;
    let mut b = [0u8; 8];
    b[..fcs_len].copy_from_slice(&src[pos..pos + fcs_len]);
    let mut fcs = u64::from_le_bytes(b);
    if fcs_len == 2 {
        fcs += 256;
    }
    pos += fcs_len;
    if single {
        window = fcs;
    }
    Ok(Head::Frame {
        pos,
        block_max: window.min(BLOCK_MAX as u64) as usize,
        fcs: (fcs_len != 0).then_some(fcs),
        checksum: fhd & 4 != 0,
    })
}

impl Decompressor {
    pub fn new() -> Self {
        Decompressor {
            huf: huf::DTable::new(),
            huf_ok: false,
            tabs: Box::new(Tables { ll: SeqTable::new(), ml: SeqTable::new(), of: SeqTable::new() }),
            reps: [1, 4, 8],
            lit: vec![0u8; BLOCK_MAX + SLACK],
            verify: true,
            threads: 1,
            run: {
                #[cfg(target_arch = "x86_64")]
                if std::is_x86_feature_detected!("bmi2") {
                    decode_run_bmi2
                } else {
                    decode_run
                }
                #[cfg(not(target_arch = "x86_64"))]
                decode_run
            },
        }
    }

    /// Whether to check a frame's content checksum when it has one (the
    /// default is to check).
    pub fn verify_checksum(&mut self, on: bool) -> &mut Self {
        self.verify = on;
        self
    }

    /// How many threads a call may use (the default is one). With more, the
    /// blocks of a frame are decoded on several threads at once and their
    /// content is put together in order on the calling thread.
    pub fn threads(&mut self, n: usize) -> &mut Self {
        self.threads = n.max(1);
        self
    }

    /// Decompresses every frame in `src` into `dst`. Returns the number of
    /// bytes written.
    pub fn decompress_into(&mut self, src: &[u8], dst: &mut [u8]) -> Result<usize> {
        // SAFETY: the pointer and length come from one slice.
        unsafe { self.run(src, dst.as_mut_ptr(), dst.len()) }
    }

    /// Decompresses every frame in `src`. `capacity` is the most the result
    /// may hold.
    pub fn decompress(&mut self, src: &[u8], capacity: usize) -> Result<Vec<u8>> {
        let mut v: Vec<u8> = Vec::new();
        v.try_reserve_exact(capacity).map_err(|_| Error::OutputTooSmall)?;
        // SAFETY: `run` writes only inside the capacity and returns how much
        // of it was filled from the start, without reading what it has not
        // written.
        unsafe {
            let n = self.run(src, v.as_mut_ptr(), capacity)?;
            v.set_len(n);
        }
        Ok(v)
    }

    unsafe fn run(&mut self, mut src: &[u8], out: *mut u8, cap: usize) -> Result<usize> {
        if src.is_empty() {
            return Err(Error::Truncated);
        }
        let mut op = 0;
        while !src.is_empty() {
            let (used, end) = if self.threads > 1 && cfg!(target_pointer_width = "64") {
                par::frame(self, src, out, cap, op)?
            } else {
                self.frame(src, out, cap, op)?
            };
            src = &src[used..];
            op = end;
        }
        Ok(op)
    }

    /// Decodes one frame. Returns (bytes of `src` used, new output length).
    unsafe fn frame(
        &mut self,
        src: &[u8],
        out: *mut u8,
        cap: usize,
        mut op: usize,
    ) -> Result<(usize, usize)> {
        let need = |n: usize| if src.len() < n { Err(Error::Truncated) } else { Ok(()) };
        let (mut pos, block_max, fcs, has_checksum) = match frame_head(src)? {
            Head::Skip(n) => return Ok((n, op)),
            Head::Frame { pos, block_max, fcs, checksum } => (pos, block_max, fcs, checksum),
        };

        self.reps = [1, 4, 8];
        self.huf_ok = false;
        self.tabs.ll.have = Have::Nothing;
        self.tabs.of.have = Have::Nothing;
        self.tabs.ml.have = Have::Nothing;
        let base = op;
        loop {
            need(pos + 3)?;
            let h = src[pos] as usize | (src[pos + 1] as usize) << 8 | (src[pos + 2] as usize) << 16;
            pos += 3;
            let last = h & 1 != 0;
            let size = h >> 3;
            match (h >> 1) & 3 {
                0 => {
                    need(pos + size)?;
                    if size > block_max {
                        return Err(Error::Corrupt("block larger than the frame allows"));
                    }
                    if size > cap - op {
                        return Err(Error::OutputTooSmall);
                    }
                    ptr::copy_nonoverlapping(src.as_ptr().add(pos), out.add(op), size);
                    pos += size;
                    op += size;
                }
                1 => {
                    need(pos + 1)?;
                    if size > block_max {
                        return Err(Error::Corrupt("block larger than the frame allows"));
                    }
                    if size > cap - op {
                        return Err(Error::OutputTooSmall);
                    }
                    ptr::write_bytes(out.add(op), src[pos], size);
                    pos += 1;
                    op += size;
                }
                2 => {
                    need(pos + size)?;
                    if size > block_max {
                        return Err(Error::Corrupt("block larger than the frame allows"));
                    }
                    #[cfg(feature = "prof")]
                    let t0 = core::arch::x86_64::_rdtsc();
                    let end = self.block(&src[pos..pos + size], out, cap, base, op)?;
                    #[cfg(feature = "prof")]
                    PROF[1].fetch_add(core::arch::x86_64::_rdtsc() - t0, std::sync::atomic::Ordering::Relaxed);
                    if end - op > block_max {
                        return Err(Error::Corrupt("block larger than the frame allows"));
                    }
                    pos += size;
                    op = end;
                }
                _ => return Err(Error::Corrupt("reserved block type")),
            }
            if last {
                break;
            }
        }
        if fcs.is_some_and(|n| (op - base) as u64 != n) {
            return Err(Error::Corrupt("frame content size is wrong"));
        }
        if has_checksum {
            need(pos + 4)?;
            let want = u32::from_le_bytes(src[pos..pos + 4].try_into().unwrap());
            pos += 4;
            if self.verify {
                let data = core::slice::from_raw_parts(out.add(base), op - base);
                if xxh64(data, 0) as u32 != want {
                    return Err(Error::ChecksumMismatch);
                }
            }
        }
        Ok((pos, op))
    }

    /// Decodes one compressed block. Returns the new output length.
    unsafe fn block(
        &mut self,
        blk: &[u8],
        out: *mut u8,
        cap: usize,
        base: usize,
        mut op: usize,
    ) -> Result<usize> {
        // ---- literals
        if blk.is_empty() {
            return Err(Error::Truncated);
        }
        let b0 = blk[0] as usize;
        let sf = (b0 >> 2) & 3;
        let get = |i: usize| blk.get(i).map(|&b| b as usize).ok_or(Error::Truncated);
        let lit_ptr: *const u8;
        let lit_len: usize;
        let lit_cap: usize;
        let rest: &[u8];
        match b0 & 3 {
            ty @ (0 | 1) => {
                let (hl, regen) = match sf {
                    1 => (2, (b0 >> 4) + (get(1)? << 4)),
                    3 => (3, (b0 >> 4) + (get(1)? << 4) + (get(2)? << 12)),
                    _ => (1, b0 >> 3),
                };
                if regen > BLOCK_MAX {
                    return Err(Error::Corrupt("too many literals"));
                }
                lit_len = regen;
                if ty == 0 {
                    if blk.len() < hl + regen {
                        return Err(Error::Truncated);
                    }
                    lit_ptr = blk.as_ptr().add(hl);
                    lit_cap = blk.len() - hl;
                    rest = &blk[hl + regen..];
                } else {
                    let byte = get(hl)? as u8;
                    self.lit[..regen].fill(byte);
                    lit_ptr = self.lit.as_ptr();
                    lit_cap = self.lit.len();
                    rest = &blk[hl + 1..];
                }
            }
            ty => {
                let (hl, regen, comp, four) = match sf {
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
                if regen > BLOCK_MAX {
                    return Err(Error::Corrupt("too many literals"));
                }
                if blk.len() < hl + comp {
                    return Err(Error::Truncated);
                }
                let mut data = &blk[hl..hl + comp];
                if ty == 2 {
                    self.huf_ok = false;
                    #[cfg(feature = "prof")]
                    let t0 = core::arch::x86_64::_rdtsc();
                    let used = self.huf.read(data)?;
                    #[cfg(feature = "prof")]
                    PROF[4].fetch_add(core::arch::x86_64::_rdtsc() - t0, std::sync::atomic::Ordering::Relaxed);
                    self.huf_ok = true;
                    data = &data[used..];
                } else if !self.huf_ok {
                    return Err(Error::Corrupt("repeated Huffman table with none before it"));
                }
                let dst = &mut self.lit[..regen];
                if four {
                    huf::decode4(&mut self.huf, data, dst)?;
                } else {
                    huf::decode1(&mut self.huf, data, dst)?;
                }
                lit_len = regen;
                lit_ptr = self.lit.as_ptr();
                lit_cap = self.lit.len();
                rest = &blk[hl + comp..];
            }
        }

        // ---- sequence tables
        #[cfg(feature = "prof")]
        let tseq = core::arch::x86_64::_rdtsc();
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
        if nseq == 0 {
            if rest.len() != at {
                return Err(Error::Corrupt("bytes after an empty sequence section"));
            }
            if lit_len > cap - op {
                return Err(Error::OutputTooSmall);
            }
            ptr::copy_nonoverlapping(lit_ptr, out.add(op), lit_len);
            return Ok(op + lit_len);
        }
        let modes = *rest.get(at).ok_or(Error::Truncated)?;
        at += 1;
        if modes & 3 != 0 {
            return Err(Error::Corrupt("reserved sequence mode bits are set"));
        }
        at += self.tabs.ll.set(Kind::LitLen, modes >> 6, &rest[at..])?;
        at += self.tabs.of.set(Kind::Offset, (modes >> 4) & 3, &rest[at.min(rest.len())..])?;
        at += self.tabs.ml.set(Kind::MatchLen, (modes >> 2) & 3, &rest[at.min(rest.len())..])?;
        if at >= rest.len() {
            return Err(Error::Truncated);
        }

        #[cfg(feature = "prof")]
        PROF[5].fetch_add(core::arch::x86_64::_rdtsc() - tseq, std::sync::atomic::Ordering::Relaxed);
        // ---- sequences
        // Sequences are decoded a batch at a time and then copied. Each of
        // the two loops is small enough to keep its state in registers,
        // which one loop doing both is not.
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
            reps: self.reps,
        };
        st.ll_s = st.read(self.tabs.ll.log);
        st.of_s = st.read(self.tabs.of.log);
        st.ml_s = st.read(self.tabs.ml.log);
        st.reload();
        let tables: &Tables = &self.tabs;
        let mut cp = Copy {
            lit: lit_ptr,
            lit_fast: lit_ptr.add(lit_len.min(lit_cap.saturating_sub(SLACK))),
            lit_end: lit_ptr.add(lit_len),
            o: out.add(op),
            o_fast: out.add(cap.saturating_sub(SLACK)),
            o_end: out.add(cap),
            frame: out.add(base),
        };
        let copy: unsafe fn(&mut Copy, &[Seq]) -> usize =
            if lit_len > 24 * nseq { copy_run_long } else { copy_run };
        let mut buf = [Seq { ll: 0, ml: 0, off: 0u64 }; BATCH];
        let mut left = nseq;
        while left != 0 {
            let want = left.min(BATCH);
            let mut n = 0;
            while n < want {
                // The last sequence of a block is never decoded by the run.
                let most = want.min(left - 1).max(n);
                #[cfg(feature = "prof")]
                let t0 = core::arch::x86_64::_rdtsc();
                n += (self.run)(&mut st, tables, &mut buf[n..most]);
                #[cfg(feature = "prof")]
                PROF[2].fetch_add(core::arch::x86_64::_rdtsc() - t0, std::sync::atomic::Ordering::Relaxed);
                if n < want {
                    buf[n] = st.one(tables, left - n == 1);
                    n += 1;
                }
            }
            left -= want;
            let mut done = 0;
            while done < want {
                #[cfg(feature = "prof")]
                let t0 = core::arch::x86_64::_rdtsc();
                done += copy(&mut cp, &buf[done..want]);
                #[cfg(feature = "prof")]
                PROF[0].fetch_add(core::arch::x86_64::_rdtsc() - t0, std::sync::atomic::Ordering::Relaxed);
                if done < want {
                    let s = buf[done];
                    (cp.lit, cp.o) = exec_slow(
                        cp.lit, cp.lit_end, cp.o, cp.o_end, cp.frame, s.ll as usize, s.ml as usize,
                        s.off as usize,
                    )?;
                    done += 1;
                }
            }
        }
        st.reload();
        if st.p != st.start || st.used != 64 {
            return Err(Error::Corrupt("sequence stream length is wrong"));
        }
        let (lit, o) = (cp.lit, cp.o);
        let [r1, r2, r3] = st.reps;
        op = o.offset_from(out) as usize;
        let lit_pos = lit.offset_from(lit_ptr) as usize;
        self.reps = [r1, r2, r3];
        #[cfg(feature = "prof")]
        {
            use std::sync::atomic::Ordering::Relaxed;
            PROF[3].fetch_add(nseq as u64, Relaxed);
        }
        let tail = lit_len - lit_pos;
        if tail > cap - op {
            return Err(Error::OutputTooSmall);
        }
        ptr::copy_nonoverlapping(lit_ptr.add(lit_pos), out.add(op), tail);
        Ok(op + tail)
    }
}

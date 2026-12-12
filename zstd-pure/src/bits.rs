//! Bit readers and writers.
//!
//! Zstandard has two bit orders. Table descriptions are read forwards, low
//! bit first. Entropy-coded streams are written forwards and read backwards:
//! the last byte holds a final set bit that marks where the data ends, and
//! the reader starts there and works toward the first byte.

use crate::{Error, Result};

#[inline(always)]
pub(crate) unsafe fn rd64(p: *const u8) -> u64 {
    u64::from_le(core::ptr::read_unaligned(p as *const u64))
}

#[inline(always)]
pub(crate) unsafe fn rd32(p: *const u8) -> u32 {
    u32::from_le(core::ptr::read_unaligned(p as *const u32))
}

#[inline(always)]
pub(crate) unsafe fn wr64(p: *mut u8, v: u64) {
    core::ptr::write_unaligned(p as *mut u64, v.to_le())
}

/// Reads a stream backwards.
///
/// `c` holds the eight bytes at `pos`. `used` counts the bits of `c` already
/// taken, from the top. `used > 64` means the reader ran off the start of the
/// stream, which a caller treats as damage; reads past that point return
/// arbitrary values but stay inside the stream's memory.
pub(crate) struct RevBits<'a> {
    src: &'a [u8],
    pub pos: usize,
    pub c: u64,
    pub used: u32,
}

impl<'a> RevBits<'a> {
    #[inline]
    pub fn new(src: &'a [u8]) -> Result<Self> {
        let n = src.len();
        if n == 0 {
            return Err(Error::Corrupt("empty bit stream"));
        }
        let last = src[n - 1];
        if last == 0 {
            return Err(Error::Corrupt("bit stream has no end mark"));
        }
        let pad = last.leading_zeros() + 1;
        if n >= 8 {
            let pos = n - 8;
            // SAFETY: pos + 8 == n.
            let c = unsafe { rd64(src.as_ptr().add(pos)) };
            Ok(RevBits { src, pos, c, used: pad })
        } else {
            let mut b = [0u8; 8];
            b[..n].copy_from_slice(src);
            Ok(RevBits { src, pos: 0, c: u64::from_le_bytes(b), used: pad + (8 - n as u32) * 8 })
        }
    }

    /// A reader over `src` (at least 8 bytes) whose window starts at `pos`
    /// (`pos + 8 <= src.len()`), with `used` bits of it taken.
    #[inline]
    pub fn at(src: &'a [u8], pos: usize, used: u32) -> Self {
        assert!(pos + 8 <= src.len());
        // SAFETY: checked above.
        let c = unsafe { rd64(src.as_ptr().add(pos)) };
        RevBits { src, pos, c, used }
    }

    #[inline(always)]
    pub fn peek(&self, n: u32) -> usize {
        ((self.c << (self.used & 63)) >> 1 >> (63 - n)) as usize
    }

    #[inline(always)]
    pub fn skip(&mut self, n: u32) {
        self.used += n;
    }

    #[inline(always)]
    pub fn read(&mut self, n: u32) -> usize {
        let v = self.peek(n);
        self.used += n;
        v
    }

    #[inline(always)]
    pub fn reload(&mut self) {
        if self.used > 64 {
            return;
        }
        if self.pos >= 8 {
            self.pos -= (self.used >> 3) as usize;
            self.used &= 7;
        } else if self.pos == 0 {
            return;
        } else {
            let nb = ((self.used >> 3) as usize).min(self.pos);
            self.pos -= nb;
            self.used -= (nb as u32) * 8;
        }
        // SAFETY: pos > 0 is only reached when src.len() >= 8, and pos only
        // decreases from src.len() - 8.
        self.c = unsafe { rd64(self.src.as_ptr().add(self.pos)) };
    }

    #[inline(always)]
    pub fn overflowed(&self) -> bool {
        self.used > 64
    }

    /// True when every bit has been read and none beyond.
    #[inline]
    pub fn finished(&mut self) -> bool {
        self.reload();
        self.pos == 0 && self.used == 64
    }
}

/// Reads low bit first from a slice; bits past the end read as zero and are
/// counted, so the caller can tell.
pub(crate) struct FwdBits<'a> {
    src: &'a [u8],
    pub bit: usize,
}

impl<'a> FwdBits<'a> {
    pub fn new(src: &'a [u8]) -> Self {
        FwdBits { src, bit: 0 }
    }
    /// Up to 24 bits at the current position, without moving.
    #[inline]
    pub fn peek(&self, n: u32) -> u32 {
        let byte = self.bit >> 3;
        let mut v = 0u32;
        for i in 0..4 {
            if let Some(&b) = self.src.get(byte + i) {
                v |= (b as u32) << (8 * i);
            }
        }
        (v >> (self.bit & 7)) & ((1u32 << n) - 1)
    }
    #[inline]
    pub fn skip(&mut self, n: u32) {
        self.bit += n as usize;
    }
    pub fn bytes(&self) -> usize {
        (self.bit + 7) >> 3
    }
}

/// Writes a stream that [`RevBits`] reads. Bits are added low first; the
/// buffer must have 8 spare bytes beyond what is written.
pub(crate) struct BitWriter {
    p: *mut u8,
    start: *mut u8,
    end: *mut u8,
    c: u64,
    n: u32,
}

impl BitWriter {
    /// # Safety
    /// `dst` must stay valid and unaliased while the writer is used.
    #[inline]
    pub unsafe fn new(dst: *mut u8, cap: usize) -> Self {
        BitWriter { p: dst, start: dst, end: dst.add(cap.saturating_sub(8)), c: 0, n: 0 }
    }

    /// Adds `n` bits (the value must have no bits above `n`). At most 57 bits
    /// may be added between flushes.
    #[inline(always)]
    pub fn add(&mut self, v: u64, n: u32) {
        debug_assert!(n == 64 || v >> n == 0);
        self.c |= v << (self.n & 63);
        self.n += n;
    }

    #[inline(always)]
    pub fn flush(&mut self) {
        // SAFETY: p <= end, and end leaves 8 bytes of room.
        unsafe {
            wr64(self.p, self.c);
            let nb = (self.n >> 3) as usize;
            self.p = self.p.add(nb);
            if self.p > self.end {
                self.p = self.end;
            }
            self.n &= 7;
            self.c = if nb >= 8 { 0 } else { self.c >> (nb * 8) };
        }
    }

    /// Writes the end mark and returns the stream's length, or `None` if the
    /// buffer was too small.
    #[inline]
    pub fn finish(mut self) -> Option<usize> {
        self.add(1, 1);
        self.flush();
        if self.p >= self.end {
            return None;
        }
        // SAFETY: both point into the same buffer.
        let len = unsafe { self.p.offset_from(self.start) } as usize;
        Some(len + (self.n > 0) as usize)
    }
}

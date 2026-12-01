//! ULEB128 and ZigZag primitives (spec §2.1, §2.2).

use crate::error::{Error, Result};

/// `0 -> 0, -1 -> 1, 1 -> 2, -2 -> 3, 2 -> 4, ...`
#[inline]
pub fn zigzag(n: i64) -> u64 {
    ((n << 1) ^ (n >> 63)) as u64
}

#[inline]
pub fn unzigzag(z: u64) -> i64 {
    ((z >> 1) as i64) ^ -((z & 1) as i64)
}

/// Append `x` as a ULEB128 varint.
#[inline]
pub fn put_uleb(x: u64, out: &mut Vec<u8>) {
    let mut x = x;
    while x >= 0x80 {
        out.push((x as u8 & 0x7F) | 0x80);
        x >>= 7;
    }
    out.push(x as u8);
}

/// A bounded read cursor over a byte slice.
///
/// `end` is the exclusive limit for the *current* structure (a record body, or
/// the whole buffer); reads past it are truncation errors rather than silent
/// spills into neighbouring data.
pub struct Cursor<'a> {
    buf: &'a [u8],
    pos: usize,
    end: usize,
}

impl<'a> Cursor<'a> {
    pub fn new(buf: &'a [u8], pos: usize, end: usize) -> Self {
        debug_assert!(pos <= end && end <= buf.len());
        Cursor { buf, pos, end }
    }

    #[inline]
    pub fn pos(&self) -> usize {
        self.pos
    }

    #[inline]
    pub fn remaining(&self) -> usize {
        self.end - self.pos
    }

    #[inline]
    pub fn set_pos(&mut self, pos: usize) {
        self.pos = pos;
    }

    pub fn take(&mut self, n: usize, what: &'static str) -> Result<&'a [u8]> {
        if self.remaining() < n {
            return Err(Error::Truncated { what });
        }
        let s = &self.buf[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }

    pub fn u8(&mut self, what: &'static str) -> Result<u8> {
        Ok(self.take(1, what)?[0])
    }

    pub fn uleb(&mut self, what: &'static str) -> Result<u64> {
        let mut shift: u32 = 0;
        let mut val: u64 = 0;
        loop {
            let b = self.u8(what)?;
            let payload = (b & 0x7F) as u64;
            // shift walks 0, 7, ..., 63; at 63 only one payload bit fits.
            if shift >= 64 || (shift == 63 && payload > 1) {
                return Err(Error::VarintOverflow);
            }
            val |= payload << shift;
            if b & 0x80 == 0 {
                return Ok(val);
            }
            shift += 7;
        }
    }

    pub fn zigzag_uleb(&mut self, what: &'static str) -> Result<i64> {
        Ok(unzigzag(self.uleb(what)?))
    }

    pub fn f32_le(&mut self, what: &'static str) -> Result<f32> {
        let b = self.take(4, what)?;
        Ok(f32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    pub fn f64_le(&mut self, what: &'static str) -> Result<f64> {
        let b = self.take(8, what)?;
        Ok(f64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }

    pub fn u16_le(&mut self, what: &'static str) -> Result<u16> {
        let b = self.take(2, what)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zigzag_table() {
        assert_eq!(zigzag(0), 0);
        assert_eq!(zigzag(-1), 1);
        assert_eq!(zigzag(1), 2);
        assert_eq!(zigzag(-2), 3);
        assert_eq!(zigzag(2), 4);
        for n in [-9_000_000_000i64, -1, 0, 1, 42, i64::MAX, i64::MIN] {
            assert_eq!(unzigzag(zigzag(n)), n, "roundtrip {n}");
        }
    }

    #[test]
    fn uleb_roundtrip() {
        for x in [0u64, 1, 0x7F, 0x80, 300, u32::MAX as u64, u64::MAX] {
            let mut v = Vec::new();
            put_uleb(x, &mut v);
            let mut c = Cursor::new(&v, 0, v.len());
            assert_eq!(c.uleb("t").unwrap(), x);
            assert_eq!(c.remaining(), 0);
        }
    }

    #[test]
    fn uleb_encoding_is_canonical() {
        let mut v = Vec::new();
        put_uleb(300, &mut v);
        assert_eq!(v, vec![0xAC, 0x02]);
    }

    #[test]
    fn uleb_overflow_rejected() {
        // Ten continuation bytes then a payload > 1 bit at shift 63.
        let buf = [0x80u8, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x02];
        let mut c = Cursor::new(&buf, 0, buf.len());
        assert!(matches!(c.uleb("t"), Err(Error::VarintOverflow)));
    }

    #[test]
    fn uleb_truncation_rejected() {
        let buf = [0x80u8];
        let mut c = Cursor::new(&buf, 0, buf.len());
        assert!(matches!(c.uleb("t"), Err(Error::Truncated { .. })));
    }
}

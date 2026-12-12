//! Finite State Entropy: table descriptions, decoding tables, and the
//! encoder's tables and count normalization.

use crate::bits::{FwdBits, RevBits};
use crate::{Error, Result};

pub(crate) const MAX_LOG: u32 = 9;
pub(crate) const MAX_SIZE: usize = 1 << MAX_LOG;
pub(crate) const MAX_SYMS: usize = 256;

#[inline(always)]
pub(crate) fn highbit(v: u32) -> u32 {
    31 - v.leading_zeros()
}

/// Reads a table description. Returns (bytes read, table log, symbols).
pub(crate) fn read_ncount(
    src: &[u8],
    max_sym: usize,
    max_log: u32,
    counts: &mut [i16; MAX_SYMS],
) -> Result<(usize, u32, usize)> {
    let mut b = FwdBits::new(src);
    let log = b.peek(4) + 5;
    b.skip(4);
    if log > max_log {
        return Err(Error::Corrupt("FSE table log too large"));
    }
    let mut remaining: i32 = (1 << log) + 1;
    let mut threshold: i32 = 1 << log;
    let mut nbits = log + 1;
    let mut sym = 0usize;
    while remaining > 1 {
        if sym > max_sym {
            return Err(Error::Corrupt("FSE table has too many symbols"));
        }
        let max = (2 * threshold - 1) - remaining;
        let v = b.peek(nbits) as i32;
        let low = v & (threshold - 1);
        let count = if low < max {
            b.skip(nbits - 1);
            low
        } else {
            b.skip(nbits);
            let c = v & (2 * threshold - 1);
            if c >= threshold {
                c - max
            } else {
                c
            }
        } - 1;
        remaining -= count.abs();
        counts[sym] = count as i16;
        sym += 1;
        if count == 0 {
            loop {
                let r = b.peek(2) as usize;
                b.skip(2);
                if sym + r > max_sym + 1 {
                    return Err(Error::Corrupt("FSE table has too many symbols"));
                }
                for _ in 0..r {
                    counts[sym] = 0;
                    sym += 1;
                }
                if r != 3 {
                    break;
                }
            }
        }
        while remaining < threshold {
            nbits -= 1;
            threshold >>= 1;
        }
    }
    if remaining != 1 {
        return Err(Error::Corrupt("FSE table counts do not add up"));
    }
    let bytes = b.bytes();
    if bytes > src.len() {
        return Err(Error::Truncated);
    }
    Ok((bytes, log, sym))
}

/// Lays the symbols out over the table. Returns false if the counts are not
/// a valid distribution for this size.
pub(crate) fn spread(counts: &[i16], log: u32, tsym: &mut [u8; MAX_SIZE]) -> bool {
    let size = 1usize << log;
    let mask = size - 1;
    let mut high = size - 1;
    for (s, &c) in counts.iter().enumerate() {
        if c == -1 {
            tsym[high] = s as u8;
            high = high.wrapping_sub(1);
        }
    }
    let step = (size >> 1) + (size >> 3) + 3;
    let mut pos = 0usize;
    for (s, &c) in counts.iter().enumerate() {
        for _ in 0..c.max(0) {
            tsym[pos] = s as u8;
            pos = (pos + step) & mask;
            while pos > high {
                pos = (pos + step) & mask;
            }
        }
    }
    pos == 0
}

/// One state of a plain FSE decoding table.
#[derive(Clone, Copy, Default)]
pub(crate) struct DEntry {
    pub next: u16,
    pub sym: u8,
    pub bits: u8,
}

/// Builds a decoding table, calling `put(state, symbol, bits, next)`.
pub(crate) fn build_dtable(
    counts: &[i16],
    log: u32,
    mut put: impl FnMut(usize, u8, u8, u16),
) -> Result<()> {
    let size = 1usize << log;
    let mut tsym = [0u8; MAX_SIZE];
    if !spread(counts, log, &mut tsym) {
        return Err(Error::Corrupt("FSE table cannot be built"));
    }
    let mut next = [0u16; MAX_SYMS];
    for (s, &c) in counts.iter().enumerate() {
        next[s] = if c == -1 { 1 } else { c as u16 };
    }
    for (i, &s) in tsym[..size].iter().enumerate() {
        let x = next[s as usize] as u32;
        next[s as usize] += 1;
        let nb = log - highbit(x);
        // Whatever bits are read, the next state stays inside the table.
        // The sequence decoder relies on this to index without a check.
        if ((x + 1) << nb) as usize > 2 * size {
            return Err(Error::Corrupt("FSE table cannot be built"));
        }
        put(i, s, nb as u8, ((x << nb) - size as u32) as u16);
    }
    Ok(())
}

/// Decodes the Huffman weights: an FSE stream with two interleaved states.
/// Returns the number of weights.
pub(crate) fn decode_weights(src: &[u8], out: &mut [u8; 256]) -> Result<usize> {
    let mut counts = [0i16; MAX_SYMS];
    let (used, log, nsym) = read_ncount(src, 255, 6, &mut counts)?;
    let mut t = [DEntry::default(); 64];
    build_dtable(&counts[..nsym], log, |i, sym, bits, next| t[i] = DEntry { next, sym, bits })?;
    let mut br = RevBits::new(&src[used..])?;
    let mask = (1usize << log) - 1;
    let mut s1 = br.read(log);
    let mut s2 = br.read(log);
    br.reload();
    let mut n = 0usize;
    loop {
        if n + 2 > 255 {
            return Err(Error::Corrupt("too many Huffman weights"));
        }
        let e = t[s1 & mask];
        out[n] = e.sym;
        n += 1;
        s1 = e.next as usize + br.read(e.bits as u32);
        br.reload();
        if br.overflowed() {
            out[n] = t[s2 & mask].sym;
            n += 1;
            break;
        }
        if n + 2 > 255 {
            return Err(Error::Corrupt("too many Huffman weights"));
        }
        let e = t[s2 & mask];
        out[n] = e.sym;
        n += 1;
        s2 = e.next as usize + br.read(e.bits as u32);
        br.reload();
        if br.overflowed() {
            out[n] = t[s1 & mask].sym;
            n += 1;
            break;
        }
    }
    Ok(n)
}

// ------------------------------------------------------------------ encoder

/// Per-symbol transform of the encoder.
#[derive(Clone, Copy, Default)]
pub(crate) struct SymTT {
    pub delta_bits: u32,
    pub delta_state: i32,
}

/// An FSE encoding table.
#[derive(Clone)]
pub(crate) struct CTable {
    pub log: u32,
    /// Symbols the table was built for.
    pub nsym: usize,
    pub states: [u16; MAX_SIZE],
    pub tt: [SymTT; MAX_SYMS],
}

impl CTable {
    pub fn new() -> Box<Self> {
        Box::new(CTable { log: 0, nsym: 0, states: [0; MAX_SIZE], tt: [SymTT::default(); MAX_SYMS] })
    }

    /// Builds the table for `counts` (one entry per symbol).
    pub fn build(&mut self, counts: &[i16], log: u32) {
        let size = 1usize << log;
        self.log = log;
        self.nsym = counts.len();
        let mut tsym = [0u8; MAX_SIZE];
        let ok = spread(counts, log, &mut tsym);
        debug_assert!(ok);
        let mut cumul = [0u32; MAX_SYMS + 1];
        for (s, &c) in counts.iter().enumerate() {
            cumul[s + 1] = cumul[s] + if c == -1 { 1 } else { c as u32 };
        }
        for (u, &s) in tsym[..size].iter().enumerate() {
            let c = &mut cumul[s as usize];
            self.states[*c as usize] = (size + u) as u16;
            *c += 1;
        }
        let mut total = 0i32;
        for (s, &c) in counts.iter().enumerate() {
            self.tt[s] = match c {
                0 => SymTT { delta_bits: ((log + 1) << 16) - (1 << log), delta_state: 0 },
                -1 | 1 => {
                    total += 1;
                    SymTT { delta_bits: (log << 16) - (1 << log), delta_state: total - 2 }
                }
                n => {
                    let n = n as u32;
                    let max_bits = log - highbit(n - 1);
                    let t = SymTT {
                        delta_bits: (max_bits << 16) - (n << max_bits),
                        delta_state: total - n as i32,
                    };
                    total += n as i32;
                    t
                }
            };
        }
    }

    /// A table for a block that holds one symbol only.
    pub fn build_rle(&mut self, sym: u8) {
        self.log = 0;
        self.nsym = sym as usize + 1;
        self.states[0] = 0;
        self.states[1] = 0;
        self.tt[sym as usize] = SymTT { delta_bits: 0, delta_state: 0 };
    }

    /// The state that encodes `sym` as the last symbol of a stream.
    #[inline(always)]
    pub fn init(&self, sym: u8) -> u32 {
        let t = self.tt[sym as usize];
        let nb = (t.delta_bits + (1 << 15)) >> 16;
        let v = (nb << 16).wrapping_sub(t.delta_bits);
        self.states[((v >> nb) as i32 + t.delta_state) as usize & (MAX_SIZE - 1)] as u32
    }

    /// Bits needed to code a histogram with this table, or `None` if the
    /// table cannot code one of its symbols.
    pub fn cost(&self, counts: &[u32], max: usize) -> Option<u64> {
        if max >= self.nsym {
            return None;
        }
        let mut bits = 0u64;
        for s in 0..=max {
            if counts[s] == 0 {
                continue;
            }
            let t = self.tt[s];
            let min_bits = t.delta_bits >> 16;
            let threshold = (min_bits + 1) << 16;
            let size = 1u32 << self.log;
            if t.delta_bits == ((self.log + 1) << 16) - size {
                return None;
            }
            let delta = threshold.wrapping_sub(t.delta_bits.wrapping_add(size));
            let norm = (delta << 8) >> self.log;
            let cost = ((min_bits + 1) << 8) - norm;
            bits += cost as u64 * counts[s] as u64;
        }
        Some(bits >> 8)
    }
}

/// The table log zstd would pick for `n` symbols drawn from `max + 1` values.
pub(crate) fn optimal_log(max_log: u32, n: usize, max: usize) -> u32 {
    let n = n.max(2) as u32;
    let max_bits_src = highbit(n - 1).saturating_sub(2);
    let min_bits = (highbit(n) + 1).min(highbit(max.max(1) as u32) + 2);
    max_log.min(max_bits_src).max(min_bits).clamp(5, 12).min(max_log.max(5))
}

/// Scales a histogram to sum to `1 << log`. `counts` holds one entry per
/// symbol. A count of -1 means "less than one".
pub(crate) fn normalize(norm: &mut [i16], log: u32, counts: &[u32], total: u64, low_prob: bool) {
    const RTB: [u64; 8] = [0, 473195, 504333, 520860, 550000, 700000, 750000, 830000];
    let low: i16 = if low_prob { -1 } else { 1 };
    let scale = 62 - log;
    let step = (1u64 << 62) / total;
    let vstep = 1u64 << (scale - 20);
    let mut still = 1i32 << log;
    let (mut largest, mut largest_p) = (0usize, 0i16);
    let low_threshold = (total >> log) as u32;
    for (s, &c) in counts.iter().enumerate() {
        if c == 0 {
            norm[s] = 0;
        } else if c <= low_threshold {
            norm[s] = low;
            still -= 1;
        } else {
            let mut p = ((c as u64 * step) >> scale) as i16;
            if p < 8 {
                let beat = vstep * RTB[p as usize];
                if c as u64 * step - ((p as u64) << scale) > beat {
                    p += 1;
                }
            }
            if p > largest_p {
                largest_p = p;
                largest = s;
            }
            norm[s] = p;
            still -= p as i32;
        }
    }
    if -still >= (norm[largest] >> 1) as i32 {
        normalize_m2(norm, log, counts, total, low);
    } else {
        norm[largest] += still as i16;
    }
}

fn normalize_m2(norm: &mut [i16], log: u32, counts: &[u32], mut total: u64, low: i16) {
    const UNSET: i16 = -2;
    let mut distributed = 0u32;
    let low_threshold = (total >> log) as u32;
    let mut low_one = ((total * 3) >> (log + 1)) as u32;
    for (s, &c) in counts.iter().enumerate() {
        if c == 0 {
            norm[s] = 0;
        } else if c <= low_threshold {
            norm[s] = low;
            distributed += 1;
            total -= c as u64;
        } else if c <= low_one {
            norm[s] = 1;
            distributed += 1;
            total -= c as u64;
        } else {
            norm[s] = UNSET;
        }
    }
    let mut to_dist = (1u32 << log) - distributed;
    if to_dist == 0 {
        return;
    }
    if total / to_dist as u64 > low_one as u64 {
        low_one = ((total * 3) / (to_dist as u64 * 2)) as u32;
        for (s, &c) in counts.iter().enumerate() {
            if norm[s] == UNSET && c <= low_one {
                norm[s] = 1;
                distributed += 1;
                total -= c as u64;
            }
        }
        to_dist = (1u32 << log) - distributed;
    }
    if distributed as usize == counts.len() {
        let mut best = 0;
        for (s, &c) in counts.iter().enumerate() {
            if c > counts[best] {
                best = s;
            }
        }
        norm[best] += to_dist as i16;
        return;
    }
    if total == 0 {
        let mut s = 0;
        while to_dist > 0 {
            if norm[s] > 0 {
                to_dist -= 1;
                norm[s] += 1;
            }
            s = (s + 1) % counts.len();
        }
        return;
    }
    let vlog = 62 - log;
    let mid = (1u64 << (vlog - 1)) - 1;
    let rstep = (((1u64 << vlog) * to_dist as u64) + mid) / total;
    let mut tmp = mid;
    for (s, &c) in counts.iter().enumerate() {
        if norm[s] == UNSET {
            let end = tmp + c as u64 * rstep;
            norm[s] = ((end >> vlog) - (tmp >> vlog)).max(1) as i16;
            tmp = end;
        }
    }
}

/// Appends the description of a normalized table.
pub(crate) fn write_ncount(out: &mut Vec<u8>, norm: &[i16], log: u32) {
    let size = 1i32 << log;
    let mut remaining = size + 1;
    let mut threshold = size;
    let mut nbits = log + 1;
    let mut acc: u64 = (log - 5) as u64;
    let mut have: u32 = 4;
    let mut prev0 = false;
    let mut sym = 0usize;
    let n = norm.len();
    macro_rules! drain {
        () => {
            while have >= 16 {
                out.extend_from_slice(&(acc as u16).to_le_bytes());
                acc >>= 16;
                have -= 16;
            }
        };
    }
    while sym < n && remaining > 1 {
        if prev0 {
            let mut start = sym;
            while sym < n && norm[sym] == 0 {
                sym += 1;
            }
            if sym == n {
                break;
            }
            while sym >= start + 24 {
                start += 24;
                acc |= 0xFFFF << have;
                have += 16;
                drain!();
            }
            while sym >= start + 3 {
                start += 3;
                acc |= 3 << have;
                have += 2;
            }
            acc |= ((sym - start) as u64) << have;
            have += 2;
            drain!();
        }
        let mut count = norm[sym] as i32;
        sym += 1;
        let max = (2 * threshold - 1) - remaining;
        remaining -= count.abs();
        count += 1;
        if count >= threshold {
            count += max;
        }
        acc |= (count as u64) << have;
        have += nbits;
        if count < max {
            have -= 1;
            acc &= (1u64 << have) - 1;
        }
        prev0 = count == 1;
        while remaining < threshold {
            nbits -= 1;
            threshold >>= 1;
        }
        drain!();
    }
    let bytes = (have + 7) / 8;
    out.extend_from_slice(&acc.to_le_bytes()[..bytes as usize]);
}

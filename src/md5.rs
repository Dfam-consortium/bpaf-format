//! MD5, used only to identify sequences (the `M5` convention of SAM and CRAM).
//! It is not used for anything that needs a secure hash.

pub(crate) struct Md5 {
    state: [u32; 4],
    buf: [u8; 64],
    buf_len: usize,
    total: u64,
}

const SHIFTS: [u32; 16] = [7, 12, 17, 22, 5, 9, 14, 20, 4, 11, 16, 23, 6, 10, 15, 21];

impl Md5 {
    pub(crate) fn new() -> Md5 {
        Md5 {
            state: [0x6745_2301, 0xefcd_ab89, 0x98ba_dcfe, 0x1032_5476],
            buf: [0; 64],
            buf_len: 0,
            total: 0,
        }
    }

    fn block(state: &mut [u32; 4], chunk: &[u8]) {
        let mut m = [0u32; 16];
        for (i, w) in chunk.chunks_exact(4).enumerate() {
            m[i] = u32::from_le_bytes([w[0], w[1], w[2], w[3]]);
        }
        let [mut a, mut b, mut c, mut d] = *state;
        for i in 0..64 {
            let (f, g) = match i / 16 {
                0 => ((b & c) | (!b & d), i),
                1 => ((d & b) | (!d & c), (5 * i + 1) % 16),
                2 => (b ^ c ^ d, (3 * i + 5) % 16),
                _ => (c ^ (b | !d), (7 * i) % 16),
            };
            // The round constants are floor(2^32 * |sin(i + 1)|).
            let k = (((i + 1) as f64).sin().abs() * 4_294_967_296.0) as u32;
            let x = a.wrapping_add(f).wrapping_add(k).wrapping_add(m[g]);
            a = d;
            d = c;
            c = b;
            b = b.wrapping_add(x.rotate_left(SHIFTS[(i / 16) * 4 + i % 4]));
        }
        state[0] = state[0].wrapping_add(a);
        state[1] = state[1].wrapping_add(b);
        state[2] = state[2].wrapping_add(c);
        state[3] = state[3].wrapping_add(d);
    }

    pub(crate) fn update(&mut self, mut data: &[u8]) {
        self.total += data.len() as u64;
        if self.buf_len > 0 {
            let n = (64 - self.buf_len).min(data.len());
            self.buf[self.buf_len..self.buf_len + n].copy_from_slice(&data[..n]);
            self.buf_len += n;
            data = &data[n..];
            if self.buf_len < 64 {
                return;
            }
            let buf = self.buf;
            Md5::block(&mut self.state, &buf);
            self.buf_len = 0;
        }
        let mut chunks = data.chunks_exact(64);
        for c in &mut chunks {
            Md5::block(&mut self.state, c);
        }
        let rest = chunks.remainder();
        self.buf[..rest.len()].copy_from_slice(rest);
        self.buf_len = rest.len();
    }

    pub(crate) fn finish(mut self) -> [u8; 16] {
        let bits = self.total.wrapping_mul(8);
        self.update(&[0x80]);
        while self.buf_len != 56 {
            self.update(&[0]);
        }
        self.update(&bits.to_le_bytes());
        let mut out = [0u8; 16];
        for (i, w) in self.state.iter().enumerate() {
            out[4 * i..4 * i + 4].copy_from_slice(&w.to_le_bytes());
        }
        out
    }
}

/// MD5 of a sequence's letters in upper case, as SAM's `M5` tag defines it.
pub fn sequence_md5(letters: &[u8]) -> [u8; 16] {
    let mut h = SequenceMd5::new();
    h.update(letters);
    h.finish()
}

/// MD5 of a sequence's letters fed in pieces: the same result as
/// [`sequence_md5`] over the pieces end to end.
pub struct SequenceMd5 {
    md5: Md5,
    length: u64,
}

impl SequenceMd5 {
    pub fn new() -> Self {
        SequenceMd5 { md5: Md5::new(), length: 0 }
    }

    pub fn update(&mut self, letters: &[u8]) {
        let mut upper = [0u8; 4096];
        for chunk in letters.chunks(4096) {
            let u = &mut upper[..chunk.len()];
            u.copy_from_slice(chunk);
            u.make_ascii_uppercase();
            self.md5.update(u);
        }
        self.length += letters.len() as u64;
    }

    /// The number of letters fed so far.
    pub fn length(&self) -> u64 {
        self.length
    }

    pub fn finish(self) -> [u8; 16] {
        self.md5.finish()
    }
}

impl Default for SequenceMd5 {
    fn default() -> Self {
        Self::new()
    }
}

/// Lower-case hexadecimal form of a digest.
pub fn hex(digest: &[u8]) -> String {
    digest.iter().map(|b| format!("{b:02x}")).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rfc_1321_vectors() {
        let md5 = |s: &[u8]| {
            let mut h = Md5::new();
            h.update(s);
            hex(&h.finish())
        };
        assert_eq!(md5(b""), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(md5(b"abc"), "900150983cd24fb0d6963f7d28e17f72");
        assert_eq!(
            md5(b"12345678901234567890123456789012345678901234567890123456789012345678901234567890"),
            "57edf4a22be3c955ac49da2e2107b67a"
        );
    }

    #[test]
    fn sequence_digest_ignores_case_and_chunking() {
        let seq: Vec<u8> = b"acgtNNRY".iter().cycle().take(10_000).copied().collect();
        let upper = seq.to_ascii_uppercase();
        let mut h = Md5::new();
        h.update(&upper);
        assert_eq!(sequence_md5(&seq), h.finish());
    }
}

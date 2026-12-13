//! Test data shared by the integration tests.
#![allow(dead_code)]

pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
}

/// Data of a given kind: 0 random bytes, 1 skewed bytes, 2 words, 3 text with
/// long repeats, 4 runs, 5 small integers as varints, 6 a mix of all.
pub fn sample(kind: usize, len: usize, rng: &mut Rng) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 64);
    const WORDS: [&str; 16] = [
        "alignment", "sequence", "the", "of", "genome", "repeat", "family", "block", "and", "a",
        "target", "query", "score", "divergence", "ACGTACGT", "chr1",
    ];
    while v.len() < len {
        match if kind == 6 { rng.below(6) } else { kind } {
            0 => {
                for _ in 0..rng.below(300) + 1 {
                    v.push(rng.next() as u8);
                }
            }
            1 => {
                for _ in 0..rng.below(300) + 1 {
                    let r = rng.next();
                    v.push(((r & 0xff) * ((r >> 8) & 0xff) >> 10) as u8);
                }
            }
            2 => {
                for _ in 0..rng.below(40) + 1 {
                    v.extend_from_slice(WORDS[rng.below(16)].as_bytes());
                    v.push(b' ');
                }
            }
            3 => {
                if v.len() > 100 && rng.below(3) > 0 {
                    let n = rng.below(400) + 3;
                    let off = rng.below(v.len().min(200_000)) + 1;
                    for _ in 0..n {
                        v.push(v[v.len() - off]);
                    }
                } else {
                    for _ in 0..rng.below(30) + 1 {
                        v.push(b'a' + rng.below(26) as u8);
                    }
                }
            }
            4 => {
                let b = rng.next() as u8;
                for _ in 0..rng.below(1000) + 1 {
                    v.push(b);
                }
            }
            _ => {
                let mut x = rng.below(1 << 20) as u64;
                for _ in 0..rng.below(200) + 1 {
                    x += rng.below(300) as u64;
                    let mut y = x;
                    while y >= 0x80 {
                        v.push(y as u8 | 0x80);
                        y >>= 7;
                    }
                    v.push(y as u8);
                }
            }
        }
    }
    v.truncate(len);
    v
}

/// A spread of inputs, small and large.
pub fn corpus() -> Vec<Vec<u8>> {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut out = vec![vec![], vec![7], vec![0; 5], b"abcabcabcabc".to_vec()];
    for kind in 0..7 {
        for &len in &[1usize, 10, 100, 1000, 5000, 70_000, 140_000, 600_000] {
            out.push(sample(kind, len, &mut rng));
        }
    }
    out.push(sample(6, 3_000_000, &mut rng));
    out.push(vec![b'x'; 1_000_000]);
    for path in ["/usr/share/dict/words", "/usr/bin/bash", "/etc/services"] {
        if let Ok(mut d) = std::fs::read(path) {
            d.truncate(2_000_000);
            out.push(d);
        }
    }
    out
}

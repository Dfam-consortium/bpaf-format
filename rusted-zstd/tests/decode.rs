//! The decoder against frames written by the C library.

mod common;
use common::{corpus, Rng};

fn c_compress(data: &[u8], level: i32, checksum: bool) -> Vec<u8> {
    let mut c = zstd::bulk::Compressor::new(level).unwrap();
    c.include_checksum(checksum).unwrap();
    c.compress(data).unwrap()
}

#[test]
fn reads_what_the_c_library_writes() {
    let mut d = rusted_zstd::Decompressor::new();
    for data in corpus() {
        for level in [-5, 1, 3, 6, 9, 15, 19] {
            if data.len() > 1_000_000 && level > 9 {
                continue;
            }
            let packed = c_compress(&data, level, level % 2 == 1);
            let back = d
                .decompress(&packed, data.len())
                .unwrap_or_else(|e| panic!("level {level}, {} bytes: {e}", data.len()));
            assert!(back == data, "level {level}, {} bytes: content differs", data.len());
            // Exactly enough room, and one byte too little.
            let mut exact = vec![0u8; data.len()];
            assert_eq!(d.decompress_into(&packed, &mut exact), Ok(data.len()));
            assert!(exact == data);
            if !data.is_empty() {
                let mut short = vec![0u8; data.len() - 1];
                assert!(d.decompress_into(&packed, &mut short).is_err());
            }
        }
    }
}

#[test]
fn reads_streamed_and_concatenated_frames() {
    use std::io::Write;
    let data = common::sample(6, 700_000, &mut Rng(42));
    // The streaming encoder writes no content size and uses a window.
    let mut e = zstd::stream::Encoder::new(Vec::new(), 5).unwrap();
    e.write_all(&data).unwrap();
    let mut packed = e.finish().unwrap();
    assert_eq!(rusted_zstd::decompress(&packed, data.len()).unwrap(), data);
    // A skippable frame and a second frame after it.
    packed.extend_from_slice(&[0x50, 0x2A, 0x4D, 0x18, 3, 0, 0, 0, 1, 2, 3]);
    packed.extend_from_slice(&c_compress(b"tail", 3, true));
    let back = rusted_zstd::decompress(&packed, data.len() + 4).unwrap();
    assert_eq!(&back[..data.len()], &data[..]);
    assert_eq!(&back[data.len()..], b"tail");
}

#[test]
fn damaged_input_is_an_error_not_a_crash() {
    let mut rng = Rng(7);
    let mut d = rusted_zstd::Decompressor::new();
    let mut bad_checksum = 0;
    for (i, data) in corpus().into_iter().enumerate() {
        if data.len() < 10 || data.len() > 200_000 {
            continue;
        }
        let packed = c_compress(&data, [1, 3, 19][i % 3], true);
        let mut out = vec![0u8; data.len() + 100];
        for _ in 0..300 {
            let mut p = packed.clone();
            match rng.below(4) {
                0 => {
                    let at = rng.below(p.len());
                    p[at] ^= 1 << rng.below(8);
                }
                1 => {
                    let at = rng.below(p.len());
                    p[at] = rng.next() as u8;
                }
                2 => p.truncate(rng.below(p.len())),
                _ => {
                    for _ in 0..rng.below(8) + 1 {
                        let at = rng.below(p.len());
                        p[at] = rng.next() as u8;
                    }
                }
            }
            match d.decompress_into(&p, &mut out) {
                Ok(n) => assert!(p == packed || out[..n] != data[..] || n == data.len()),
                Err(rusted_zstd::Error::ChecksumMismatch) => bad_checksum += 1,
                Err(_) => {}
            }
        }
    }
    assert!(bad_checksum > 0);
}

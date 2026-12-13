//! The decoder on several threads against the decoder on one.

mod common;
use common::{corpus, Rng};

fn c_compress(data: &[u8], level: i32, checksum: bool) -> Vec<u8> {
    let mut c = zstd::bulk::Compressor::new(level).unwrap();
    c.include_checksum(checksum).unwrap();
    c.compress(data).unwrap()
}

#[test]
fn threads_give_the_same_content() {
    for threads in [2, 3, 8] {
        let mut d = rusted_zstd::Decompressor::new();
        d.threads(threads);
        for data in corpus() {
            if data.len() < 500_000 {
                continue;
            }
            for level in [-5, 1, 3, 6, 9, 15, 19] {
                if data.len() > 1_000_000 && level > 9 {
                    continue;
                }
                let packed = c_compress(&data, level, level % 2 == 1);
                let back = d
                    .decompress(&packed, data.len())
                    .unwrap_or_else(|e| panic!("level {level}, {} bytes: {e}", data.len()));
                assert!(back == data, "level {level}, {} bytes: content differs", data.len());
                let mut short = vec![0u8; data.len() - 1];
                assert!(d.decompress_into(&packed, &mut short).is_err());
            }
            for level in [1, 3, 5, 9] {
                let packed = rusted_zstd::compress(&data, level);
                assert!(d.decompress(&packed, data.len()).unwrap() == data, "our frame, level {level}");
            }
        }
    }
}

#[test]
fn streamed_and_concatenated_frames() {
    use std::io::Write;
    let data = common::sample(6, 2_000_000, &mut Rng(42));
    let mut e = zstd::stream::Encoder::new(Vec::new(), 5).unwrap();
    e.write_all(&data).unwrap();
    let mut packed = e.finish().unwrap();
    packed.extend_from_slice(&[0x50, 0x2A, 0x4D, 0x18, 3, 0, 0, 0, 1, 2, 3]);
    packed.extend_from_slice(&c_compress(&data, 3, true));
    packed.extend_from_slice(&c_compress(b"tail", 3, true));
    let mut d = rusted_zstd::Decompressor::new();
    d.threads(4);
    let back = d.decompress(&packed, 2 * data.len() + 4).unwrap();
    assert!(back[..data.len()] == data[..]);
    assert!(back[data.len()..2 * data.len()] == data[..]);
    assert_eq!(&back[2 * data.len()..], b"tail");
}

#[test]
fn damaged_input_fails_as_it_does_on_one_thread() {
    let mut rng = Rng(11);
    let mut one = rusted_zstd::Decompressor::new();
    let mut many = rusted_zstd::Decompressor::new();
    many.threads(4);
    let mut errors = 0;
    for (i, kind) in [6usize, 2, 5, 3].into_iter().enumerate() {
        let data = common::sample(kind, 700_000, &mut rng);
        let packed = c_compress(&data, [1, 3, 7, 19][i], true);
        let mut a = vec![0u8; data.len() + 100];
        let mut b = vec![0u8; data.len() + 100];
        for _ in 0..150 {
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
            let ra = one.decompress_into(&p, &mut a);
            let rb = many.decompress_into(&p, &mut b);
            assert_eq!(ra.is_ok(), rb.is_ok(), "{ra:?} {rb:?}");
            if let (Ok(x), Ok(y)) = (ra, rb) {
                assert_eq!(x, y);
                assert!(a[..x] == b[..y]);
            } else {
                errors += 1;
            }
        }
    }
    assert!(errors > 100);
}

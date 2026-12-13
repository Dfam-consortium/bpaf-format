//! Compares this crate with the C library on files.
//!
//!     cargo run --release --example bench -- [-l levels] [-c chunk_kb] [-m max_mb] [-r reps] files...
//!
//! Each file is cut into chunks that are compressed on their own, as a block
//! store would. Times are the best of `reps` runs, in MB/s of original data.

use std::time::Instant;

fn best<T>(reps: usize, mut f: impl FnMut() -> T) -> (f64, T) {
    let mut best = f64::MAX;
    let mut out = None;
    for _ in 0..reps {
        let t = Instant::now();
        let v = f();
        best = best.min(t.elapsed().as_secs_f64());
        out = Some(v);
    }
    (best, out.unwrap())
}

fn main() {
    let mut levels = vec![1, 3];
    let (mut chunk, mut max, mut reps) = (1024usize << 10, 64usize << 20, 7usize);
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "-l" => {
                levels = args.next().unwrap().split(',').map(|s| s.parse().unwrap()).collect()
            }
            "-c" => chunk = args.next().unwrap().parse::<usize>().unwrap() << 10,
            "-m" => max = args.next().unwrap().parse::<usize>().unwrap() << 20,
            "-r" => reps = args.next().unwrap().parse().unwrap(),
            _ => files.push(a),
        }
    }
    println!(
        "{:<22} {:>3} {:>9} {:>9} {:>7} {:>8} {:>8} {:>6} {:>8} {:>8} {:>6}",
        "file", "lvl", "C size", "our size", "ratio", "C comp", "our comp", "x", "C dec", "our dec", "x"
    );
    for f in &files {
        let mut data = std::fs::read(f).unwrap();
        data.truncate(max);
        let mb = data.len() as f64 / 1e6;
        let name = std::path::Path::new(f).file_name().unwrap().to_string_lossy().into_owned();
        for &level in &levels {
            let mut cc = zstd::bulk::Compressor::new(level).unwrap();
            let (tc, c_packed) = best(reps, || {
                data.chunks(chunk).map(|c| cc.compress(c).unwrap()).collect::<Vec<_>>()
            });
            #[cfg(feature = "compress")]
            let (to, o_packed) = {
                let mut oc = rusted_zstd::Compressor::new(level);
                best(reps, || data.chunks(chunk).map(|c| oc.compress(c)).collect::<Vec<_>>())
            };
            #[cfg(not(feature = "compress"))]
            let (to, o_packed) = (f64::NAN, c_packed.clone());
            let csize: usize = c_packed.iter().map(|v| v.len()).sum();
            let osize: usize = o_packed.iter().map(|v| v.len()).sum();

            let mut out = vec![0u8; chunk];
            let mut cd = zstd::bulk::Decompressor::new().unwrap();
            let mut od = rusted_zstd::Decompressor::new();
            // Both decoders read the C library's frames.
            // Alternate the two so that a busy machine slows both alike.
            let (mut tdc, mut tdo, mut n) = (f64::MAX, f64::MAX, 0);
            for _ in 0..reps * 2 {
                let (t, _) = best(1, || {
                    c_packed.iter().map(|p| cd.decompress_to_buffer(p, &mut out[..]).unwrap()).sum::<usize>()
                });
                tdc = tdc.min(t);
                let (t, m) = best(1, || {
                    c_packed.iter().map(|p| od.decompress_into(p, &mut out).unwrap()).sum::<usize>()
                });
                tdo = tdo.min(t);
                n = m;
            }
            assert_eq!(n, data.len());
            // Our frames must read back, with both decoders.
            for (p, c) in o_packed.iter().zip(data.chunks(chunk)) {
                let n = od.decompress_into(p, &mut out).unwrap();
                assert!(&out[..n] == c, "our decoder: round trip differs");
                let n = cd.decompress_to_buffer(p, &mut out[..]).unwrap();
                assert!(&out[..n] == c, "C decoder: round trip differs");
            }
            println!(
                "{:<22} {:>3} {:>9} {:>9} {:>7.4} {:>8.0} {:>8.0} {:>6.2} {:>8.0} {:>8.0} {:>6.2}",
                &name[..name.len().min(22)],
                level,
                csize,
                osize,
                osize as f64 / csize as f64,
                mb / tc,
                mb / to,
                tc / to,
                mb / tdc,
                mb / tdo,
                tdc / tdo
            );
        }
    }
}

//! Times decoding of whole files, each one frame, on several thread counts.
//!
//!     cargo run --release --example pardec -- [-l levels] [-t threads] [-m max_mb] [-r reps] files...

use std::time::Instant;

fn main() {
    let mut levels = vec![1, 3];
    let mut threads = vec![2, 4, 8];
    let (mut max, mut reps) = (64usize << 20, 9usize);
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1);
    let list = |s: String| s.split(',').map(|s| s.parse().unwrap()).collect::<Vec<_>>();
    while let Some(a) = args.next() {
        match a.as_str() {
            "-l" => levels = list(args.next().unwrap()),
            "-t" => threads = list(args.next().unwrap()).into_iter().map(|v| v as usize).collect(),
            "-m" => max = args.next().unwrap().parse::<usize>().unwrap() << 20,
            "-r" => reps = args.next().unwrap().parse().unwrap(),
            _ => files.push(a),
        }
    }
    print!("{:<12} {:>3} {:>7} {:>7}", "file", "lvl", "C", "1");
    for t in &threads {
        print!(" {:>7}", t);
    }
    println!("   (MB/s; then x C)");
    for f in &files {
        let mut data = std::fs::read(f).unwrap();
        data.truncate(max);
        let mb = data.len() as f64 / 1e6;
        let name = std::path::Path::new(f).file_name().unwrap().to_string_lossy().into_owned();
        for &level in &levels {
            let packed = zstd::bulk::compress(&data, level).unwrap();
            let mut out = vec![0u8; data.len()];
            let mut cd = zstd::bulk::Decompressor::new().unwrap();
            let mut best = vec![f64::MAX; threads.len() + 2];
            for _ in 0..reps {
                let t = Instant::now();
                cd.decompress_to_buffer(&packed, &mut out[..]).unwrap();
                best[0] = best[0].min(t.elapsed().as_secs_f64());
                for (k, &n) in [1].iter().chain(&threads).enumerate() {
                    let mut od = rusted_zstd::Decompressor::new();
                    od.threads(n);
                    let t = Instant::now();
                    let got = od.decompress_into(&packed, &mut out).unwrap();
                    best[k + 1] = best[k + 1].min(t.elapsed().as_secs_f64());
                    assert_eq!(got, data.len());
                }
            }
            assert!(out == data);
            print!("{:<12} {:>3}", &name[..name.len().min(12)], level);
            for b in &best {
                print!(" {:>7.0}", mb / b);
            }
            print!("  ");
            for b in &best[1..] {
                print!(" {:>5.2}", best[0] / b);
            }
            println!();
        }
    }
}

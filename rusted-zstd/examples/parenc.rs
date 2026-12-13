//! Times compression on several threads.
//!
//!     cargo run --release --example parenc -- [-l levels] [-t threads] [-c chunk_kb] [-m max_mb] [-r reps] files...
//!
//! For each thread count: the C library with that many workers, and this
//! crate with that many threads. MB/s of original data, best of `reps`;
//! then output size against the C library on one thread.

use std::time::Instant;

fn main() {
    let mut levels = vec![1, 3, 5];
    let mut threads = vec![2usize, 4];
    let (mut chunk, mut max, mut reps) = (usize::MAX, 64usize << 20, 5usize);
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "-l" => levels = args.next().unwrap().split(',').map(|s| s.parse().unwrap()).collect(),
            "-t" => threads = args.next().unwrap().split(',').map(|s| s.parse().unwrap()).collect(),
            "-c" => chunk = args.next().unwrap().parse::<usize>().unwrap() << 10,
            "-m" => max = args.next().unwrap().parse::<usize>().unwrap() << 20,
            "-r" => reps = args.next().unwrap().parse().unwrap(),
            _ => files.push(a),
        }
    }
    print!("{:<9} {:>3} {:>6} {:>6} {:>6}", "file", "lvl", "C", "ours", "pipe2");
    for t in &threads {
        print!(" {:>6} {:>6}", format!("C x{t}"), format!("us x{t}"));
    }
    print!("  | size/C: ours");
    for t in &threads {
        print!(" {:>6} {:>6}", format!("C x{t}"), format!("us x{t}"));
    }
    println!();
    for f in &files {
        let mut data = std::fs::read(f).unwrap();
        data.truncate(max);
        let mb = data.len() as f64 / 1e6;
        let name = std::path::Path::new(f).file_name().unwrap().to_string_lossy().into_owned();
        for &level in &levels {
            // Each entry: a name and a compressor.
            let mut runs: Vec<Box<dyn FnMut(&[u8]) -> Vec<u8>>> = Vec::new();
            let mut cc = zstd::bulk::Compressor::new(level).unwrap();
            runs.push(Box::new(move |c| cc.compress(c).unwrap()));
            let mut o = rusted_zstd::Compressor::new(level);
            runs.push(Box::new(move |c| o.compress(c)));
            let mut o = rusted_zstd::Compressor::new(level);
            o.threads(2).pipeline(true);
            runs.push(Box::new(move |c| o.compress(c)));
            for &t in &threads {
                let mut cm = zstd::bulk::Compressor::new(level).unwrap();
                cm.multithread(t as u32).unwrap();
                runs.push(Box::new(move |c| cm.compress(c).unwrap()));
                let mut o = rusted_zstd::Compressor::new(level);
                o.threads(t);
                runs.push(Box::new(move |c| o.compress(c)));
            }
            let mut best = vec![f64::MAX; runs.len()];
            let mut size = vec![0usize; runs.len()];
            for _ in 0..reps {
                for (k, f) in runs.iter_mut().enumerate() {
                    let t = Instant::now();
                    let n: usize = data.chunks(chunk).map(|c| f(c).len()).sum();
                    best[k] = best[k].min(t.elapsed().as_secs_f64());
                    size[k] = n;
                }
            }
            // What the last one writes must read back.
            let first = &data[..data.len().min(chunk)];
            let packed = runs.last_mut().unwrap()(first);
            assert!(zstd::bulk::decompress(&packed, first.len()).unwrap() == first);
            print!("{:<9} {:>3}", &name[..name.len().min(9)], level);
            for b in &best {
                print!(" {:>6.0}", mb / b);
            }
            print!("  |         {:>6.3}", size[1] as f64 / size[0] as f64);
            for s in &size[3..] {
                print!(" {:>6.3}", *s as f64 / size[0] as f64);
            }
            println!();
        }
    }
}

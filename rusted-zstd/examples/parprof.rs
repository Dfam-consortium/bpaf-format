//! Where the copying thread's time goes. Build with `--features prof`.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (file, level, threads): (&str, i32, usize) = (&a[1], a[2].parse().unwrap(), a[3].parse().unwrap());
    let mut data = std::fs::read(file).unwrap();
    data.truncate(32 << 20);
    let packed = zstd::bulk::compress(&data, level).unwrap();
    let mut out = vec![0u8; data.len()];
    let mut d = rusted_zstd::Decompressor::new();
    d.threads(threads);
    let reps = 20;
    let t = std::time::Instant::now();
    for _ in 0..reps {
        d.decompress_into(&packed, &mut out).unwrap();
    }
    #[allow(unused)]
    let dt = t.elapsed().as_secs_f64() / reps as f64;
    #[cfg(feature = "prof")]
    {
        use std::sync::atomic::Ordering::Relaxed;
        let n = data.len() as f64 * reps as f64;
        let v: Vec<f64> = rusted_zstd::PAR_PROF.iter().map(|a| a.load(Relaxed) as f64).collect();
        let s: Vec<f64> = rusted_zstd::PROF.iter().map(|a| a.load(Relaxed) as f64).collect();
        println!(
            "{} L{} t{}: {:.0} MB/s  total {:.2} ticks/byte | wait {:.2} ahead {:.2} copy {:.2} | {:.1} bytes/seq, ahead {:.1} copy {:.1} ticks/seq",
            file.rsplit('/').next().unwrap(), level, threads, data.len() as f64 / 1e6 / dt,
            dt * 2.4e9 / data.len() as f64, v[0] / n, v[1] / n, v[2] / n, n / v[3], v[1] / v[3], v[2] / v[3]
        );
        let _ = s;
    }
}

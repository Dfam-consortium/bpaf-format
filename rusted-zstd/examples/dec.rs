//! Decompresses a file's chunks repeatedly, for profiling.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut data = std::fs::read(&a[1]).unwrap();
    data.truncate(a[3].parse::<usize>().unwrap() << 20);
    let level: i32 = a[2].parse().unwrap();
    let reps: usize = a[4].parse().unwrap();
    let chunk = 1 << 20;
    let packed: Vec<Vec<u8>> = data.chunks(chunk).map(|c| zstd::bulk::compress(c, level).unwrap()).collect();
    let mut out = vec![0u8; chunk];
    let mut d = rusted_zstd::Decompressor::new();
    let mut best = f64::MAX;
    let mut n = 0;
    let t = std::time::Instant::now();
    for _ in 0..reps {
        let t = std::time::Instant::now();
        n = 0;
        for p in &packed {
            n += d.decompress_into(p, &mut out).unwrap();
        }
        best = best.min(t.elapsed().as_secs_f64());
    }
    eprintln!("best {:.1} ms, {:.0} MB/s", best * 1e3, n as f64 / 1e6 / best);
    #[cfg(feature = "prof")]
    {
        let v: Vec<u64> = rusted_zstd::PROF.iter().map(|a| a.load(std::sync::atomic::Ordering::Relaxed)).collect();
        let h: Vec<u64> = rusted_zstd::HPROF.iter().map(|a| a.load(std::sync::atomic::Ordering::Relaxed)).collect();
        eprintln!("huffman: {} bytes, {} in the 4-stream loop at {:.2} ticks/byte; {:.1} bytes and {:.1} ticks per pass", h[2], h[1], h[0] as f64 / h[1] as f64, h[1] as f64 / h[3] as f64, h[0] as f64 / h[3] as f64);
        eprintln!("Mticks: blocks {:.1}, huf table {:.1}, seq tables {:.1}, seq decode {:.1}, copy {:.1}, huf loop {:.1}, build2 {:.1}, huf tails {:.1}", v[1] as f64/1e6, v[4] as f64/1e6, v[5] as f64/1e6, v[2] as f64/1e6, v[0] as f64/1e6, h[0] as f64/1e6, v[6] as f64/1e6, v[7] as f64/1e6);
        eprintln!("per sequence, in TSC ticks: decode {:.1}, copy {:.1}  ({} seqs)", v[2] as f64 / v[3] as f64, v[0] as f64 / v[3] as f64, v[3]);
    }
    eprintln!("{} bytes, {:.0} MB/s", n, n as f64 / 1e6 / t.elapsed().as_secs_f64());
}

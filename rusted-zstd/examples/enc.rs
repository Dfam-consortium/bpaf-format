//! Compresses a file's chunks repeatedly, for profiling.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut data = std::fs::read(&a[1]).unwrap();
    data.truncate(a[3].parse::<usize>().unwrap() << 20);
    let level: i32 = a[2].parse().unwrap();
    let reps: usize = a[4].parse().unwrap();
    let mut c = rusted_zstd::Compressor::new(level);
    let mut cc = zstd::bulk::Compressor::new(level).unwrap();
    let (mut best, mut cbest) = (f64::MAX, f64::MAX);
    let (mut n, mut cn) = (0, 0);
    for _ in 0..reps {
        let t = std::time::Instant::now();
        n = data.chunks(1 << 20).map(|p| c.compress(p).len()).sum::<usize>();
        best = best.min(t.elapsed().as_secs_f64());
        let t = std::time::Instant::now();
        cn = data.chunks(1 << 20).map(|p| cc.compress(p).unwrap().len()).sum::<usize>();
        cbest = cbest.min(t.elapsed().as_secs_f64());
    }
    let mb = data.len() as f64 / 1e6;
    eprintln!("ours {:.1} ms {:.0} MB/s {} bytes; C {:.1} ms {:.0} MB/s {} bytes; x{:.2}", best * 1e3, mb / best, n, cbest * 1e3, mb / cbest, cn, cbest / best);
    #[cfg(feature = "prof")]
    {
        let v: Vec<f64> = rusted_zstd::PROF.iter().map(|a| a.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e6 / reps as f64).collect();
        eprintln!("Mticks per rep: ours {:.0} = find {:.0}, literals {:.0}, sequences {:.0}; C {:.0}; literals = count {:.0}, table {:.0}, encode {:.0}", best * 2.4e3, v[0], v[1], v[2], cbest * 2.4e3, v[3], v[4], v[5]);
    }
}

mod common;

/// What is written here is read back, by this crate and by the C library.
#[test]
fn round_trips_through_both_decoders() {
    for (name, data) in common::corpus().into_iter().enumerate() {
        for level in [1, 2, 3, 4, 5, 6, 7, 9, 12] {
            let packed = rusted_zstd::compress(&data, level);
            let ours = rusted_zstd::decompress(&packed, data.len())
                .unwrap_or_else(|e| panic!("{name} level {level}: ours: {e}"));
            assert!(ours == data, "{name} level {level}: ours differs");
            let theirs = zstd::bulk::decompress(&packed, data.len().max(1))
                .unwrap_or_else(|e| panic!("{name} level {level}: C: {e}"));
            assert!(theirs == data, "{name} level {level}: C differs");
        }
    }
}

/// One compressor used for many inputs gives what a new one would.
#[test]
fn a_reused_compressor_is_the_same() {
    let mut c = rusted_zstd::Compressor::new(3);
    for (name, data) in common::corpus().into_iter().enumerate() {
        assert!(c.compress(&data) == rusted_zstd::compress(&data, 3), "{name}");
    }
}

/// Blocks that do not compress, between ones that do: the offsets of the
/// block after a stored one are written for a decoder that skipped it.
fn with_stored_blocks() -> Vec<u8> {
    let mut rng = common::Rng(99);
    let mut data = Vec::new();
    for round in 0..4 {
        data.extend(common::sample(if round % 2 == 0 { 5 } else { 3 }, 300_000 + round * 7_777, &mut rng));
        data.extend(common::sample(0, 200_000 + round * 50_000, &mut rng));
        // Records at a fixed distance, so that the last offset is in use
        // across the boundaries.
        for i in 0..40_000u32 {
            data.extend_from_slice(&[b'r', (i >> 8) as u8, 0, 0, i as u8 & 3, 7, 7, 7]);
        }
    }
    data
}

#[test]
fn a_pipeline_writes_the_same_frame() {
    let mut all = common::corpus();
    all.push(with_stored_blocks());
    for data in all {
        for level in [1, 3, 5, 7, 9] {
            let one = rusted_zstd::compress(&data, level);
            let mut c = rusted_zstd::Compressor::new(level);
            c.threads(2).pipeline(true);
            for _ in 0..2 {
                assert!(c.compress(&data) == one, "level {level}, {} bytes", data.len());
            }
        }
    }
}

#[test]
fn stored_blocks_in_the_middle_round_trip() {
    let data = with_stored_blocks();
    for level in [1, 2, 3, 4, 5, 6, 9, 12] {
        let packed = rusted_zstd::compress(&data, level);
        assert!(packed.len() < data.len());
        assert!(rusted_zstd::decompress(&packed, data.len()).unwrap() == data, "ours, level {level}");
        assert!(zstd::bulk::decompress(&packed, data.len()).unwrap() == data, "C, level {level}");
    }
}

/// A frame compressed in parts reads back, is the same each time, and is
/// not much larger than one thread's.
#[test]
fn parts_round_trip_and_repeat() {
    let mut all = common::corpus();
    all.push(with_stored_blocks());
    for (name, data) in all.into_iter().enumerate() {
        if data.len() < 500_000 {
            continue;
        }
        for level in [1, 3, 5, 9] {
            let one = rusted_zstd::compress(&data, level).len();
            for threads in [2, 3, 8] {
                let mut c = rusted_zstd::Compressor::new(level);
                c.threads(threads);
                let packed = c.compress(&data);
                assert!(c.compress(&data) == packed, "{name} level {level} x{threads}: differs when repeated");
                let mut fresh = rusted_zstd::Compressor::new(level);
                fresh.threads(threads);
                assert!(fresh.compress(&data) == packed, "{name} level {level} x{threads}: differs when new");
                assert!(rusted_zstd::decompress(&packed, data.len()).unwrap() == data, "{name} level {level} x{threads}: ours");
                assert!(zstd::bulk::decompress(&packed, data.len()).unwrap() == data, "{name} level {level} x{threads}: C");
                assert!(packed.len() <= one + one / 20 + 1000, "{name} level {level} x{threads}: {} against {one}", packed.len());
            }
        }
    }
}

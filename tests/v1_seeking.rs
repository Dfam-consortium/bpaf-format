//! `v1::Reader::open`: a file read from disk a piece at a time must give
//! exactly what the same file gives when held in memory.

use std::path::PathBuf;

use bpaf_format::v1::{Alphabet, Compression, Options, Reader, Writer};
use bpaf_format::{Cigar, Error, Pair, Record, Result, SequenceSource, Strand};

/// A small generator, so the test data is the same on every run.
struct Rng(u64);

impl Rng {
    fn next(&mut self, below: u64) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 33) % below
    }
}

/// A sequence with everything the stored form encodes: plain bases, runs of
/// `N`, single ambiguity codes and soft-masked stretches.
fn genome(len: usize, rng: &mut Rng) -> Vec<u8> {
    let mut s = Vec::with_capacity(len);
    while s.len() < len {
        match rng.next(20) {
            0 => s.extend(std::iter::repeat_n(b'N', 1 + rng.next(400) as usize)),
            1 => s.push(b"RYKMSWBDHV"[rng.next(10) as usize]),
            2 => {
                for _ in 0..rng.next(300) {
                    s.push(b"acgt"[rng.next(4) as usize]);
                }
            }
            _ => {
                for _ in 0..rng.next(200) {
                    s.push(b"ACGT"[rng.next(4) as usize]);
                }
            }
        }
    }
    s.truncate(len);
    s
}

const GENOME_LEN: usize = 120_000;
const RECORDS: u64 = 2000;

/// Records in order on one query, each against one of seven families.
fn records() -> Vec<Record> {
    (0..RECORDS)
        .map(|i| {
            let mut r = Record::new(
                "chr1",
                format!("Fam{}", i % 7),
                1000 + 50 * i,
                1000 + 50 * i + 19,
                5,
                5 + 20,
                i % 3 == 0,
                Cigar::new(8, vec![Pair::new(2, 6), Pair::new(-1, 5)]),
            );
            r.score = Some(200.0 + i as f32);
            r.scoring_system = Some("m".into());
            r
        })
        .collect()
}

/// Write a file with a whole query, one whole target, one target stored as
/// stretches and five targets without letters. Returns its path and the
/// query's letters.
fn file(name: &str, compression: Compression) -> (PathBuf, Vec<u8>) {
    let mut rng = Rng(7);
    let chr1 = genome(GENOME_LEN, &mut rng);
    let fam0 = genome(900, &mut rng);
    let fam1 = genome(700, &mut rng);
    let options = Options {
        compression,
        block_records: 64,
        ..Options::default()
    };
    let mut w = Writer::new(Vec::new(), options).unwrap();
    w.add_query_sequence("chr1", Alphabet::Nucleotide, &chr1, true).unwrap();
    w.add_target_sequence("Fam0", Alphabet::Nucleotide, &fam0, true).unwrap();
    for start in [1usize, 40, 300, 650] {
        w.add_target_fragment("Fam1", Alphabet::Nucleotide, start as u64, &fam1[start - 1..start + 29])
            .unwrap();
    }
    w.write_records(&records()).unwrap();
    let dir = std::env::temp_dir().join(format!("bpaf-seek-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, w.finish().unwrap()).unwrap();
    (path, chr1)
}

#[test]
fn a_file_on_disk_gives_what_the_file_in_memory_gives() {
    for (name, compression) in [("plain.bpaf", Compression::None), ("packed.bpaf", Compression::Zstd(3))] {
        let (path, chr1) = file(name, compression);
        let memory = Reader::from_path(&path).unwrap();
        let disk = Reader::open(&path).unwrap();

        assert_eq!(disk.record_count(), RECORDS);
        assert_eq!(disk.sizes(), memory.sizes());
        assert_eq!(disk.blocks(), memory.blocks());
        assert_eq!(disk.sort_order(), memory.sort_order());
        for i in 0..disk.blocks().len() {
            assert_eq!(disk.block_sizes(i).unwrap(), memory.block_sizes(i).unwrap());
        }
        let all: Vec<Record> = disk.records().collect::<Result<_>>().unwrap();
        assert_eq!(all, records());
        for n in [0, 63, 64, 1000, RECORDS - 1] {
            assert_eq!(disk.record(n).unwrap(), memory.record(n).unwrap());
        }
        assert_eq!(disk.block_records(5).unwrap(), memory.block_records(5).unwrap());
        for (a, b) in [(1, 999), (1000, 1000), (1019, 1020), (50_000, 50_500), (101_000, 200_000)] {
            let want: Vec<Record> = records()
                .into_iter()
                .filter(|r| r.query_start <= b && r.query_end >= a)
                .collect();
            assert_eq!(disk.overlapping("chr1", a, b).unwrap(), want, "chr1:{a}-{b}");
        }

        // Stored letters, span by span, on both strands.
        let (dq, mq) = (disk.query_sequences().unwrap(), memory.query_sequences().unwrap());
        let (dt, mt) = (disk.target_sequences().unwrap(), memory.target_sequences().unwrap());
        assert_eq!(dq.stored(), 1);
        assert_eq!(dt.stored(), 2);
        let mut rng = Rng(11);
        for _ in 0..300 {
            let start = 1 + rng.next(GENOME_LEN as u64);
            let end = (start + rng.next(700)).min(GENOME_LEN as u64);
            let strand = if rng.next(2) == 0 { Strand::Plus } else { Strand::Minus };
            let got = dq.get("chr1", start, end, strand).unwrap();
            assert_eq!(got, mq.get("chr1", start, end, strand).unwrap(), "chr1:{start}-{end}");
            if strand == Strand::Plus {
                assert_eq!(got.as_bytes(), &chr1[start as usize - 1..end as usize]);
            }
        }
        for _ in 0..300 {
            let start = 1 + rng.next(900);
            let end = (start + rng.next(60)).min(900);
            for (id, limit) in [("Fam0", 900), ("Fam1", 700)] {
                let (start, end) = (start.min(limit), end.min(limit));
                let (got, want) = (
                    dt.get(id, start, end, Strand::Plus),
                    mt.get(id, start, end, Strand::Plus),
                );
                // A span outside Fam1's stretches is refused by both.
                assert_eq!(got.is_ok(), want.is_ok(), "{id}:{start}-{end}");
                if let (Ok(got), Ok(want)) = (got, want) {
                    assert_eq!(got, want, "{id}:{start}-{end}");
                }
            }
        }
        assert_eq!(dt.stretches("Fam1"), mt.stretches("Fam1"));
        assert_eq!(dt.stretches("Fam1").unwrap().len(), 4);
        assert_eq!(dt.stretches("Fam0"), None);
        assert_eq!(dq.sequence_len("chr1").unwrap(), Some(GENOME_LEN as u64));
        assert!(matches!(dt.get("Fam2", 1, 5, Strand::Plus), Err(Error::SequenceNotStored { .. })));
        assert!(matches!(dq.get("chr1", GENOME_LEN as u64, GENOME_LEN as u64 + 1, Strand::Plus), Err(Error::SpanMismatch(_))));

        // Rows are rebuilt from the file alone.
        let rec = disk.record(7).unwrap();
        assert_eq!(
            disk.reconstruct(&rec, &dq, &dt).unwrap(),
            memory.reconstruct(&rec, &mq, &mt).unwrap()
        );
    }
}

#[test]
fn a_small_query_reads_the_tail_and_one_block() {
    let (path, _) = file("small.bpaf", Compression::Zstd(3));
    let len = std::fs::metadata(&path).unwrap().len();
    let disk = Reader::open(&path).unwrap();
    let (_, tail, _, _) = disk.sizes();
    // Opening reads the header, the footer, the tail and the start of the
    // last block.
    let opened = disk.bytes_read();
    assert!(opened <= 7 + 13 + tail as u64 + 32, "{opened} of {len}");

    // One block holds the region; its size is the distance to the next.
    let found = disk.overlapping("chr1", 20_000, 20_100).unwrap();
    assert_eq!(found.len(), 3);
    let blocks = disk.blocks();
    let i = blocks.iter().position(|b| b.first_record + b.n_records > 380).unwrap();
    let block = blocks[i + 1].offset - blocks[i].offset;
    assert_eq!(disk.bytes_read() - opened, block + 32);

    // A span of a stored sequence costs a few array entries and its letters.
    let before = disk.bytes_read();
    let q = disk.query_sequences().unwrap();
    q.get("chr1", 60_001, 60_300, Strand::Plus).unwrap();
    let cost = disk.bytes_read() - before;
    assert!(cost < 2000, "{cost} bytes read for 300 letters");
    assert!(disk.bytes_read() < len / 4);
}

#[test]
fn damage_is_found_when_the_damaged_part_is_read() {
    let (path, _) = file("damaged.bpaf", Compression::None);
    let mut bytes = std::fs::read(&path).unwrap();
    let whole = Reader::from_vec(bytes.clone()).unwrap();
    let third = whole.blocks()[3].offset as usize;
    bytes[third + 20] ^= 0x40;
    std::fs::write(&path, &bytes).unwrap();

    let disk = Reader::open(&path).unwrap();
    assert!(disk.block_records(2).is_ok());
    assert!(matches!(disk.block_records(3), Err(Error::BadBlock(_))));
    assert!(disk.records().any(|r| r.is_err()));

    // A file cut short has no footer where one is looked for.
    std::fs::write(&path, &bytes[..bytes.len() - 5]).unwrap();
    assert!(Reader::open(&path).is_err());
    assert!(Reader::open(path.with_extension("missing")).is_err());
}

#[test]
fn damaged_letters_give_an_error_or_letters_but_never_a_panic() {
    // Stored letters have no checksum, and a file on disk is not checked
    // whole, so every value used on the way to a span is checked as it is read.
    let (path, _) = file("letters.bpaf", Compression::None);
    let bytes = std::fs::read(&path).unwrap();
    let whole = Reader::from_vec(bytes.clone()).unwrap();
    let (len, tail, _, _) = whole.sizes();
    let (from, to) = (whole.blocks().last().unwrap().offset as usize, len - 13 - tail);
    let mut rng = Rng(3);
    for _ in 0..300 {
        let mut damaged = bytes.clone();
        // Early offsets hold the run and mask arrays, where damage matters most.
        let span = if rng.next(2) == 0 { 4000 } else { (to - from) as u64 };
        let at = from + rng.next(span) as usize;
        damaged[at.min(to - 1)] ^= 1 << rng.next(8);
        std::fs::write(&path, &damaged).unwrap();
        let Ok(disk) = Reader::open(&path) else { continue };
        let (Ok(q), Ok(t)) = (disk.query_sequences(), disk.target_sequences()) else { continue };
        for _ in 0..20 {
            let start = 1 + rng.next(GENOME_LEN as u64 - 500);
            let _ = q.get("chr1", start, start + rng.next(500), Strand::Minus);
            let _ = t.get("Fam0", 1 + rng.next(800), 850, Strand::Plus);
            let _ = t.get("Fam1", 1 + rng.next(20), 25, Strand::Plus);
        }
        let _ = (q.sequence_len("chr1"), t.stretches("Fam1"));
    }
}

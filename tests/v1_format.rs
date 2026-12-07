//! The experimental version 1 layout (`bpaf_format::v1`).

use std::collections::HashMap;

use bpaf_format::translate::RowUnit;
use bpaf_format::v1::{Alphabet, Compression, Options, Reader, RowCheck, SortOrder, Writer};
use bpaf_format::{
    complement, sequence_md5, Cigar, Error, Pair, Record, Result, SequenceSource, Strand, TagValue,
};

fn options(compression: Compression, block_records: u32) -> Options {
    Options {
        compression,
        block_records,
        check_spans: true,
        delta: true,
        require_sort: None,
    }
}

/// `n` simple records on one query, in order.
fn many(n: u64) -> Vec<Record> {
    (0..n)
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
            // Whole and fractional scores take different encodings.
            r.score = Some(if i % 2 == 0 { 200.0 + i as f32 } else { 12.5 + i as f32 });
            r.scoring_system = Some(format!("m{}", i % 2));
            if i % 5 == 0 {
                r.evalue = Some(1e-30);
                r.bit_score = Some(55.25);
                r.div_pm = Some(123);
            }
            r
        })
        .collect()
}

fn write(records: &[Record], o: Options) -> Vec<u8> {
    let mut w = Writer::new(Vec::new(), o).unwrap();
    w.write_records(records).unwrap();
    w.finish().unwrap()
}

#[test]
fn records_survive_with_and_without_compression() {
    let records = many(1000);
    let raw = write(&records, options(Compression::None, 64));
    let packed = write(&records, options(Compression::Zstd(3), 64));
    assert!(packed.len() < raw.len() / 2, "{} vs {}", packed.len(), raw.len());
    for bytes in [raw, packed] {
        let r = Reader::from_vec(bytes).unwrap();
        assert_eq!(r.record_count(), 1000);
        assert_eq!(r.blocks().len(), 16); // 15 full blocks and one of 40
        let back: Vec<Record> = r.records().collect::<Result<_>>().unwrap();
        assert_eq!(back, records);
    }
}

#[test]
fn a_record_is_reached_by_number_through_the_index() {
    let records = many(500);
    let r = Reader::from_vec(write(&records, options(Compression::Zstd(1), 37))).unwrap();
    for n in [0, 1, 36, 37, 38, 250, 498, 499] {
        assert_eq!(r.record(n).unwrap(), records[n as usize], "record {n}");
    }
    assert!(r.record(500).is_err());
    let b = r.blocks()[3];
    assert_eq!((b.first_record, b.n_records), (111, 37));
    assert_eq!(b.key.unwrap().first_start, records[111].query_start);
    assert_eq!(r.block_records(3).unwrap(), records[111..148]);
}

#[test]
fn an_empty_file_is_readable() {
    let r = Reader::from_vec(write(&[], Options::default())).unwrap();
    assert_eq!(r.record_count(), 0);
    assert_eq!(r.records().count(), 0);
}

#[test]
fn metadata_and_sequence_table_are_kept() {
    let mut w = Writer::new(Vec::new(), options(Compression::None, 10)).unwrap();
    w.set_meta("program", "test");
    w.set_meta("program", "test 2");
    w.describe_query("chr1", Alphabet::Nucleotide, Some(5000)).unwrap();
    w.add_target_sequence("Fam0", Alphabet::Nucleotide, b"ACGTACGTNNacgtACGTACGTACGTAC", false)
        .unwrap();
    w.write_records(&many(3)).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert_eq!(r.meta(), [("program".to_string(), "test 2".to_string())]);
    let q = r.query_info("chr1").unwrap();
    assert_eq!((q.alphabet, q.length, q.md5), (Alphabet::Nucleotide, Some(5000), None));
    let t = r.target_info("Fam0").unwrap();
    assert_eq!(t.length, Some(28));
    assert_eq!(t.md5, Some(sequence_md5(b"ACGTACGTNNACGTACGTACGTACGTAC")));
    assert!(!t.has_letters);
    assert_eq!(r.target_info("Fam1").unwrap().length, None);
}

#[test]
fn the_writer_refuses_contradictions() {
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("chr1", Alphabet::Nucleotide, Some(10_000)).unwrap();
    assert!(matches!(
        w.describe_query("chr1", Alphabet::Nucleotide, Some(10_001)),
        Err(Error::SequenceNotAccepted(_))
    ));
    w.write_records(&many(1)).unwrap();
    // The alphabet decides how the gap list is read, so it cannot come late.
    assert!(matches!(
        w.describe_target("Fam0", Alphabet::Protein, None),
        Err(Error::SequenceNotAccepted(_))
    ));
    assert!(w.add_target_sequence("p", Alphabet::Protein, b"MK1", true).is_err());
}

struct Mem(HashMap<&'static str, &'static [u8]>);

impl SequenceSource for Mem {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let s = self.0.get(id).ok_or_else(|| Error::SequenceNotStored { id: id.into() })?;
        let sub = &s[start as usize - 1..end as usize];
        let v: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        Ok(String::from_utf8(v).unwrap())
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        Ok(self.0.get(id).map(|s| s.len() as u64))
    }
}

#[test]
fn circular_belongs_to_the_target_sequence() {
    // The tandem repeat of spec appendix A: unit ACG, query CGACGTACAC.
    let mut rec = Record::new(
        "chr1",
        "(ACG)n",
        101,
        110,
        2,
        11,
        false,
        Cigar::from_aligned("CGACGTAC-AC", "CGACG-ACGAC").unwrap(),
    );
    rec.target_circular = true;
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.add_target_sequence("(ACG)n", Alphabet::Nucleotide, b"ACG", true).unwrap();
    w.write_record(&rec).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    let t = r.target_info("(ACG)n").unwrap();
    assert!(t.circular && t.has_letters);
    assert_eq!(t.length, Some(3));
    let back = r.record(0).unwrap();
    assert!(back.target_circular);
    let mut chr1 = vec![b'N'; 100];
    chr1.extend_from_slice(b"CGACGTACAC");
    let chr1: &'static [u8] = Box::leak(chr1.into_boxed_slice());
    let genome = Mem(HashMap::from([("chr1", chr1)]));
    let (q, t, unit) = r
        .reconstruct(&back, &genome, &r.target_sequences().unwrap())
        .unwrap();
    assert_eq!((q.as_str(), t.as_str(), unit), ("CGACGTAC-AC", "CGACG-ACGAC", None));
}

#[test]
fn protein_to_protein_with_stored_letters() {
    let rec = Record::new(
        "p1",
        "p2",
        2,
        7,
        1,
        5,
        false,
        Cigar::from_aligned("KVLAAG", "KVL-AG").unwrap(),
    );
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.add_query_sequence("p1", Alphabet::Protein, b"MKVLAAGW", true).unwrap();
    w.add_target_sequence("p2", Alphabet::Protein, b"KVLAG", true).unwrap();
    w.write_record(&rec).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    let (q, t, unit) = r
        .reconstruct(
            &r.record(0).unwrap(),
            &r.query_sequences().unwrap(),
            &r.target_sequences().unwrap(),
        )
        .unwrap();
    assert_eq!((q.as_str(), t.as_str(), unit), ("KVLAAG", "KVL-AG", None));
}

//                       M  K  V  -  L  A  *
const GENE: &[u8] = b"ccATGAAAGTTCTGGCTTAAgg";
const PROTEIN: &[u8] = b"MKVQLA";

fn translated_file(nucleotide_is_query: bool, minus: bool) -> (Reader, Record) {
    // Codons 3..20 of GENE against residues 1..6: MKV, a residue with no
    // codon (Q), then LA. In nucleotide equivalents: 9M, 3 on the protein only, 6M.
    let dna: Vec<u8> = if minus {
        GENE.iter().rev().map(|&b| complement(b)).collect()
    } else {
        GENE.to_vec()
    };
    let (start, end) = if minus { (6, 20) } else { (3, 17) };
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    let rec = if nucleotide_is_query {
        w.add_query_sequence("gene", Alphabet::Nucleotide, &dna, true).unwrap();
        w.add_target_sequence("prot", Alphabet::Protein, PROTEIN, true).unwrap();
        Record::new("gene", "prot", start, end, 1, 6, minus, Cigar::new(9, vec![Pair::new(3, 6)]))
    } else {
        w.add_query_sequence("prot", Alphabet::Protein, PROTEIN, true).unwrap();
        w.add_target_sequence("gene", Alphabet::Nucleotide, &dna, true).unwrap();
        Record::new("prot", "gene", 1, 6, start, end, minus, Cigar::new(9, vec![Pair::new(-3, 6)]))
    };
    w.write_record(&rec).unwrap();
    (Reader::from_vec(w.finish().unwrap()).unwrap(), rec)
}

#[test]
fn nucleotide_to_protein_in_both_orders_and_strands() {
    for nucleotide_is_query in [true, false] {
        for minus in [false, true] {
            let (r, rec) = translated_file(nucleotide_is_query, minus);
            let back = r.record(0).unwrap();
            // A record written without a scoring system reads back with the placeholder name.
            assert_eq!(back.scoring_system.as_deref(), Some(bpaf_format::UNKNOWN_SCORING_SYSTEM));
            assert_eq!(Record { scoring_system: None, ..back.clone() }, rec);
            let (q, t, unit) = r
                .reconstruct(&back, &r.query_sequences().unwrap(), &r.target_sequences().unwrap())
                .unwrap();
            assert_eq!(unit, Some(RowUnit::Residue));
            let (dna_row, protein_row) = if nucleotide_is_query { (q, t) } else { (t, q) };
            assert_eq!(dna_row, "MKV-LA", "query nucleotide {nucleotide_is_query}, minus {minus}");
            assert_eq!(protein_row, "MKVQLA");
        }
    }
}

#[test]
fn a_frameshift_is_a_gap_that_is_not_a_multiple_of_three() {
    // ATG AAA G|T TCT GGC T: one base (the T after G) is extra in the DNA.
    //                       M   K   V     L   A
    let dna = b"ATGAAAGTTTCTGGCT";
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.add_query_sequence("gene", Alphabet::Nucleotide, dna, true).unwrap();
    w.add_target_sequence("prot", Alphabet::Protein, b"MKVLA", true).unwrap();
    // 9 columns in frame, 1 base with no residue, then 6 more columns.
    let rec = Record::new("gene", "prot", 1, 16, 1, 5, false, Cigar::new(9, vec![Pair::new(-1, 6)]));
    w.write_record(&rec).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    let (q, t, unit) = r
        .reconstruct(&rec, &r.query_sequences().unwrap(), &r.target_sequences().unwrap())
        .unwrap();
    assert_eq!(unit, Some(RowUnit::Nucleotide));
    assert_eq!(q, "ATGAAAGTTTCTGGCT");
    assert_eq!(t, ".M..K..V.-.L..A.");
}

#[test]
fn a_translated_gap_list_must_be_in_nucleotide_equivalents() {
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("gene", Alphabet::Nucleotide, None).unwrap();
    w.describe_target("prot", Alphabet::Protein, None).unwrap();
    // 5 residues against 15 bases, but the gap list counts residues.
    let wrong = Record::new("gene", "prot", 1, 15, 1, 5, false, Cigar::new(5, vec![]));
    assert!(matches!(w.write_record(&wrong), Err(Error::SpanMismatch(_))));
    let right = Record::new("gene", "prot", 1, 15, 1, 5, false, Cigar::new(15, vec![]));
    w.write_record(&right).unwrap();
}

#[test]
fn damaged_files_are_refused() {
    let good = write(&many(100), options(Compression::Zstd(3), 50));
    // A version 0 reader refuses the file, and this reader refuses version 0.
    assert!(matches!(
        bpaf_format::Reader::from_slice(&good),
        Err(Error::UnsupportedVersion { found: 1, .. })
    ));
    let v0 = bpaf_format::encode_to_vec(&many(2)).unwrap();
    assert!(matches!(
        Reader::from_vec(v0),
        Err(Error::UnsupportedVersion { found: 0, .. })
    ));
    // A sequence written with a digest but not stored keeps the digest;
    // a stored one does not need it.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.add_target_sequence("kept", Alphabet::Nucleotide, b"ACGTACGT", true).unwrap();
    w.add_target_sequence("named", Alphabet::Nucleotide, b"ACGTACGT", false).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert!(r.target_info("kept").unwrap().md5.is_none());
    assert!(r.target_info("named").unwrap().md5.is_some());
    assert_eq!(r.sizes().3, 18, "one packed 8-base entry");
    // An unknown codec in the first block.
    let mut bad = good.clone();
    bad[7] = 9;
    let r = Reader::from_vec(bad).unwrap();
    // (the block's checksum notices before the codec is looked at)
    assert!(matches!(r.records().next(), Some(Err(Error::BadBlock(_)))));
    assert!(r.record(60).is_ok(), "the second block is still readable");
    // Damage inside the compressed bytes.
    let mut bad = good.clone();
    bad[40] ^= 0xff;
    let r = Reader::from_vec(bad).unwrap();
    assert!(r.records().any(|x| x.is_err()));
}

/// Read `records` back from a file written with the given block size, by
/// every route, and return the `delta` byte of each block.
fn delta_roundtrip(records: &[Record], block: u32) -> Vec<u8> {
    let r = Reader::from_vec(write(records, options(Compression::Zstd(3), block))).unwrap();
    let back: Vec<Record> = r.records().collect::<Result<_>>().unwrap();
    assert_eq!(back, records);
    for n in (0..records.len() as u64).step_by(7) {
        assert_eq!(r.record(n).unwrap(), records[n as usize], "record {n}");
    }
    (0..r.blocks().len()).map(|i| r.block_sizes(i).unwrap().3).collect()
}

fn plain(q: &str, t: &str, q_start: u64, t_start: u64) -> Record {
    let mut r = Record::new(q, t, q_start, q_start + 9, t_start, t_start + 9, false, Cigar::new(10, vec![]));
    r.scoring_system = Some("m".into());
    r
}

#[test]
fn the_writer_picks_differences_per_block_and_field() {
    use bpaf_format::v1::delta;
    // Sorted along one query, far from its start: q_start as differences.
    let sorted: Vec<Record> = (0..300)
        .map(|i| plain("chr1", &format!("F{}", (i * 37) % 11), 50_000_000 + 400 * i, 1 + (i * 13) % 90))
        .collect();
    let masks = delta_roundtrip(&sorted, 100);
    assert!(masks.iter().all(|m| m & delta::Q_START != 0), "{masks:?}");
    assert!(masks.iter().all(|m| m & delta::T_START == 0), "{masks:?}");

    // A new query on every record, as with reads: qidx as differences.
    let reads: Vec<Record> = (0..400).map(|i| plain(&format!("read{i}"), "lib", 1 + i % 5, 7)).collect();
    let masks = delta_roundtrip(&reads, 100);
    assert_eq!(masks[0] & delta::QIDX, 0, "indices under 128 are already one byte");
    assert_ne!(masks[2] & delta::QIDX, 0, "{masks:?}");
    assert!(masks.iter().all(|m| m & delta::Q_START == 0));

    // Sorted by target instead.
    let by_target: Vec<Record> = (0..300)
        .map(|i| plain(&format!("q{}", (i * 7919) % 300), "chrT", 3, 9_000_000 + 250 * i))
        .collect();
    let masks = delta_roundtrip(&by_target, 150);
    assert!(masks.iter().all(|m| m & delta::T_START != 0 && m & delta::Q_START == 0), "{masks:?}");

    // Unsorted: nothing is gained, so nothing is stored as a difference.
    let shuffled: Vec<Record> = (0..300u64)
        .map(|i| plain("chr1", "chrT", 1 + (i * 2_654_435_761) % 90_000_000, 1 + (i * 2_246_822_519) % 80_000_000))
        .collect();
    let masks = delta_roundtrip(&shuffled, 100);
    assert!(masks.iter().all(|&m| m == 0), "{masks:?}");

    // Differences can be turned off.
    let mut o = options(Compression::None, 100);
    o.delta = false;
    let r = Reader::from_vec(write(&sorted, o)).unwrap();
    assert!((0..3).all(|i| r.block_sizes(i).unwrap().3 == 0));
    assert_eq!(r.records().collect::<Result<Vec<_>>>().unwrap(), sorted);
}

#[test]
fn stretches_of_a_sequence_can_be_stored_without_the_whole() {
    let mut w = Writer::new(Vec::new(), options(Compression::None, 16)).unwrap();
    // Two touching fragments become one stretch: 11-18, then 31-34.
    w.add_query_fragments(
        "chr1",
        Alphabet::Nucleotide,
        &[(11, b"ACGT"), (15, b"ttga"), (31, b"GGCC")],
    )
    .unwrap();
    w.add_target_fragments("P1", Alphabet::Protein, &[(5, b"MKV"), (20, b"LA*")]).unwrap();
    w.describe_target("P1", Alphabet::Protein, Some(40)).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();

    let q = r.query_info("chr1").unwrap();
    assert!(q.has_letters && q.partial && q.length.is_none() && q.md5.is_none());
    let t = r.target_info("P1").unwrap();
    assert!(t.partial && t.length == Some(40) && t.length_stated);

    let qs = r.query_sequences().unwrap();
    assert_eq!(qs.stretches("chr1"), Some(vec![(11, 18), (31, 34)]));
    assert_eq!(qs.get("chr1", 13, 16, Strand::Plus).unwrap(), "GTtt");
    assert_eq!(qs.get("chr1", 31, 34, Strand::Minus).unwrap(), "GGCC");
    assert_eq!(qs.get("chr1", 33, 34, Strand::Minus).unwrap(), "GG");
    // Stored stretches say nothing about the sequence's length.
    assert_eq!(qs.sequence_len("chr1").unwrap(), None);
    for (a, b) in [(1, 4), (10, 12), (17, 19), (18, 31), (35, 36)] {
        assert!(
            matches!(qs.get("chr1", a, b, Strand::Plus), Err(Error::SpanMismatch(_))),
            "{a}-{b}"
        );
    }
    let ts = r.target_sequences().unwrap();
    assert_eq!(ts.get("P1", 20, 22, Strand::Plus).unwrap(), "LA*");
    assert_eq!(ts.get("P1", 6, 7, Strand::Plus).unwrap(), "KV");
    assert_eq!(ts.sequence_len("P1").unwrap(), Some(40));

    // Outside a stretch, another source is asked.
    struct Ns;
    impl SequenceSource for Ns {
        fn get(&self, _: &str, start: u64, end: u64, _: Strand) -> Result<String> {
            Ok("N".repeat((end - start + 1) as usize))
        }
    }
    let qs = r.query_sequences().unwrap().or(&Ns);
    assert_eq!(qs.get("chr1", 1, 3, Strand::Plus).unwrap(), "NNN");
    assert_eq!(qs.get("chr1", 11, 13, Strand::Plus).unwrap(), "ACG");
}

#[test]
fn fragments_are_checked_and_lengths_say_where_they_came_from() {
    let mut w = Writer::new(Vec::new(), options(Compression::None, 16)).unwrap();
    let refused = |r: Result<()>| matches!(r, Err(Error::SequenceNotAccepted(_)));
    assert!(refused(w.add_query_fragments("a", Alphabet::Nucleotide, &[(5, b"ACGT"), (8, b"A")])));
    assert!(refused(w.add_query_fragments("a", Alphabet::Nucleotide, &[(0, b"ACGT")])));
    assert!(refused(w.add_query_fragments("a", Alphabet::Unknown, &[(1, b"ACGT")])));
    w.describe_query("b", Alphabet::Nucleotide, Some(10)).unwrap();
    assert!(refused(w.add_query_fragments("b", Alphabet::Nucleotide, &[(8, b"ACGT")])));
    w.add_query_fragments("b", Alphabet::Nucleotide, &[(7, b"ACGT")]).unwrap();
    // A later call adds to the stretches already given.
    w.add_query_fragments("b", Alphabet::Nucleotide, &[(1, b"AC")]).unwrap();
    // A length counted from letters is not marked as stated, even if stated too.
    w.describe_query("c", Alphabet::Nucleotide, Some(4)).unwrap();
    w.add_query_sequence("c", Alphabet::Nucleotide, b"ACGT", false).unwrap();
    w.describe_query("c", Alphabet::Nucleotide, Some(4)).unwrap();
    // The whole sequence replaces stretches.
    w.add_query_fragments("d", Alphabet::Nucleotide, &[(2, b"CG")]).unwrap();
    w.add_query_sequence("d", Alphabet::Nucleotide, b"ACGT", true).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert!(r.query_info("b").unwrap().length_stated);
    let c = r.query_info("c").unwrap();
    assert!(!c.length_stated && c.md5 == Some(sequence_md5(b"ACGT")));
    let d = r.query_info("d").unwrap();
    assert!(d.has_letters && !d.partial && !d.length_stated);
    assert_eq!(r.query_sequences().unwrap().get("d", 1, 4, Strand::Plus).unwrap(), "ACGT");
}

#[test]
fn checksums_catch_damage_that_nothing_else_would() {
    let good = write(&many(100), options(Compression::None, 50));
    let r = Reader::from_vec(good.clone()).unwrap();
    assert_eq!(r.records().count(), 100);
    // One changed byte in the middle of an uncompressed block.
    let mut bad = good.clone();
    bad[200] ^= 0x01;
    let r = Reader::from_vec(bad).unwrap();
    assert!(matches!(r.records().next(), Some(Err(Error::BadBlock(_)))));
    assert!(r.record(60).is_ok(), "the second block is untouched");
    // One changed byte in the tail.
    let mut bad = good.clone();
    let at = bad.len() - 20;
    bad[at] ^= 0x01;
    assert!(matches!(Reader::from_vec(bad), Err(Error::BadBlock(_))));
}

#[test]
fn the_sort_order_is_found_and_regions_are_looked_up() {
    // Sorted by query: chrA then chrB, starts ascending. One early record is
    // long, so it overlaps regions far past where it starts.
    let mut records = Vec::new();
    for (q, n) in [("chrA", 300u64), ("chrB", 200)] {
        for i in 0..n {
            let start = 100 + 20 * i;
            let len = if q == "chrA" && i == 3 { 5000 } else { 10 };
            let mut r = Record::new(q, format!("F{}", (i * 7) % 11), start, start + len - 1, 1, len, false, Cigar::new(len, vec![]));
            r.scoring_system = Some("m".into());
            records.push(r);
        }
    }
    let r = Reader::from_vec(write(&records, options(Compression::Zstd(3), 16))).unwrap();
    assert_eq!(r.sort_order(), SortOrder::Query);
    for (name, a, b) in [("chrA", 1, 99), ("chrA", 100, 100), ("chrA", 3000, 3050), ("chrA", 5200, 5300),
                         ("chrA", 7000, 9000), ("chrB", 1, 150), ("chrB", 4000, 4100), ("chrB", 9000, 9999), ("chrC", 1, 10)] {
        let want: Vec<&Record> = records
            .iter()
            .filter(|x| x.query_id == name && x.query_start <= b && x.query_end >= a)
            .collect();
        let got = r.overlapping(name, a, b).unwrap();
        assert_eq!(got.iter().collect::<Vec<_>>(), want, "{name}:{a}-{b}");
    }
    // The same records ordered by target instead.
    let mut by_target = records.clone();
    let order: Vec<String> = { let mut seen = Vec::new(); for x in &by_target { if !seen.contains(&x.target_id) { seen.push(x.target_id.clone()); } } seen };
    by_target.sort_by_key(|x| (order.iter().position(|t| *t == x.target_id), x.target_start, x.query_id.clone(), x.query_start));
    // Target order follows the sequence table, which is first-use order, so
    // name the targets in that order first.
    let mut w = Writer::new(Vec::new(), options(Compression::None, 16)).unwrap();
    for t in &order {
        w.describe_target(t, Alphabet::Nucleotide, None).unwrap();
    }
    w.write_records(&by_target).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert_eq!(r.sort_order(), SortOrder::Target);
    let got = r.overlapping("F3", 1, 5).unwrap();
    assert_eq!(got.len(), records.iter().filter(|x| x.target_id == "F3").count());
    // Neither order.
    let mut mixed = records.clone();
    mixed.swap(0, 250);
    let r = Reader::from_vec(write(&mixed, options(Compression::None, 16))).unwrap();
    assert_eq!(r.sort_order(), SortOrder::Unsorted);
    assert!(r.blocks().iter().all(|b| b.key.is_none()));
    assert!(r.overlapping("chrA", 1, 10).is_err());
}

#[test]
fn records_carry_tags_and_files_say_where_they_came_from() {
    let mut records = many(40);
    for (i, r) in records.iter_mut().enumerate() {
        if i % 3 == 0 {
            r.tags.push(("identities".into(), TagValue::Int(i as i64 - 5)));
        }
        if i % 4 == 0 {
            r.tags.push(("coverage".into(), TagValue::Float(0.5 + i as f32)));
            r.tags.push(("note".into(), TagValue::Text(format!("copy {i}"))));
        }
    }
    let mut w = Writer::new(Vec::new(), options(Compression::Zstd(3), 16)).unwrap();
    w.write_records(&records).unwrap();
    // A tag keeps one type; the refused record leaves the file intact.
    let mut wrong = records[0].clone();
    wrong.tags = vec![("identities".into(), TagValue::Text("many".into()))];
    assert!(matches!(w.write_record(&wrong), Err(Error::InvalidRecord(_))));
    w.set_query_file("genome.fa");
    w.set_row_check(RowCheck { matched: 38, masked: 1, differed: 0, no_sequence: 1 });
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert_eq!(r.records().collect::<Result<Vec<_>>>().unwrap(), records);
    assert_eq!(r.record(12).unwrap().tags.len(), 3);
    assert_eq!(
        r.tag_names().collect::<Vec<_>>(),
        [("identities", "int"), ("coverage", "float"), ("note", "text")]
    );
    assert_eq!((r.query_file(), r.target_file()), (Some("genome.fa"), None));
    assert_eq!(r.row_check().unwrap().masked, 1);
    // A record without tags is no larger than before, and version 0 refuses tags.
    let plain = Reader::from_vec(write(&many(40), options(Compression::None, 16))).unwrap();
    assert!(plain.tag_names().next().is_none() && plain.row_check().is_none());
    assert!(bpaf_format::encode_to_vec(&records[..1]).is_err());
}

/// Rewrite an uncompressed file's tail with `edit` applied to its raw bytes.
fn with_tail(file: &[u8], edit: impl Fn(&mut Vec<u8>)) -> Vec<u8> {
    let n = file.len();
    let tail_start = u64::from_le_bytes(file[n - 13..n - 5].try_into().unwrap()) as usize;
    assert_eq!(file[tail_start], 0, "tail is not compressed");
    let raw_len = file[tail_start + 1] as usize;
    assert!(raw_len < 0x80 && file[tail_start + 2] as usize == raw_len);
    let mut raw = file[tail_start + 3..tail_start + 3 + raw_len].to_vec();
    edit(&mut raw);
    let mut tail = vec![0, raw.len() as u8, raw.len() as u8];
    tail.extend_from_slice(&raw);
    let mut crc = !0u32;
    for &b in &tail {
        crc ^= b as u32;
        for _ in 0..8 {
            crc = (crc >> 1) ^ (0xEDB8_8320 & (crc & 1).wrapping_neg());
        }
    }
    let crc = !crc;
    let mut out = file[..tail_start].to_vec();
    out.extend_from_slice(&tail);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&file[n - 13..]);
    out
}

#[test]
fn kind_bits_that_contradict_each_other_are_refused() {
    let none = Options { compression: Compression::None, ..Options::default() };
    let mut w = Writer::new(Vec::new(), none).unwrap();
    w.describe_query("q", Alphabet::Nucleotide, None).unwrap();
    w.describe_target("t", Alphabet::Nucleotide, None).unwrap();
    let good = w.finish().unwrap();
    // raw tail: names 0 | 1 "q" kind | 1 "t" kind | ...
    assert!(Reader::from_vec(with_tail(&good, |_| ())).is_ok());
    for (at, kind) in [
        (4, 0x81), // query: LENGTH_STATED without HAS_LENGTH
        (4, 0x41), // query: PARTIAL without HAS_LETTERS
        (4, 0x05), // query: CIRCULAR
        (8, 0x05), // target: CIRCULAR without HAS_LENGTH
    ] {
        let bad = with_tail(&good, |raw| {
            assert_eq!(raw[at], 0x01);
            raw[at] = kind;
        });
        assert!(
            matches!(Reader::from_vec(bad), Err(Error::InvalidSequence(_))),
            "kind {kind:#04x} at {at}"
        );
    }
    // A kind bit this version does not define (a two-byte varint).
    let bad = with_tail(&good, |raw| {
        raw.splice(4..5, [0x81, 0x02]);
    });
    assert!(matches!(Reader::from_vec(bad), Err(Error::InvalidSequence(_))));
    // A tail section this version does not know is skipped and kept.
    let more = with_tail(&good, |raw| {
        assert_eq!(raw.pop(), Some(0));
        raw.extend_from_slice(&[1, 77, 3, b'a', b'b', b'c']);
    });
    let r = Reader::from_vec(more).unwrap();
    assert_eq!(r.unknown_sections(), [(77, b"abc".to_vec())]);
    assert!(r.query_info("q").is_some());
    // Bytes after the last section are refused.
    let bad = with_tail(&good, |raw| raw.push(0));
    assert!(matches!(Reader::from_vec(bad), Err(Error::BadBlock(_))));
    // The writer refuses a circular target it has no length for.
    let mut rec = plain("q", "t", 1, 1);
    rec.target_circular = true;
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.write_record(&rec).unwrap();
    assert!(matches!(w.finish(), Err(Error::InvalidSequence(_))));
}

#[test]
fn alphabet_pairs_without_a_rule_are_refused() {
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("p", Alphabet::Protein, None).unwrap();
    w.describe_target("p2", Alphabet::Protein, None).unwrap();
    // Protein against a sequence of unknown alphabet.
    assert!(matches!(
        w.write_record(&plain("p", "u", 1, 1)),
        Err(Error::InvalidRecord(_))
    ));
    // ORIENT_C between two proteins.
    let mut rec = plain("p", "p2", 1, 1);
    rec.orient_c = true;
    assert!(matches!(w.write_record(&rec), Err(Error::InvalidRecord(_))));
    rec.orient_c = false;
    w.write_record(&rec).unwrap();
}

#[test]
fn the_empty_file_of_the_spec() {
    let none = Options { compression: Compression::None, ..Options::default() };
    let file = Writer::new(Vec::new(), none).unwrap().finish().unwrap();
    let hex: Vec<String> = file.iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(
        hex.join(" "),
        "42 50 41 46 01 01 00 00 09 09 00 00 00 00 00 00 00 00 00 20 d3 8d fc \
         07 00 00 00 00 00 00 00 42 50 41 46 01"
    );
}

#[test]
fn the_tandem_example_of_the_spec() {
    // Appendix A.5.
    let mut rec = Record::new(
        "chr1",
        "(ACG)n",
        101,
        110,
        2,
        11,
        false,
        Cigar::from_aligned("CGACGTAC-AC", "CGACG-ACGAC").unwrap(),
    );
    rec.target_circular = true;
    let none = Options { compression: Compression::None, ..Options::default() };
    let mut w = Writer::new(Vec::new(), none).unwrap();
    w.add_target_sequence("(ACG)n", Alphabet::Nucleotide, b"ACG", true).unwrap();
    w.write_record(&rec).unwrap();
    let file = w.finish().unwrap();
    // The record, after the block's five header bytes.
    assert_eq!(
        file[12..27],
        [0x0e, 0x00, 0x65, 0x00, 0x02, 0x0a, 0x0a, 0x00, 0x00, 0x02, 0x05, 0x01, 0x02, 0x02, 0x02]
    );
    // The unit's letters, after the block's checksum.
    assert_eq!(
        file[31..48],
        [1, 0, 0, 0, 3, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0x18]
    );
    // Its table entry: name, kind, length 3, letters at 31, 17 bytes.
    let entry = [0x06, b'(', b'A', b'C', b'G', b')', b'n', 0x2d, 0x03, 0x1f, 0x11];
    assert!(file.windows(entry.len()).any(|w| w == entry));
}

#[test]
fn the_one_record_file_of_the_spec() {
    // Spec §15.2.
    let none = Options { compression: Compression::None, ..Options::default() };
    let mut w = Writer::new(Vec::new(), none).unwrap();
    w.describe_query("chr1", Alphabet::Nucleotide, Some(1000)).unwrap();
    w.add_target_sequence("AluY", Alphabet::Nucleotide, b"GGCCGGGCGC", false).unwrap();
    let mut rec = Record::new(
        "chr1",
        "AluY",
        101,
        112,
        1,
        10,
        false,
        Cigar::from_aligned("AAAAACCAAAAA", "AAAAA--AAAAA").unwrap(),
    );
    rec.scoring_system = Some("m1".into());
    rec.score = Some(42.0);
    w.write_record(&rec).unwrap();
    let file = w.finish().unwrap();
    let hex: Vec<String> = file.iter().map(|b| format!("{b:02x}")).collect();
    let spec = "42 50 41 46 01 01 00 \
        00 00 01 0e 0e 0d 00 65 00 01 0c 0a 00 22 54 01 05 03 05 a7 cc a5 6d \
        00 32 32 01 02 6d 31 01 04 63 68 72 31 89 01 e8 07 01 04 41 6c 75 59 19 0a \
        5e dd 9b 82 e3 a3 82 01 4f 5b 88 7e 50 d5 a6 10 \
        01 01 07 01 00 65 00 70 00 00 00 00 7a a5 bd fa \
        1e 00 00 00 00 00 00 00 42 50 41 46 01";
    assert_eq!(hex.join(" "), spec.split_whitespace().collect::<Vec<_>>().join(" "));
    assert_eq!(file.len(), 100);
}

#[test]
fn a_digest_counted_from_a_stream_is_recorded_without_letters() {
    use bpaf_format::SequenceMd5;
    let letters = b"acgtACGTNNacgt";
    let mut h = SequenceMd5::new();
    h.update(&letters[..5]);
    h.update(&letters[5..]);
    assert_eq!(h.length(), 14);
    let md5 = h.finish();
    assert_eq!(md5, sequence_md5(letters));

    // After the records and the stretches.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("q", Alphabet::Nucleotide, None).unwrap();
    w.write_record(&plain("q", "t", 1, 1)).unwrap();
    w.add_query_fragment("q", Alphabet::Nucleotide, 1, b"acgtACGTNN").unwrap();
    w.add_query_digest("q", Alphabet::Nucleotide, 14, md5).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    let q = r.query_info("q").unwrap();
    assert_eq!((q.length, q.md5, q.length_stated, q.partial), (Some(14), Some(md5), false, true));
    assert_eq!(r.query_index("q"), Some(0));

    // Before them; a stated length that agrees becomes a counted one.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("q", Alphabet::Nucleotide, Some(14)).unwrap();
    w.add_query_digest("q", Alphabet::Nucleotide, 14, md5).unwrap();
    assert!(w.add_query_fragment("q", Alphabet::Nucleotide, 10, b"ACGTAC").is_err());
    assert!(w.write_record(&plain("q", "t", 6, 1)).is_err(), "ends at 15");
    w.write_record(&plain("q", "t", 5, 1)).unwrap();
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert!(!r.query_info("q").unwrap().length_stated);

    // A length shorter than what is already on the sequence, or a second digest.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.describe_query("q", Alphabet::Nucleotide, None).unwrap();
    w.write_record(&plain("q", "t", 1, 1)).unwrap();
    assert!(w.add_query_digest("q", Alphabet::Nucleotide, 9, md5).is_err());
    w.add_query_fragment("q", Alphabet::Nucleotide, 20, b"ACGT").unwrap();
    assert!(w.add_query_digest("q", Alphabet::Nucleotide, 22, md5).is_err());
    w.add_query_digest("q", Alphabet::Nucleotide, 23, md5).unwrap();
    assert!(w.add_query_digest("q", Alphabet::Nucleotide, 23, [0; 16]).is_err());
}

#[test]
fn a_required_sort_order_refuses_the_first_record_out_of_order() {
    let o = Options { require_sort: Some(SortOrder::Query), ..Options::default() };
    let mut w = Writer::new(Vec::new(), o).unwrap();
    w.write_record(&plain("a", "t", 50, 1)).unwrap();
    w.write_record(&plain("a", "t", 50, 1)).unwrap();
    let e = w.write_record(&plain("a", "t", 49, 1)).unwrap_err().to_string();
    assert!(e.contains("a:49 follows a:50"), "{e}");
    w.write_record(&plain("b", "t", 1, 1)).unwrap();
    assert!(w.write_record(&plain("a", "t", 60, 1)).is_err());
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert_eq!((r.records().count(), r.sort_order()), (3, SortOrder::Query));
}

#[test]
fn a_target_is_circular_for_all_of_its_records_or_none() {
    let mut circ = plain("q", "unit", 1, 2);
    circ.target_circular = true;
    // Declared before any record.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.add_target_sequence("unit", Alphabet::Nucleotide, b"ACG", true).unwrap();
    w.set_target_circular("unit").unwrap();
    assert!(w.write_record(&plain("q", "unit", 1, 1)).is_err());
    w.write_record(&circ).unwrap();
    let mut late = circ.clone();
    (late.target_start, late.target_end) = (4, 13);
    assert!(w.write_record(&late).is_err(), "t_start past the unit");
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    assert!(r.target_info("unit").unwrap().circular);
    // Learned from the first record; a later one may not disagree.
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    w.write_record(&plain("q", "lin", 1, 1)).unwrap();
    let mut bad = plain("q", "lin", 1, 1);
    bad.target_circular = true;
    assert!(w.write_record(&bad).is_err());
    assert!(w.set_target_circular("lin").is_err());
    // A linear target's records stay inside its length.
    w.describe_target("short", Alphabet::Nucleotide, Some(9)).unwrap();
    assert!(w.write_record(&plain("q", "short", 1, 1)).is_err());
    assert!(w.describe_target("lin", Alphabet::Unknown, Some(9)).is_err());
}

#[test]
fn stretches_may_come_one_at_a_time_and_overlap() {
    //            1234567890123456789012
    let genome = b"ACGTTGCAAGGCTTAACCGGTT";
    let mut w = Writer::new(Vec::new(), Options::default()).unwrap();
    let mut add = |start: u64, end: u64| {
        w.add_query_fragment("g", Alphabet::Nucleotide, start, &genome[start as usize - 1..end as usize])
    };
    add(3, 6).unwrap();
    add(5, 9).unwrap(); // overlaps
    add(10, 11).unwrap(); // touches
    add(18, 20).unwrap();
    add(15, 16).unwrap(); // out of order
    add(1, 4).unwrap(); // extends the first to the left
    add(16, 18).unwrap(); // joins two
    add(4, 5).unwrap(); // inside
    assert!(w.add_query_fragment("g", Alphabet::Nucleotide, 9, b"TG").is_err(), "letters differ");
    assert!(w.add_query_fragment("g", Alphabet::Nucleotide, 30, b"AC-G").is_err());
    w.add_query_fragment("g", Alphabet::Nucleotide, 11, b"g").unwrap(); // case aside
    let r = Reader::from_vec(w.finish().unwrap()).unwrap();
    let seqs = r.query_sequences().unwrap();
    assert_eq!(seqs.stretches("g").unwrap(), [(1, 11), (15, 20)]);
    assert_eq!(seqs.get("g", 1, 11, Strand::Plus).unwrap(), "ACGTTGCAAGG");
    assert_eq!(seqs.get("g", 15, 20, Strand::Plus).unwrap(), "AACCGG");
    assert!(seqs.get("g", 11, 15, Strand::Plus).is_err());
}

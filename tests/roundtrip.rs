//! Round-trip and reconstruction behaviour.

use bpaf_format::*;
use std::collections::HashMap;

fn sample_records() -> Vec<Record> {
    let mut a = Record::from_aligned(
        "chr1",
        "AluY",
        101,
        118,
        5000,
        5017,
        false,
        "ACGTACGT--ACGTACGTAC",
        "ACGTACGTTTACGT--GTAC",
    )
    .unwrap();
    a.score = Some(2345.5);
    a.evalue = Some(1e-40);
    a.div_pm = Some(1234);
    a.bit_score = Some(88.25);
    a.scoring_system = Some("20p43g.matrix".into());

    // No optional fields; minus strand; no gaps.
    let b = Record::new(
        "chr2",
        "L1HS",
        1,
        30,
        900,
        929,
        true,
        Cigar::new(30, vec![]),
    );

    // Leading and trailing indels, reused query id: 6 query letters, 8 target letters.
    let c = Record::from_aligned(
        "chr1",
        "MIR",
        7,
        12,
        40,
        47,
        false,
        "--ACGTAC--",
        "GGACGT--CC",
    )
    .unwrap();

    vec![a, b, c]
}

#[test]
fn records_roundtrip_through_bytes() {
    let recs = sample_records();
    let bytes = encode_to_vec(&recs).unwrap();

    let reader = Reader::from_slice(&bytes).unwrap();
    let out: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();

    assert_eq!(out.len(), recs.len());
    for (want, got) in recs.iter().zip(&out) {
        assert_eq!(want.query_id, got.query_id);
        assert_eq!(want.target_id, got.target_id);
        assert_eq!(want.query_start, got.query_start);
        assert_eq!(want.query_end, got.query_end);
        assert_eq!(want.target_start, got.target_start);
        assert_eq!(want.target_end, got.target_end);
        assert_eq!(want.orient_c, got.orient_c);
        assert_eq!(want.score, got.score);
        assert_eq!(want.evalue, got.evalue);
        assert_eq!(want.div_pm, got.div_pm);
        assert_eq!(want.bit_score, got.bit_score);
        assert_eq!(want.cigar, got.cigar);
    }
    // Records that never set a scoring system decode to the fallback name.
    assert_eq!(
        out[1].scoring_system.as_deref(),
        Some(UNKNOWN_SCORING_SYSTEM)
    );
    assert_eq!(reader.count_records().unwrap(), 3);
}

#[test]
fn roundtrip_through_a_file() {
    let dir = std::env::temp_dir().join(format!("bpaf-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("out.bpaf");

    let recs = sample_records();
    encode_to_path(&path, &recs).unwrap();

    let reader = Reader::from_path(&path).unwrap();
    let out: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();
    assert_eq!(out.len(), 3);
    assert_eq!(out[0].cigar, recs[0].cigar);

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn streaming_writer_matches_encode_to_vec() {
    let recs = sample_records();
    let mut w = Writer::new(Vec::new()).unwrap();
    for r in &recs {
        w.write_record(r).unwrap();
    }
    assert_eq!(w.finish().unwrap(), encode_to_vec(&recs).unwrap());
}

#[test]
fn cigar_derivation_is_stable_across_a_roundtrip() {
    for (q, t) in [
        ("ACGT", "ACGT"),
        ("--ACGT", "GGACGT"),
        ("ACGT--", "ACGTGG"),
        ("AC--GT", "ACGGGT"),
        ("ACGGGT", "AC--GT"),
        ("A-C-G-T", "AGCGGGT"),
    ] {
        let c = Cigar::from_aligned(q, t).unwrap();
        let (qu, tu): (String, String) = (
            q.chars().filter(|&ch| ch != '-').collect(),
            t.chars().filter(|&ch| ch != '-').collect(),
        );
        assert_eq!(
            c.rebuild_aligned(&qu, &tu).unwrap(),
            (q.to_string(), t.to_string())
        );

        let (q_need, t_need) = c.ungapped_span_lengths();
        assert_eq!((q_need, t_need), (qu.len() as u64, tu.len() as u64));
    }
}

// ---- reconstruction ----

struct FastaMap(HashMap<String, String>);

impl SequenceSource for FastaMap {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SpanMismatch(format!("no such sequence {id}")))?;
        let sub: String = seq
            .chars()
            .skip(start as usize - 1)
            .take((end - start + 1) as usize)
            .collect();
        Ok(match strand {
            Strand::Plus => sub,
            Strand::Minus => sub.chars().rev().map(complement).collect(),
        })
    }
}

fn complement(c: char) -> char {
    match c {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        other => other,
    }
}

#[test]
fn reconstructs_aligned_rows_from_sequences() {
    let seqs = FastaMap(HashMap::from([
        ("q".to_string(), "TTACGTACGTACGTACGTACTT".to_string()),
        ("t".to_string(), "ACGTACGTTTACGTGTAC".to_string()),
    ]));

    // Query letters live at q[3..20] (1-based, closed).
    let rec = Record::from_aligned(
        "q",
        "t",
        3,
        20,
        1,
        18,
        false,
        "ACGTACGT--ACGTACGTAC",
        "ACGTACGTTTACGT--GTAC",
    )
    .unwrap();

    let (aq, at) = rec.reconstruct(&seqs, &seqs).unwrap();
    assert_eq!(aq, "ACGTACGT--ACGTACGTAC");
    assert_eq!(at, "ACGTACGTTTACGT--GTAC");
}

#[test]
fn reconstruct_uses_reverse_complement_for_orient_c() {
    let seqs = FastaMap(HashMap::from([
        ("q".to_string(), "ACGT".to_string()),
        ("t".to_string(), "ACGT".to_string()),
    ]));
    let rec = Record::new("q", "t", 1, 4, 1, 4, true, Cigar::new(4, vec![]));
    let (aq, at) = rec.reconstruct(&seqs, &seqs).unwrap();
    assert_eq!(aq, "ACGT");
    assert_eq!(at, "ACGT"); // revcomp of ACGT is ACGT
}

#[test]
fn reconstruct_fails_loudly_on_span_mismatch() {
    let seqs = FastaMap(HashMap::from([
        ("q".to_string(), "ACGTACGT".to_string()),
        ("t".to_string(), "ACGTACGT".to_string()),
    ]));
    // Coordinates claim 8 query letters, but the CIGAR only consumes 4.
    let mut rec = Record::new("q", "t", 1, 8, 1, 8, false, Cigar::new(4, vec![]));
    rec.cigar = Some(Cigar::new(4, vec![]));
    assert!(matches!(
        rec.reconstruct(&seqs, &seqs),
        Err(Error::SpanMismatch(_))
    ));
}

// ---- writer validation ----

#[test]
fn writer_rejects_cigar_that_disagrees_with_coordinates() {
    let rec = Record::new("q", "t", 1, 100, 1, 100, false, Cigar::new(4, vec![]));
    assert!(matches!(encode_to_vec([&rec]), Err(Error::SpanMismatch(_))));
}

#[test]
fn writer_span_check_can_be_disabled() {
    let rec = Record::new("q", "t", 1, 100, 1, 100, false, Cigar::new(4, vec![]));
    let mut w = Writer::new(Vec::new()).unwrap().check_spans(false);
    w.write_record(&rec).unwrap();
    let bytes = w.finish().unwrap();
    assert_eq!(
        Reader::from_slice(&bytes).unwrap().count_records().unwrap(),
        1
    );
}

#[test]
fn writer_rejects_zero_based_coordinates() {
    let rec = Record::new("q", "t", 0, 9, 1, 10, false, Cigar::new(10, vec![]));
    assert!(matches!(
        encode_to_vec([&rec]),
        Err(Error::InvalidRecord(_))
    ));
}

#[test]
fn multibyte_identifiers_survive() {
    let mut rec = Record::new("配列-α", "反復β", 1, 4, 1, 4, false, Cigar::new(4, vec![]));
    rec.scoring_system = Some("матрица".into());
    let bytes = encode_to_vec([&rec]).unwrap();
    let reader = Reader::from_slice(&bytes).unwrap();
    let got = reader.records().next().unwrap().unwrap();
    assert_eq!(got.query_id, "配列-α");
    assert_eq!(got.target_id, "反復β");
    assert_eq!(got.scoring_system.as_deref(), Some("матрица"));
}

#[test]
fn large_coordinates_and_many_records() {
    let recs: Vec<Record> = (0..500u64)
        .map(|i| {
            let start = 1 + i * 1_000_000_000;
            Record::new(
                format!("chr{}", i % 24),
                format!("fam{}", i % 7),
                start,
                start + 99,
                start,
                start + 99,
                i % 2 == 0,
                Cigar::new(100, vec![]),
            )
        })
        .collect();

    let bytes = encode_to_vec(&recs).unwrap();
    let reader = Reader::from_slice(&bytes).unwrap();
    assert_eq!(reader.count_records().unwrap(), 500);
    assert_eq!(reader.tables().qids.len(), 24);
    assert_eq!(reader.tables().tids.len(), 7);

    let out: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();
    assert_eq!(out[499].query_start, 1 + 499 * 1_000_000_000);
    assert!(!out[499].orient_c);
}

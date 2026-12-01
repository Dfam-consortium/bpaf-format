//! `TARGET_CIRCULAR` records (spec §4.4), including the tandem repeat convention.

use bpaf_format::*;
use std::collections::HashMap;

/// Whole sequences by id. Reports lengths, so circular targets can be read.
struct Seqs(HashMap<&'static str, &'static str>);

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            other => other as char,
        })
        .collect()
}

impl SequenceSource for Seqs {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SpanMismatch(format!("no sequence named {id}")))?;
        if start == 0 || end as usize > seq.len() {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} is outside the sequence"
            )));
        }
        let s = &seq[start as usize - 1..end as usize];
        Ok(match strand {
            Strand::Plus => s.to_string(),
            Strand::Minus => revcomp(s),
        })
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        Ok(self.0.get(id).map(|s| s.len() as u64))
    }
}

/// The same sequences, but with no lengths (the trait default).
struct NoLengths(Seqs);

impl SequenceSource for NoLengths {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        self.0.get(id, start, end, strand)
    }
}

/// Query sequence with `letters` placed at 1-based `start`.
fn query_at(start: usize, letters: &str) -> &'static str {
    let mut s = "N".repeat(start - 1);
    s.push_str(letters);
    Box::leak(s.into_boxed_str())
}

/// Spec §4.4.2: unit `ACG`, query `chr1:101-110` = `CGACGTACAC`.
fn worked_example() -> Record {
    let cigar = Cigar::new(5, vec![Pair::new(-1, 2), Pair::new(1, 2)]);
    let mut rec = Record::new("chr1", "(ACG)n", 101, 110, 2, 11, false, cigar);
    rec.target_circular = true;
    rec
}

#[test]
fn worked_example_bytes() {
    let rec = worked_example();
    let mut w = Writer::new(Vec::new()).unwrap();
    w.write_record(&rec).unwrap();
    let bytes = w.finish().unwrap();

    #[rustfmt::skip]
    let expected: [u8; 15] = [
        0x0e,                               // reclen = 14
        0x00, 0x00,                         // qidx, tidx
        0x65, 0x0a,                         // q_start = 101, q_len = 10
        0x02, 0x0a,                         // t_start = 2, t_len = 10
        0x00,                               // midx
        0x20,                               // flags = TARGET_CIRCULAR
        0x02, 0x05, 0x01, 0x02, 0x02, 0x02, // cigar
    ];
    assert_eq!(&bytes[7..7 + 15], &expected);

    let r = Reader::from_slice(&bytes).unwrap();
    let got = r.records().next().unwrap().unwrap();
    assert!(got.target_circular);
    assert!(!got.orient_c);
    assert_eq!((got.target_start, got.target_end), (2, 11));
    assert_eq!(got.cigar, rec.cigar);
}

#[test]
fn worked_example_reconstructs() {
    let seqs = Seqs(HashMap::from([
        ("chr1", query_at(101, "CGACGTACAC")),
        ("(ACG)n", "ACG"),
    ]));
    let (q, t) = worked_example().reconstruct(&seqs, &seqs).unwrap();
    assert_eq!(q, "CGACGTAC-AC");
    assert_eq!(t, "CGACG-ACGAC");
}

#[test]
fn flag_clear_is_unchanged_and_absent_from_bytes() {
    let mut rec = worked_example();
    rec.target_circular = false;
    let bytes = encode_to_vec([&rec]).unwrap();
    assert_eq!(bytes[7 + 8], 0x00);
    let got = Reader::from_slice(&bytes).unwrap().records().next().unwrap().unwrap();
    assert!(!got.target_circular);

    // Read as linear, the span runs off the end of the 3-letter target.
    let seqs = Seqs(HashMap::from([
        ("chr1", query_at(101, "CGACGTACAC")),
        ("(ACG)n", "ACG"),
    ]));
    assert!(rec.reconstruct(&seqs, &seqs).is_err());
}

/// A span that does not wrap reads the same with the flag set or clear.
#[test]
fn span_within_target_matches_linear() {
    let seqs = Seqs(HashMap::from([("q", "CGTA"), ("t", "ACGTAC")]));
    let mut rec = Record::new("q", "t", 1, 4, 2, 5, false, Cigar::new(4, vec![]));
    let linear = rec.reconstruct(&seqs, &seqs).unwrap();
    rec.target_circular = true;
    assert_eq!(rec.reconstruct(&seqs, &seqs).unwrap(), linear);
    assert_eq!(linear.1, "CGTA");
}

/// A query gap that starts in the last column and ends in the first.
#[test]
fn gap_crossing_the_wrap() {
    // Unit ACGT from column 3: G T A C G T A C. Columns 4 and 1 (T A) are skipped.
    let seqs = Seqs(HashMap::from([("q", "GCGTAC"), ("t", "ACGT")]));
    let cigar = Cigar::new(1, vec![Pair::new(2, 5)]);
    let mut rec = Record::new("q", "t", 1, 6, 3, 10, false, cigar);
    rec.target_circular = true;
    let (q, t) = rec.reconstruct(&seqs, &seqs).unwrap();
    assert_eq!(q, "G--CGTAC");
    assert_eq!(t, "GTACGTAC");
}

/// `ORIENT_C`: tile the forward unit over the span, then reverse-complement.
#[test]
fn orient_c_reverse_complements_the_tiled_span() {
    // Unit AAC, x = 2..8 on the forward unit: A C A A C A A. Revcomp: TTGTTGT.
    let seqs = Seqs(HashMap::from([("q", "TTGTTGT"), ("t", "AAC")]));
    let mut rec = Record::new("q", "t", 1, 7, 2, 8, true, Cigar::new(7, vec![]));
    rec.target_circular = true;
    let (q, t) = rec.reconstruct(&seqs, &seqs).unwrap();
    assert_eq!(q, "TTGTTGT");
    assert_eq!(t, "TTGTTGT");

    let bytes = encode_to_vec([&rec]).unwrap();
    let got = Reader::from_slice(&bytes).unwrap().records().next().unwrap().unwrap();
    assert!(got.target_circular && got.orient_c);
    assert_eq!(got, {
        let mut want = rec.clone();
        want.scoring_system = got.scoring_system.clone();
        want
    });
}

#[test]
fn target_start_past_the_target_length_is_rejected() {
    let seqs = Seqs(HashMap::from([("q", "ACGACG"), ("t", "ACG")]));
    let mut rec = Record::new("q", "t", 1, 6, 4, 9, false, Cigar::new(6, vec![]));
    rec.target_circular = true;
    assert!(matches!(
        rec.reconstruct(&seqs, &seqs),
        Err(Error::InvalidRecord(_))
    ));
}

#[test]
fn unknown_target_length_is_rejected() {
    let seqs = NoLengths(Seqs(HashMap::from([
        ("chr1", query_at(101, "CGACGTACAC")),
        ("(ACG)n", "ACG"),
    ])));
    assert!(matches!(
        worked_example().reconstruct(&seqs, &seqs),
        Err(Error::InvalidRecord(_))
    ));
}

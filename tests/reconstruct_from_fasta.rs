//! Reconstruct aligned rows from a BPAF file plus the FASTA files it references.
//!
//! This is the end-to-end path a consumer actually takes: BPAF stores no sequence
//! letters, so the rows only exist once the records' coordinates are used to slice
//! the original sequences. The fixtures were written by the Python codec
//! (see `tests/fixtures/make_fixtures.py`), so nothing here is checked against
//! letters this crate chose for itself.

use bpaf_format::*;
use std::collections::HashMap;

const PY_REFERENCE: &[u8] = include_bytes!("fixtures/python_reference.bpaf");
const QUERY_FA: &str = include_str!("fixtures/query.fa");
const TARGET_FA: &str = include_str!("fixtures/target.fa");

/// A whole-file FASTA, indexed by identifier.
struct Fasta(HashMap<String, Vec<u8>>);

impl Fasta {
    fn parse(text: &str) -> Fasta {
        let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
        let mut current: Option<String> = None;
        for line in text.lines() {
            let line = line.trim();
            if let Some(name) = line.strip_prefix('>') {
                current = Some(name.split_whitespace().next().unwrap_or(name).to_string());
                seqs.entry(current.clone().unwrap()).or_default();
            } else if let Some(name) = &current {
                seqs.get_mut(name)
                    .unwrap()
                    .extend_from_slice(line.as_bytes());
            }
        }
        Fasta(seqs)
    }

    fn len_of(&self, id: &str) -> usize {
        self.0[id].len()
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

impl SequenceSource for Fasta {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SpanMismatch(format!("no sequence named {id}")))?;
        // BPAF coordinates are 1-based, fully closed.
        let (lo, hi) = (start as usize - 1, end as usize);
        if hi > seq.len() {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} runs past the end of a {}bp sequence",
                seq.len()
            )));
        }
        let sub = &seq[lo..hi];
        let bytes: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        Ok(String::from_utf8(bytes).unwrap())
    }
}

fn fixtures() -> (Fasta, Fasta, Vec<Record>) {
    let q = Fasta::parse(QUERY_FA);
    let t = Fasta::parse(TARGET_FA);
    let recs: Vec<Record> = Reader::from_slice(PY_REFERENCE)
        .unwrap()
        .records()
        .collect::<Result<_>>()
        .unwrap();
    (q, t, recs)
}

#[test]
fn fasta_fixtures_parse() {
    let (q, t, recs) = fixtures();
    assert_eq!(q.len_of("chr1"), 200);
    assert_eq!(q.len_of("chr2"), 60);
    assert_eq!(t.len_of("AluY"), 5100);
    assert_eq!(t.len_of("L1HS"), 1000);
    assert_eq!(t.len_of("MIR"), 100);
    assert_eq!(recs.len(), 3);
}

/// Plus strand, gaps on both sides: `8M2I4M2D4M`.
#[test]
fn reconstructs_gapped_plus_strand_record() {
    let (q, t, recs) = fixtures();
    let r = &recs[0];
    assert_eq!(
        (r.query_id.as_str(), r.query_start, r.query_end),
        ("chr1", 101, 118)
    );
    assert_eq!(
        (r.target_id.as_str(), r.target_start, r.target_end),
        ("AluY", 5000, 5017)
    );
    assert!(!r.orient_c);

    let (aq, at) = r.reconstruct(&q, &t).unwrap();
    assert_eq!(aq, "ACGTACGT--ACGTACGTAC");
    assert_eq!(at, "ACGTACGTTTACGT--GTAC");

    // Rows are gapped equally, and the letters came from the coordinates named above.
    assert_eq!(aq.len(), at.len());
    assert_eq!(
        aq.replace('-', ""),
        q.get("chr1", 101, 118, Strand::Plus).unwrap()
    );
    assert_eq!(
        at.replace('-', ""),
        t.get("AluY", 5000, 5017, Strand::Plus).unwrap()
    );
}

/// `orient_c` record: the target row must be the reverse complement of `L1HS:900-929`.
#[test]
fn reconstructs_minus_strand_record() {
    let (q, t, recs) = fixtures();
    let r = &recs[1];
    assert!(r.orient_c);
    assert_eq!(r.target_strand(), Strand::Minus);

    let (aq, at) = r.reconstruct(&q, &t).unwrap();
    assert_eq!(aq, "ACGTACGTACGTACGTACGTACGTACGTAC");
    assert_eq!(at, "ACGTTTGGCCAATTGGCCAATTGGCCAAGT");

    // Reading the same span on the plus strand gives the reverse complement instead,
    // which is what makes this test sensitive to the strand handling.
    let plus = t.get("L1HS", 900, 929, Strand::Plus).unwrap();
    let revcomp: String = plus.bytes().rev().map(|b| complement(b) as char).collect();
    assert_eq!(revcomp, at);
    assert_ne!(plus, at);
}

/// Leading and trailing insertions, and a zero-length trailing match run: `2I4M2D2I`.
#[test]
fn reconstructs_record_with_terminal_indels() {
    let (q, t, recs) = fixtures();
    let r = &recs[2];
    assert_eq!(r.cigar.as_ref().unwrap().to_string(), "2I4M2D2I");

    let (aq, at) = r.reconstruct(&q, &t).unwrap();
    assert_eq!(aq, "--ACGTAC--");
    assert_eq!(at, "GGACGT--CC");
    assert_eq!(
        aq.replace('-', ""),
        q.get("chr1", 7, 12, Strand::Plus).unwrap()
    );
    assert_eq!(
        at.replace('-', ""),
        t.get("MIR", 40, 47, Strand::Plus).unwrap()
    );
}

/// Every record's CIGAR consumes exactly the letters its coordinates address.
#[test]
fn all_records_reconstruct_and_conserve_letters() {
    let (q, t, recs) = fixtures();
    for r in &recs {
        let (aq, at) = r.reconstruct(&q, &t).unwrap();
        assert_eq!(
            aq.len(),
            at.len(),
            "{} rows must be equal length",
            r.query_id
        );
        assert_eq!(aq.replace('-', "").len() as u64, r.query_len());
        assert_eq!(at.replace('-', "").len() as u64, r.target_len());

        // Round trip: rederiving the CIGAR from the rebuilt rows returns the original.
        assert_eq!(
            &Cigar::from_aligned(&aq, &at).unwrap(),
            r.cigar.as_ref().unwrap()
        );
    }
}

/// A record pointing off the end of its sequence must fail, not silently truncate.
#[test]
fn reconstruct_fails_when_coordinates_exceed_the_sequence() {
    let (q, t, _) = fixtures();
    // chr2 is 60bp; ask for 51-80.
    let r = Record::new("chr2", "MIR", 51, 80, 40, 69, false, Cigar::new(30, vec![]));
    assert!(matches!(r.reconstruct(&q, &t), Err(Error::SpanMismatch(_))));
}

/// Shifting a record by one base must break reconstruction rather than pass quietly,
/// which is what proves these fixtures pin the coordinate convention.
#[test]
fn off_by_one_coordinates_change_the_letters() {
    let (q, t, recs) = fixtures();
    let mut shifted = recs[0].clone();
    shifted.query_start += 1;
    shifted.query_end += 1;

    let (aq, _) = shifted.reconstruct(&q, &t).unwrap();
    assert_ne!(
        aq, "ACGTACGT--ACGTACGTAC",
        "1-based fully-closed slicing is not being honoured"
    );
}

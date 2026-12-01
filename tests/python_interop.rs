//! Interoperability with the Python codec in RMSK-Proto (`telib/formats/bpaf.py`).
//!
//! The fixtures in `tests/fixtures/` were produced by that codec. Each test both
//! decodes a Python-written file and re-encodes it, asserting the bytes come back
//! identical — so a change to either side's encoder is caught here.

use bpaf_format::*;

const PY_REFERENCE: &[u8] = include_bytes!("fixtures/python_reference.bpaf");
const PY_EMPTY: &[u8] = include_bytes!("fixtures/python_empty.bpaf");

#[test]
fn decodes_python_written_file() {
    let reader = Reader::from_slice(PY_REFERENCE).unwrap();
    assert_eq!(reader.version(), 0);
    assert_eq!(reader.count_records().unwrap(), 3);
    assert_eq!(reader.tables().qids, vec!["chr1", "chr2"]);
    assert_eq!(reader.tables().tids, vec!["AluY", "L1HS", "MIR"]);
    assert_eq!(
        reader.tables().mats,
        vec!["20p43g.matrix", UNKNOWN_SCORING_SYSTEM]
    );

    let recs: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();

    let a = &recs[0];
    assert_eq!(a.query_id, "chr1");
    assert_eq!(a.target_id, "AluY");
    assert_eq!((a.query_start, a.query_end), (101, 118));
    assert_eq!((a.target_start, a.target_end), (5000, 5017));
    assert!(!a.orient_c);
    assert_eq!(a.score, Some(2345.5));
    assert_eq!(a.evalue, Some(1e-40));
    assert_eq!(a.div_pm, Some(1234));
    assert_eq!(a.bit_score, Some(88.25));
    assert_eq!(a.scoring_system.as_deref(), Some("20p43g.matrix"));
    assert_eq!(a.cigar.as_ref().unwrap().to_string(), "8M2I4M2D4M");

    let b = &recs[1];
    assert_eq!(b.target_id, "L1HS");
    assert!(b.orient_c);
    assert_eq!(b.target_strand(), Strand::Minus);
    assert_eq!(b.score, None);
    assert_eq!(b.evalue, None);
    assert_eq!(b.div_pm, None);
    assert_eq!(b.bit_score, None);
    assert_eq!(b.scoring_system.as_deref(), Some(UNKNOWN_SCORING_SYSTEM));
    assert_eq!(b.cigar.as_ref().unwrap().to_string(), "30M");

    let c = &recs[2];
    assert_eq!(c.target_id, "MIR");
    assert_eq!(c.score, Some(-12.0));
    // Leading insertion, trailing insertion with a zero-length match run.
    assert_eq!(c.cigar.as_ref().unwrap().to_string(), "2I4M2D2I");
    assert_eq!(c.cigar.as_ref().unwrap().match0, 0);
}

#[test]
fn reencodes_python_file_byte_for_byte() {
    let reader = Reader::from_slice(PY_REFERENCE).unwrap();
    let recs: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();
    assert_eq!(encode_to_vec(&recs).unwrap(), PY_REFERENCE);
}

#[test]
fn python_empty_file_matches_ours() {
    let no_records: [Record; 0] = [];
    assert_eq!(encode_to_vec(&no_records).unwrap(), PY_EMPTY);

    let reader = Reader::from_slice(PY_EMPTY).unwrap();
    assert_eq!(reader.count_records().unwrap(), 0);
}

#[test]
fn python_reference_cigars_reconstruct() {
    let reader = Reader::from_slice(PY_REFERENCE).unwrap();
    let recs: Vec<Record> = reader.records().collect::<Result<_>>().unwrap();
    for r in &recs {
        r.validate_spans()
            .expect("cigar spans agree with coordinates");
    }
    let c = recs[2].cigar.as_ref().unwrap();
    let (q, t) = c.rebuild_aligned("ACGTAC", "GGACGTCC").unwrap();
    assert_eq!(q, "--ACGTAC--");
    assert_eq!(t, "GGACGT--CC");
}

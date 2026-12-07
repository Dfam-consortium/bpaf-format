//! `EXT_SEQUENCES` (spec §6.2): files that carry their own sequence letters.

use std::collections::HashMap;

use bpaf_format::{
    complement, Cigar, Error, Reader, Record, Result, SequenceSource, Strand, Writer,
    EXT_SEQUENCES,
};

const GENOME: &[u8] = b"ttacgACGTNNNNACGTACGGTACCAGTRYacgtACGTTTGACCA";
const FAMILY: &[u8] = b"ACGTACGTACCAGTACGTTTGA";
const UNIT: &[u8] = b"ACG";

/// Sequences held outside the file, for comparison.
struct External(HashMap<&'static str, &'static [u8]>);

impl SequenceSource for External {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SpanMismatch(format!("no sequence named {id}")))?;
        let sub = &seq[start as usize - 1..end as usize];
        let bytes: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        Ok(String::from_utf8(bytes).unwrap())
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        Ok(self.0.get(id).map(|s| s.len() as u64))
    }
}

fn external() -> (External, External) {
    (
        External(HashMap::from([("chrT", GENOME)])),
        External(HashMap::from([("FamA", FAMILY), ("(ACG)n", UNIT)])),
    )
}

/// Three records: forward, reverse strand, and a tandem repeat on a circular target.
fn records() -> Vec<Record> {
    let forward = Record::new(
        "chrT",
        "FamA",
        6,
        21,
        1,
        12,
        false,
        Cigar::from_aligned("ACGTNNNNACGTACGG", "ACGT----ACGTACGT").unwrap(),
    );
    let reverse = Record::new(
        "chrT",
        "FamA",
        35,
        42,
        15,
        22,
        true,
        Cigar::from_aligned("ACGTTTGA", "TCAAACGT").unwrap(),
    );
    let mut tandem = Record::new(
        "chrT",
        "(ACG)n",
        4,
        9,
        2,
        7,
        false,
        Cigar::from_aligned("cgACGT", "CGACGA").unwrap(),
    );
    tandem.target_circular = true;
    vec![forward, reverse, tandem]
}

fn file_with(query: bool, targets: bool) -> Vec<u8> {
    let mut w = Writer::with_sequences(Vec::new()).unwrap();
    w.write_records(&records()).unwrap();
    if query {
        w.add_query_sequence("chrT", GENOME).unwrap();
    }
    if targets {
        w.add_target_sequence("FamA", FAMILY).unwrap();
        w.add_target_sequence("(ACG)n", UNIT).unwrap();
    }
    w.finish().unwrap()
}

#[test]
fn a_file_with_both_tables_reconstructs_on_its_own() {
    let bytes = file_with(true, true);
    let r = Reader::from_slice(&bytes).unwrap();
    assert_eq!(r.extensions(), EXT_SEQUENCES);
    assert!(r.has_sequences());
    assert!(!r.has_unknown_extensions());

    let (q, t) = (r.query_sequences().unwrap(), r.target_sequences().unwrap());
    assert_eq!(q.len(), 1);
    assert_eq!(t.len(), 2);
    assert_eq!(q.entry("chrT").unwrap().decode(), GENOME);
    assert_eq!(t.entry("FamA").unwrap().decode(), FAMILY);

    let (xq, xt) = external();
    let decoded: Vec<Record> = r.records().collect::<Result<_>>().unwrap();
    assert_eq!(decoded.len(), 3);
    for rec in &decoded {
        let embedded = rec.reconstruct(&q, &t).unwrap();
        let from_outside = rec.reconstruct(&xq, &xt).unwrap();
        assert_eq!(embedded, from_outside, "{}", rec.target_id);
    }
    // The tandem record tiles the embedded unit; its period is in the file.
    assert_eq!(t.sequence_len("(ACG)n").unwrap(), Some(3));
    assert_eq!(
        decoded[2].reconstruct(&q, &t).unwrap(),
        ("cgACGT".to_string(), "CGACGA".to_string())
    );
}

#[test]
fn library_embedded_genome_not_stored() {
    let bytes = file_with(false, true);
    let r = Reader::from_slice(&bytes).unwrap();
    let q = r.query_sequences().unwrap();
    let t = r.target_sequences().unwrap();
    assert!(q.is_empty());
    assert_eq!(t.len(), 2);

    let rec = r.records().next().unwrap().unwrap();
    // No genome in the file and no fallback: a clear error.
    assert!(matches!(
        rec.reconstruct(&q, &t),
        Err(Error::SequenceNotStored { id }) if id == "chrT"
    ));
    // With the genome from outside it works.
    let (xq, xt) = external();
    let q = q.or(&xq);
    assert_eq!(
        rec.reconstruct(&q, &t).unwrap(),
        rec.reconstruct(&xq, &xt).unwrap()
    );
    assert_eq!(q.sequence_len("chrT").unwrap(), Some(GENOME.len() as u64));
}

#[test]
fn records_are_the_same_with_and_without_the_tables() {
    let plain = bpaf_format::encode_to_vec(&records()).unwrap();
    let with = file_with(true, true);
    let a: Vec<Record> = Reader::from_slice(&plain)
        .unwrap()
        .records()
        .collect::<Result<_>>()
        .unwrap();
    let b: Vec<Record> = Reader::from_slice(&with)
        .unwrap()
        .records()
        .collect::<Result<_>>()
        .unwrap();
    assert_eq!(a, b);
    assert!(!Reader::from_slice(&plain).unwrap().has_sequences());
    // The record stream is byte-identical; only the header bit and the tail differ.
    let records_end = plain.len() - 13 - tables_len(&plain);
    assert_eq!(plain[7..records_end], with[7..records_end]);
    assert_eq!(plain[6], 0);
    assert_eq!(with[6], EXT_SEQUENCES);
}

fn tables_len(file: &[u8]) -> usize {
    let off = file.len() - 13;
    let start = u64::from_le_bytes(file[off..off + 8].try_into().unwrap()) as usize;
    off - start
}

#[test]
fn an_empty_file_with_the_extension_has_two_empty_tables() {
    let bytes = Writer::with_sequences(Vec::new()).unwrap().finish().unwrap();
    // 7 header + 3 string-table counts + 2 sequence-table counts + 13 footer.
    assert_eq!(bytes.len(), 25);
    let r = Reader::from_slice(&bytes).unwrap();
    assert!(r.has_sequences());
    assert!(r.query_sequences().unwrap().is_empty());
}

#[test]
fn a_sequence_may_be_given_before_its_id_is_used() {
    let mut w = Writer::with_sequences(Vec::new()).unwrap();
    w.add_target_sequence("FamA", FAMILY).unwrap();
    w.add_target_sequence("Unused", b"ACGTN").unwrap();
    w.write_records(&records()[..1]).unwrap();
    let bytes = w.finish().unwrap();
    let r = Reader::from_slice(&bytes).unwrap();
    assert_eq!(r.tables().tids, ["FamA", "Unused"]);
    let t = r.target_sequences().unwrap();
    assert_eq!(t.entry("Unused").unwrap().decode(), b"ACGTN");
}

#[test]
fn writer_refuses_what_it_cannot_store() {
    // Not created with sequences.
    let mut w = Writer::new(Vec::new()).unwrap();
    assert!(matches!(
        w.add_target_sequence("FamA", FAMILY),
        Err(Error::SequenceNotAccepted(_))
    ));
    let mut w = Writer::with_sequences(Vec::new()).unwrap();
    // A letter outside the table is rejected, not replaced.
    assert!(matches!(
        w.add_target_sequence("rna", b"ACGU"),
        Err(Error::InvalidSequence(_))
    ));
    w.add_target_sequence("FamA", FAMILY).unwrap();
    assert!(matches!(
        w.add_target_sequence("FamA", FAMILY),
        Err(Error::SequenceNotAccepted(_))
    ));
}

#[test]
fn reader_rejects_inconsistent_sequence_tables() {
    let good = file_with(false, true);
    let off = good.len() - 13;
    let tables_start = u64::from_le_bytes(good[off..off + 8].try_into().unwrap()) as usize;

    // The bit is set but the tables are missing: a file written without them.
    let mut plain = bpaf_format::encode_to_vec(&records()).unwrap();
    plain[6] = EXT_SEQUENCES;
    assert!(Reader::from_slice(&plain).is_err());

    // qseqs count (one byte, value 1) changed to 2.
    let mut b = good.clone();
    let qseqs_count_at = {
        // Skip the three string tables.
        let mut p = tables_start;
        for _ in 0..3 {
            let count = b[p] as usize;
            p += 1;
            for _ in 0..count {
                p += 1 + b[p] as usize;
            }
        }
        p
    };
    assert_eq!(b[qseqs_count_at], 1);
    b[qseqs_count_at] = 2;
    assert!(matches!(
        Reader::from_slice(&b),
        Err(Error::BadSequenceTable { table: "qseqs", .. })
    ));

    // A corrupt entry is reported when the sequences are asked for, with its id.
    let mut b = good.clone();
    let first_tseq = qseqs_count_at + 2 /* qseqs: count, byte_len 0 */ + 1 /* tseqs count */ + 1;
    b[first_tseq] = 0xff; // runCount
    let r = Reader::from_slice(&b).unwrap();
    assert_eq!(r.records().count(), 3);
    match r.target_sequences() {
        Err(Error::InvalidSequence(m)) => assert!(m.starts_with("FamA"), "{m}"),
        other => panic!("expected InvalidSequence, got {:?}", other.map(|_| ())),
    }
}

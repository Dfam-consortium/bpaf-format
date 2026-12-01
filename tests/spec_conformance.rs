//! Byte-level conformance with docs/bpaf-format-v0.md.

use bpaf_format::*;

/// Spec §9: the smallest valid file, 23 bytes.
#[test]
fn minimal_empty_file_bytes() {
    let no_records: [Record; 0] = [];
    let bytes = encode_to_vec(&no_records).unwrap();

    #[rustfmt::skip]
    let expected: Vec<u8> = vec![
        b'B', b'P', b'A', b'F', 0x01,   // header MAGIC
        0x00,                           // version
        0x00,                           // extensions
        0x00,                           // qids count = 0
        0x00,                           // tids count = 0
        0x00,                           // mats count = 0
        0x07, 0, 0, 0, 0, 0, 0, 0,      // tables_start = 7
        b'B', b'P', b'A', b'F', 0x01,   // footer MAGIC
    ];
    assert_eq!(bytes.len(), 23);
    assert_eq!(bytes, expected);

    let r = Reader::from_slice(&bytes).unwrap();
    assert_eq!(r.version(), 0);
    assert_eq!(r.extensions(), 0);
    assert_eq!(r.count_records().unwrap(), 0);
    assert_eq!(r.records().count(), 0);
    assert!(r.tables().qids.is_empty());
}

/// Spec §4: field order, flag order, and optional-field encodings.
#[test]
fn single_record_byte_layout() {
    let cigar = Cigar::new(5, vec![Pair::new(2, 5), Pair::new(-3, 2)]);
    let mut rec = Record::new("q", "t", 1, 15, 10, 23, true, cigar);
    rec.scoring_system = Some("m".into());
    rec.score = Some(1.0f32);
    rec.evalue = Some(0.5f64);
    rec.div_pm = Some(0x0102);
    rec.bit_score = Some(2.0f32);

    let bytes = encode_to_vec([&rec]).unwrap();

    let mut body: Vec<u8> = vec![
        0x00,                             // qidx
        0x00,                             // tidx
        0x01,                             // q_start = 1
        0x0F,                             // q_len = 15
        0x0A,                             // t_start = 10
        0x0E,                             // t_len = 14
        0x00,                             // midx
        0x01 | 0x02 | 0x04 | 0x08 | 0x10, // flags
    ];
    body.extend_from_slice(&1.0f32.to_le_bytes());
    body.extend_from_slice(&0.5f64.to_le_bytes());
    body.extend_from_slice(&0x0102u16.to_le_bytes());
    body.extend_from_slice(&2.0f32.to_le_bytes());
    // cigar: npairs=2, match0=5, (zigzag(+2)=4, 5), (zigzag(-3)=5, 2)
    body.extend_from_slice(&[0x02, 0x05, 0x04, 0x05, 0x05, 0x02]);

    let mut expected: Vec<u8> = b"BPAF\x01\x00\x00".to_vec();
    expected.push(body.len() as u8); // uleb reclen (< 0x80)
    expected.extend_from_slice(&body);

    let tables_start = expected.len() as u64;
    expected.extend_from_slice(&[0x01, 0x01, b'q']); // qids
    expected.extend_from_slice(&[0x01, 0x01, b't']); // tids
    expected.extend_from_slice(&[0x01, 0x01, b'm']); // mats
    expected.extend_from_slice(&tables_start.to_le_bytes());
    expected.extend_from_slice(MAGIC);

    assert_eq!(bytes, expected);
}

/// Spec §5.2 worked example.
#[test]
fn cigar_example_5_2() {
    let c = Cigar::new(5, vec![Pair::new(2, 5), Pair::new(-3, 2)]);
    assert_eq!(c.to_cigar_string(Reference::Query), "5M2I5M3D2M");
    assert_eq!(c.ungapped_span_lengths(), (15, 14));

    let (q, t) = c
        .rebuild_aligned("XXXXXYYYYYZZZVV", "XXXXXGGYYYYYVV")
        .unwrap();
    assert_eq!(q, "XXXXX--YYYYYZZZVV");
    assert_eq!(t, "XXXXXGGYYYYY---VV");
    assert_eq!(Cigar::from_aligned(&q, &t).unwrap(), c);
}

#[test]
fn target_coords_stored_ascending_with_orient_flag() {
    let cigar = Cigar::new(10, vec![]);
    // Caller hands us a descending target interval.
    let rec = Record::new("q", "t", 1, 10, 200, 191, true, cigar);
    assert_eq!((rec.target_start, rec.target_end), (191, 200));

    let bytes = encode_to_vec([&rec]).unwrap();
    let r = Reader::from_slice(&bytes).unwrap();
    let got = r.records().next().unwrap().unwrap();
    assert_eq!(got.target_start, 191);
    assert_eq!(got.target_end, 200);
    assert!(got.orient_c);
    assert_eq!(got.target_strand(), Strand::Minus);
}

#[test]
fn absent_optional_fields_write_no_bytes() {
    let bare = Record::new("q", "t", 1, 10, 1, 10, false, Cigar::new(10, vec![]));
    let mut with_score = bare.clone();
    with_score.score = Some(1.0);

    let a = encode_to_vec([&bare]).unwrap();
    let b = encode_to_vec([&with_score]).unwrap();
    assert_eq!(b.len() - a.len(), 4, "only the f32 score should be added");
}

#[test]
fn interning_dedupes_ids() {
    let recs: Vec<Record> = (0..5)
        .map(|i| {
            Record::new(
                "q",
                "t",
                1 + i,
                10 + i,
                1,
                10,
                false,
                Cigar::new(10, vec![]),
            )
        })
        .collect();
    let bytes = encode_to_vec(&recs).unwrap();
    let r = Reader::from_slice(&bytes).unwrap();
    assert_eq!(r.tables().qids, vec!["q"]);
    assert_eq!(r.tables().tids, vec!["t"]);
    assert_eq!(r.tables().mats, vec![UNKNOWN_SCORING_SYSTEM]);
    assert_eq!(r.count_records().unwrap(), 5);
}

// ---- rejection cases (spec §7.1, §8) ----

fn valid_file() -> Vec<u8> {
    let rec = Record::new("q", "t", 1, 10, 1, 10, false, Cigar::new(10, vec![]));
    encode_to_vec([&rec]).unwrap()
}

#[test]
fn rejects_bad_leading_magic() {
    let mut b = valid_file();
    b[0] = b'X';
    assert!(matches!(Reader::from_slice(&b), Err(Error::BadMagic)));
}

#[test]
fn rejects_bad_trailing_magic() {
    let mut b = valid_file();
    let n = b.len();
    b[n - 1] = 0x00;
    assert!(matches!(Reader::from_slice(&b), Err(Error::BadMagic)));
}

#[test]
fn rejects_unknown_version() {
    let mut b = valid_file();
    b[5] = 1;
    assert!(matches!(
        Reader::from_slice(&b),
        Err(Error::UnsupportedVersion { found: 1, .. })
    ));
}

#[test]
fn tolerates_unknown_extension_bits() {
    let mut b = valid_file();
    b[6] = 0x80;
    let r = Reader::from_slice(&b).unwrap();
    assert!(r.has_unknown_extensions());
    assert_eq!(r.records().count(), 1);
}

#[test]
fn rejects_out_of_bounds_tables_start() {
    let mut b = valid_file();
    let n = b.len();
    b[n - 13..n - 5].copy_from_slice(&9999u64.to_le_bytes());
    assert!(matches!(
        Reader::from_slice(&b),
        Err(Error::BadTablesStart { .. })
    ));

    let mut b = valid_file();
    let n = b.len();
    b[n - 13..n - 5].copy_from_slice(&3u64.to_le_bytes()); // < HEADER_LEN
    assert!(matches!(
        Reader::from_slice(&b),
        Err(Error::BadTablesStart { .. })
    ));
}

#[test]
fn rejects_short_file() {
    assert!(matches!(
        Reader::from_slice(b"BPAF\x01"),
        Err(Error::TooShort { .. })
    ));
    assert!(matches!(
        Reader::from_slice(b""),
        Err(Error::TooShort { .. })
    ));
}

#[test]
fn rejects_reserved_flag_bits() {
    let b = valid_file();
    // Record body starts at 8 (7 header + 1 reclen); flags is the 8th body byte.
    let flags_off = 8 + 7;
    for bit in [0x40u8, 0x80] {
        let mut b2 = b.clone();
        b2[flags_off] |= bit;
        let r = Reader::from_slice(&b2).unwrap();
        assert!(matches!(
            r.records().next().unwrap(),
            Err(Error::ReservedFlagBits { .. })
        ));
    }
}

#[test]
fn rejects_id_index_past_table_end() {
    let mut b = valid_file();
    b[8] = 5; // qidx = 5, qids has 1 entry
    let r = Reader::from_slice(&b).unwrap();
    assert!(matches!(
        r.records().next().unwrap(),
        Err(Error::IndexOutOfRange { table: "qids", .. })
    ));
}

#[test]
fn unknown_matrix_index_falls_back() {
    let mut b = valid_file();
    b[8 + 6] = 9; // midx = 9, mats has 1 entry
    let r = Reader::from_slice(&b).unwrap();
    let rec = r.records().next().unwrap().unwrap();
    assert_eq!(rec.scoring_system.as_deref(), Some(UNKNOWN_SCORING_SYSTEM));
}

#[test]
fn iterator_stops_after_first_error() {
    let mut b = valid_file();
    b[8] = 5; // corrupt qidx
    let r = Reader::from_slice(&b).unwrap();
    let items: Vec<_> = r.records().collect();
    assert_eq!(items.len(), 1);
    assert!(items[0].is_err());
}

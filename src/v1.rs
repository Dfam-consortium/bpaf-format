//! Experimental BPAF version 1: a build-once, read-many layout.
//!
//! This module is a trial of changes discussed for the next format version.
//! Nothing here is specified yet and the layout may change.
//!
//! What differs from version 0:
//!
//! * Records are grouped into **blocks**. A block is compressed as a whole
//!   (zstd) or stored as is, and a block index in the tail gives the offset,
//!   record count and first position of each, so a record can be reached by
//!   number without reading the blocks before it. Inside a block the records
//!   are rows, laid out as in version 0.
//! * There is **one table per side** for sequences. An entry holds the name
//!   and, optionally, the alphabet, length, MD5 of the letters, whether the
//!   sequence is circular, and the letters themselves.
//! * A sequence may be **protein**. A record between a nucleotide sequence
//!   and a protein keeps its coordinates in each sequence's own units and
//!   writes its gap list in nucleotide equivalents (see [`crate::translate`]).
//! * Each of the four leading fields of a record (`qidx`, `q_start`, `tidx`,
//!   `t_start`) may be stored as a signed difference from the record before it
//!   in the block. The writer chooses per block and per field, whichever takes
//!   fewer bytes, and says so in the block's `delta` byte (see [`delta`]).
//! * `flags` is a varint, a whole-number score is stored as a varint, and
//!   "circular" belongs to the target sequence, not to the record.
//!
//! ```text
//! block   := codec:u8 , delta:u8 , uleb(n_records) , uleb(raw_len) , uleb(stored_len) ,
//!            bytes[stored_len]
//! raw     := ( uleb(reclen) , body[reclen] ){n_records}
//! body    := qidx q_start tidx t_start q_len t_len midx flags [score] [evalue] [div] [bits] gaplist
//! file    := MAGIC version=1 reserved=0 , block* , letters* , tail , tail_start:u64 , MAGIC
//! block   := codec:u8 , delta:u8 , uleb(n_records) , uleb(raw_len) , uleb(stored_len) ,
//!            bytes[stored_len] , crc32:u32
//! raw     := ( uleb(reclen) , body[reclen] ){n_records}
//! body    := qidx q_start tidx t_start q_len t_len midx flags
//!            [score] [evalue] [div] [bits] [tags] gaplist
//! tags    := uleb(count) , ( uleb(tag_number) , value ){count}
//!            value: ZigZag varint, float32, or string, by the tag's type
//! letters := whole | uleb(n) , ( uleb(gap) , uleb(len) ){n} , whole
//!            (the second form, for a sequence marked partial, holds only
//!            some stretches: each starts `gap` letters after the previous
//!            one ends, and `whole` holds their letters end to end)
//! tail    := codec:u8 , uleb(raw_len) , uleb(stored_len) , bytes[stored_len] , crc32:u32
//! (raw)   := strings(mats) , seqtable(queries) , seqtable(targets) , index ,
//!            tagdict , origin , meta , sections
//! seqtable:= uleb(count) , ( string(name) , uleb(kind) , [uleb(length)] , [md5:16] ,
//!                            [uleb(letters_offset) , uleb(byte_len)] ){count}
//! index   := sort:u8 , uleb(count) , ( uleb(offset) , uleb(n_records) ,
//!            [ uleb(first_idx) , uleb(first_start) , uleb(last_idx) , uleb(reach) ] ){count}
//!            sort: 0 unsorted, 1 by query then query start, 2 by target then
//!            target start; the bracketed fields are present unless 0 and
//!            describe the sorted side
//! tagdict := uleb(count) , ( string(name) , type:u8 ){count}   type: 0 int, 1 float, 2 text
//! origin  := bits:u8 , [string(query_file)] , [string(target_file)] ,
//!            [ uleb(matched) , uleb(masked) , uleb(differed) , uleb(no_sequence) ]
//!            bits: 1 query file name, 2 target file name, 4 row check
//! meta    := uleb(count) , ( string(key) , string(value) ){count}
//! sections:= uleb(count) , ( uleb(id) , uleb(len) , bytes[len] ){count}
//!            later additions to the tail; a reader skips an id it does not know
//!
//! Each crc32 (IEEE, as in gzip) covers its block or tail from the codec
//! byte to the last stored byte. Stored letters carry no checksum or
//! digest: a digest ties a name to a sequence held elsewhere, and a
//! sequence stored in the file needs no such tie.
//! ```

use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::rc::Rc;

use crate::cigar::Cigar;
use crate::crc32::crc32;
use crate::error::{Error, Result};
use crate::md5::sequence_md5;
use crate::record::{Record, SequenceSource, Strand, TagValue, UNKNOWN_SCORING_SYSTEM};
use crate::seq::{complement, encode_sequence, SeqAt, SeqEntry};
use crate::source::Source;
use crate::translate::{reconstruct_translated, PairKind, RowUnit};
use crate::varint::{put_uleb, zigzag, Cursor};
use crate::{FOOTER_LEN, HEADER_LEN, MAGIC};

/// The `version` byte of the files this module reads and writes.
pub const VERSION: u8 = 1;

/// Records per block unless [`Options::block_records`] says otherwise.
pub const DEFAULT_BLOCK_RECORDS: u32 = 4096;

const CODEC_NONE: u8 = 0;
const CODEC_ZSTD: u8 = 1;
/// A block larger than this when decompressed is refused.
const MAX_BLOCK_BYTES: u64 = 1 << 30;

/// Record `flags` bits. Bits 0 to 4 mean what they do in version 0.
pub mod flags {
    pub const ORIENT_C: u64 = 0x01;
    pub const HAS_SCORE: u64 = 0x02;
    pub const HAS_EVAL: u64 = 0x04;
    pub const HAS_DIV: u64 = 0x08;
    pub const HAS_BITSCORE: u64 = 0x10;
    /// With `HAS_SCORE`: the score is a ZigZag varint, not a `float32`.
    pub const SCORE_INT: u64 = 0x20;
    /// Tags follow the fixed fields.
    pub const HAS_TAGS: u64 = 0x40;
    pub const KNOWN: u64 = 0x7f;
}

/// Bits of a block's `delta` byte: which leading fields are differences.
///
/// An index is a difference from the previous record's index. A start is a
/// difference from the previous record's start when that record is on the
/// same sequence, and from 0 otherwise. All four begin at 0 in every block.
pub mod delta {
    pub const QIDX: u8 = 0x01;
    pub const Q_START: u8 = 0x02;
    pub const TIDX: u8 = 0x04;
    pub const T_START: u8 = 0x08;
    pub const KNOWN: u8 = 0x0f;
}

/// The four leading fields of the previous record in a block.
#[derive(Default, Clone, Copy)]
struct Lead {
    qidx: u64,
    q_start: u64,
    tidx: u64,
    t_start: u64,
}

impl Lead {
    /// What each field of `next` is measured from, in body order.
    fn bases(&self, next_qidx: u64, next_tidx: u64) -> [u64; 4] {
        [
            self.qidx,
            if next_qidx == self.qidx { self.q_start } else { 0 },
            self.tidx,
            if next_tidx == self.tidx { self.t_start } else { 0 },
        ]
    }
}

fn uleb_len(x: u64) -> u64 {
    (64 - (x | 1).leading_zeros() as u64).div_ceil(7)
}

mod kind {
    pub const ALPHABET: u64 = 0x03;
    pub const CIRCULAR: u64 = 0x04;
    pub const HAS_LENGTH: u64 = 0x08;
    pub const HAS_MD5: u64 = 0x10;
    pub const HAS_LETTERS: u64 = 0x20;
    /// The stored letters cover only some stretches of the sequence.
    pub const PARTIAL: u64 = 0x40;
    /// The length was stated by the alignment's source, not counted from letters.
    pub const LENGTH_STATED: u64 = 0x80;
    pub const KNOWN: u64 = 0xff;
}

/// Names fixed by the tandem repeat convention (spec appendix A).
pub mod tandem {
    /// Integer tag shared by the parts of one split repeat.
    pub const TAG_CALL: &str = "call";
    /// Text tag on records whose unit is not a consensus.
    pub const TAG_UNIT_SOURCE: &str = "unit_source";
    /// `unit_source` value: the unit is one copy of the repeat.
    pub const UNIT_SOURCE_COPY: &str = "copy";
}

/// Metadata keys suggested by the spec (§8.6).
pub mod meta_key {
    /// Name and version of the program that wrote the file.
    pub const PROGRAM: &str = "program";
    /// The program's command line.
    pub const COMMAND: &str = "command";
    /// What the records' divergence field measures, for example `kimura`.
    pub const DIVERGENCE: &str = "divergence";
}

/// How the writer stores each block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    /// Blocks are stored as they are.
    None,
    /// Blocks are compressed with zstd at this level (1 to 22). The default
    /// implementation treats levels above 12 as 12; the `zstd-c` feature
    /// uses the C library, which has them all.
    Zstd(i32),
}

/// The kind of letters a sequence holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Alphabet {
    #[default]
    Unknown,
    Nucleotide,
    Protein,
}

impl Alphabet {
    fn code(self) -> u8 {
        match self {
            Alphabet::Unknown => 0,
            Alphabet::Nucleotide => 1,
            Alphabet::Protein => 2,
        }
    }

    fn from_code(c: u8) -> Result<Alphabet> {
        match c {
            0 => Ok(Alphabet::Unknown),
            1 => Ok(Alphabet::Nucleotide),
            2 => Ok(Alphabet::Protein),
            _ => Err(Error::InvalidSequence(format!("unknown alphabet code {c}"))),
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Alphabet::Unknown => "unknown",
            Alphabet::Nucleotide => "nucleotide",
            Alphabet::Protein => "protein",
        }
    }
}

/// The alignment kind for a query and target alphabet.
pub fn pair_kind(query: Alphabet, target: Alphabet) -> PairKind {
    match (query, target) {
        (Alphabet::Nucleotide, Alphabet::Protein) => PairKind::NucleotideProtein,
        (Alphabet::Protein, Alphabet::Nucleotide) => PairKind::ProteinNucleotide,
        _ => PairKind::Same,
    }
}

/// The rules of spec §5.5 that a record's two alphabets must satisfy.
fn check_pair(query: Alphabet, target: Alphabet, orient_c: bool) -> Result<()> {
    match (query, target) {
        (Alphabet::Protein, Alphabet::Unknown) | (Alphabet::Unknown, Alphabet::Protein) => {
            Err(Error::InvalidRecord(
                "a protein is aligned to a sequence of unknown alphabet".into(),
            ))
        }
        (Alphabet::Protein, Alphabet::Protein) if orient_c => Err(Error::InvalidRecord(
            "ORIENT_C is set on a record between two proteins".into(),
        )),
        _ => Ok(()),
    }
}

/// What a file records about one query or target sequence.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SeqInfo {
    pub name: String,
    pub alphabet: Alphabet,
    /// Coordinates on this sequence wrap around its end (a tandem repeat unit,
    /// a plasmid). Only meaningful for a target.
    pub circular: bool,
    /// Length in letters: bases for a nucleotide sequence, residues for a protein.
    pub length: Option<u64>,
    /// MD5 of the letters in upper case (SAM's `M5`).
    pub md5: Option<[u8; 16]>,
    /// The letters are stored in the file.
    pub has_letters: bool,
    /// The stored letters cover only some stretches of the sequence (those
    /// seen in alignments), not the whole of it.
    pub partial: bool,
    /// The length was stated by the source of the alignments. When unset, a
    /// length was counted from the sequence's letters.
    pub length_stated: bool,
}

/// The order of a file's records, which a reader needs to find a region.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SortOrder {
    #[default]
    Unsorted,
    /// By query sequence (in sequence-table order), then query start.
    Query,
    /// By target sequence (in sequence-table order), then target start.
    Target,
}

impl SortOrder {
    pub fn name(self) -> &'static str {
        match self {
            SortOrder::Unsorted => "unsorted",
            SortOrder::Query => "query",
            SortOrder::Target => "target",
        }
    }
}

/// The outcome of rebuilding each alignment from the original sequences and
/// comparing it with the rows the source showed, when the file was built.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct RowCheck {
    /// Alignments whose rebuilt rows equal the source's.
    pub matched: u64,
    /// Alignments that differ only where the source shows a masked letter.
    pub masked: u64,
    pub differed: u64,
    /// Alignments not compared because a sequence was not supplied.
    pub no_sequence: u64,
}

const TAG_INT: u8 = 0;
const TAG_FLOAT: u8 = 1;
const TAG_TEXT: u8 = 2;

fn tag_type(v: &TagValue) -> u8 {
    match v {
        TagValue::Int(_) => TAG_INT,
        TagValue::Float(_) => TAG_FLOAT,
        TagValue::Text(_) => TAG_TEXT,
    }
}

/// Writer settings.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub compression: Compression,
    pub block_records: u32,
    /// Check each record's gap list against its coordinates before writing.
    pub check_spans: bool,
    /// Let the writer store leading fields as differences where that is smaller.
    pub delta: bool,
    /// Refuse the first record that is out of this order. With `None` the
    /// writer accepts any order and records whichever order it finds.
    pub require_sort: Option<SortOrder>,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            compression: if cfg!(feature = "zstd") {
                Compression::Zstd(3)
            } else {
                Compression::None
            },
            block_records: DEFAULT_BLOCK_RECORDS,
            check_spans: true,
            delta: true,
            require_sort: None,
        }
    }
}

struct Entry {
    info: SeqInfo,
    /// The whole sequence, encoded.
    letters: Option<Vec<u8>>,
    /// Stretches of the sequence: 0-based start and letters, in order, with
    /// none overlapping or touching. Encoded when the file is finished.
    fragments: Vec<(u64, Vec<u8>)>,
    used: bool,
    /// The largest record end and the largest record start on this sequence.
    max_end: u64,
    max_start: u64,
}

impl Entry {
    /// Check a length against what is already known to lie on the sequence.
    fn fits(&self, length: u64) -> Result<()> {
        let refuse = |what: &str, at: u64| {
            Err(Error::SequenceNotAccepted(format!(
                "{}: {what} {at}, past the sequence's length of {length}",
                self.info.name
            )))
        };
        if let Some((at, l)) = self.fragments.last() {
            if at + l.len() as u64 > length {
                return refuse("a stored stretch ends at", at + l.len() as u64);
            }
        }
        if self.info.circular {
            if self.max_start > length {
                return refuse("a record starts at", self.max_start);
            }
        } else if self.max_end > length {
            return refuse("a record ends at", self.max_end);
        }
        Ok(())
    }
}

/// Whether `letters` can be stored for a sequence of this alphabet.
fn check_letters(name: &str, alphabet: Alphabet, letters: &[u8]) -> Result<()> {
    let ok = |b: &u8| match alphabet {
        Alphabet::Nucleotide => b"ACGTBDHKMNRSVWXY".contains(&b.to_ascii_uppercase()),
        _ => b.is_ascii_alphabetic() || *b == b'*',
    };
    match letters.iter().find(|b| !ok(b)) {
        Some(b) => Err(Error::InvalidSequence(format!(
            "{name}: byte {b:#04x} cannot be stored as a letter"
        ))),
        None => Ok(()),
    }
}

#[derive(Default)]
struct Side {
    index: HashMap<String, usize>,
    entries: Vec<Entry>,
}

impl Side {
    fn intern(&mut self, name: &str) -> usize {
        if let Some(&i) = self.index.get(name) {
            return i;
        }
        let i = self.entries.len();
        self.index.insert(name.to_string(), i);
        self.entries.push(Entry {
            info: SeqInfo {
                name: name.to_string(),
                ..SeqInfo::default()
            },
            letters: None,
            fragments: Vec::new(),
            used: false,
            max_end: 0,
            max_start: 0,
        });
        i
    }
}

struct BlockIndex {
    offset: u64,
    n_records: u64,
    /// For the query side and the target side.
    keys: [BlockKey; 2],
}

/// What a block index entry says about the side a file is sorted by.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct BlockKey {
    /// Sequence index and start of the block's first record.
    pub first_idx: u64,
    pub first_start: u64,
    /// Sequence index of the block's last record.
    pub last_idx: u64,
    /// The largest end among all records on that sequence up to the end of
    /// this block. No later record on it that starts before `reach` is missed
    /// by skipping to this block.
    pub reach: u64,
}

/// Whether records have arrived in order on one side, and how far they reach.
#[derive(Clone, Copy)]
struct Track {
    sorted: bool,
    idx: u64,
    start: u64,
    reach: u64,
}

/// Writes a version 1 file. [`Writer::finish`] must be called.
pub struct Writer<W: Write> {
    sink: W,
    written: u64,
    options: Options,
    sides: [Side; 2],
    mats: Vec<String>,
    mat_index: HashMap<String, u64>,
    raw: Vec<u8>,
    /// The current block: each record's leading fields, and the rest of each
    /// body end to end in `rest`, with where each one stops.
    lead: Vec<[u64; 4]>,
    rest: Vec<u8>,
    rest_ends: Vec<usize>,
    blocks: Vec<BlockIndex>,
    meta: Vec<(String, String)>,
    scratch: Vec<u8>,
    tracks: [Track; 2],
    tags: Vec<(String, u8)>,
    tag_index: HashMap<String, usize>,
    files: [Option<String>; 2],
    row_check: Option<RowCheck>,
}

impl Writer<BufWriter<File>> {
    pub fn create(path: impl AsRef<Path>, options: Options) -> Result<Self> {
        Writer::new(BufWriter::new(File::create(path)?), options)
    }
}

impl<W: Write> Writer<W> {
    pub fn new(sink: W, options: Options) -> Result<Self> {
        if let Compression::Zstd(_) = options.compression {
            if !cfg!(feature = "zstd") {
                return Err(Error::UnsupportedCodec { codec: CODEC_ZSTD });
            }
        }
        if options.block_records == 0 {
            return Err(Error::InvalidRecord("block_records must be at least 1".into()));
        }
        let mut w = Writer {
            sink,
            written: 0,
            options,
            sides: [Side::default(), Side::default()],
            mats: Vec::new(),
            mat_index: HashMap::new(),
            raw: Vec::new(),
            lead: Vec::new(),
            rest: Vec::new(),
            rest_ends: Vec::new(),
            blocks: Vec::new(),
            meta: Vec::new(),
            scratch: Vec::new(),
            tracks: [Track { sorted: true, idx: 0, start: 0, reach: 0 }; 2],
            tags: Vec::new(),
            tag_index: HashMap::new(),
            files: [None, None],
            row_check: None,
        };
        w.put(MAGIC)?;
        w.put(&[VERSION, 0])?;
        Ok(w)
    }

    fn put(&mut self, b: &[u8]) -> Result<()> {
        self.sink.write_all(b)?;
        self.written += b.len() as u64;
        Ok(())
    }

    /// Add a key and value to the file's metadata (program, parameters, ...).
    pub fn set_meta(&mut self, key: &str, value: &str) {
        match self.meta.iter_mut().find(|(k, _)| k == key) {
            Some(kv) => kv.1 = value.to_string(),
            None => self.meta.push((key.to_string(), value.to_string())),
        }
    }

    /// Record the name of the file the query sequences came from.
    pub fn set_query_file(&mut self, name: &str) {
        self.files[0] = Some(name.to_string());
    }

    /// Record the name of the file the target sequences came from.
    pub fn set_target_file(&mut self, name: &str) {
        self.files[1] = Some(name.to_string());
    }

    /// Record that the alignments were checked against the original
    /// sequences, and how that came out.
    pub fn set_row_check(&mut self, check: RowCheck) {
        self.row_check = Some(check);
    }

    /// State the alphabet and, if known, the length of a query sequence.
    ///
    /// The alphabet decides how a record's gap list is read, so it must be
    /// given before the first record that uses the sequence.
    pub fn describe_query(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        length: Option<u64>,
    ) -> Result<()> {
        self.describe(0, name, alphabet, length)
    }

    /// As [`Writer::describe_query`], for a target sequence.
    pub fn describe_target(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        length: Option<u64>,
    ) -> Result<()> {
        self.describe(1, name, alphabet, length)
    }

    fn describe(
        &mut self,
        which: usize,
        name: &str,
        alphabet: Alphabet,
        length: Option<u64>,
    ) -> Result<()> {
        let i = self.sides[which].intern(name);
        let e = &mut self.sides[which].entries[i];
        if alphabet != Alphabet::Unknown && alphabet != e.info.alphabet {
            if e.used {
                return Err(Error::SequenceNotAccepted(format!(
                    "the alphabet of {name} was given after a record had used it"
                )));
            }
            e.info.alphabet = alphabet;
        }
        if let Some(n) = length {
            if e.info.length.is_some_and(|old| old != n) {
                return Err(Error::SequenceNotAccepted(format!(
                    "{name} was given two lengths ({} and {n})",
                    e.info.length.unwrap()
                )));
            }
            if e.info.length.is_none() {
                e.fits(n)?;
                e.info.length = Some(n);
                e.info.length_stated = true;
            }
        }
        Ok(())
    }

    /// Record the length and MD5 of a query sequence from its letters, and
    /// store the letters in the file if `embed` is set.
    pub fn add_query_sequence(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        letters: &[u8],
        embed: bool,
    ) -> Result<()> {
        self.add_sequence(0, name, alphabet, letters, embed)
    }

    /// As [`Writer::add_query_sequence`], for a target sequence.
    pub fn add_target_sequence(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        letters: &[u8],
        embed: bool,
    ) -> Result<()> {
        self.add_sequence(1, name, alphabet, letters, embed)
    }

    fn add_sequence(
        &mut self,
        which: usize,
        name: &str,
        alphabet: Alphabet,
        letters: &[u8],
        embed: bool,
    ) -> Result<()> {
        if alphabet == Alphabet::Unknown {
            return Err(Error::SequenceNotAccepted(format!(
                "{name}: letters need an alphabet"
            )));
        }
        self.describe(which, name, alphabet, Some(letters.len() as u64))?;
        let stored = if !embed {
            None
        } else if alphabet == Alphabet::Nucleotide {
            Some(encode_sequence(letters).map_err(|e| match e {
                Error::InvalidSequence(m) => Error::InvalidSequence(format!("{name}: {m}")),
                other => other,
            })?)
        } else {
            if let Some(b) = letters.iter().find(|b| !b.is_ascii_alphabetic() && **b != b'*') {
                return Err(Error::InvalidSequence(format!(
                    "{name}: byte {b:#04x} is not a residue letter"
                )));
            }
            Some(letters.to_vec())
        };
        let i = self.sides[which].intern(name);
        let e = &mut self.sides[which].entries[i];
        e.info.md5 = Some(sequence_md5(letters));
        e.info.length_stated = false;
        if stored.is_some() {
            e.info.has_letters = true;
            e.info.partial = false;
            e.letters = stored;
            e.fragments.clear();
        }
        Ok(())
    }

    /// Record the length and MD5 of a query sequence that the caller counted
    /// from its letters without keeping them (see [`crate::SequenceMd5`]).
    ///
    /// The effect is that of [`Writer::add_query_sequence`] without storing
    /// the letters: the length is counted, not stated. It may be called
    /// before or after the sequence's records and stretches. The alphabet
    /// must be known before the first record that uses the sequence.
    pub fn add_query_digest(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        length: u64,
        md5: [u8; 16],
    ) -> Result<()> {
        self.add_digest(0, name, alphabet, length, md5)
    }

    /// As [`Writer::add_query_digest`], for a target sequence.
    pub fn add_target_digest(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        length: u64,
        md5: [u8; 16],
    ) -> Result<()> {
        self.add_digest(1, name, alphabet, length, md5)
    }

    fn add_digest(
        &mut self,
        which: usize,
        name: &str,
        alphabet: Alphabet,
        length: u64,
        md5: [u8; 16],
    ) -> Result<()> {
        if alphabet == Alphabet::Unknown {
            return Err(Error::SequenceNotAccepted(format!(
                "{name}: a digest needs an alphabet"
            )));
        }
        let i = self.sides[which].intern(name);
        if self.sides[which].entries[i].info.md5.is_some_and(|old| old != md5) {
            return Err(Error::SequenceNotAccepted(format!(
                "{name} was given two different MD5 values"
            )));
        }
        self.describe(which, name, alphabet, Some(length))?;
        let e = &mut self.sides[which].entries[i];
        e.info.md5 = Some(md5);
        e.info.length_stated = false;
        Ok(())
    }

    /// Mark a target as circular (spec §5.6) before any record uses it.
    /// Records on it must then have `target_circular` set. A circular target
    /// needs its length by the time the file is finished.
    pub fn set_target_circular(&mut self, name: &str) -> Result<()> {
        let i = self.sides[1].intern(name);
        let e = &mut self.sides[1].entries[i];
        if e.used && !e.info.circular {
            return Err(Error::SequenceNotAccepted(format!(
                "{name} was marked circular after a record had used it as linear"
            )));
        }
        e.info.circular = true;
        Ok(())
    }

    /// The sink, for a program that must reach it between calls. Bytes
    /// written to it directly would corrupt the file.
    pub fn get_mut(&mut self) -> &mut W {
        &mut self.sink
    }

    /// Store stretches of a query sequence whose whole is not available, such
    /// as the letters shown in alignment rows.
    ///
    /// Each fragment is a 1-based start and the letters from there on the
    /// forward strand. See [`Writer::add_query_fragment`].
    pub fn add_query_fragments(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        fragments: &[(u64, &[u8])],
    ) -> Result<()> {
        fragments
            .iter()
            .try_for_each(|&(start, l)| self.add_fragment(0, name, alphabet, start, l))
    }

    /// As [`Writer::add_query_fragments`], for a target sequence.
    pub fn add_target_fragments(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        fragments: &[(u64, &[u8])],
    ) -> Result<()> {
        fragments
            .iter()
            .try_for_each(|&(start, l)| self.add_fragment(1, name, alphabet, start, l))
    }

    /// Store one stretch of a query sequence: the letters from `start`
    /// (1-based) on the forward strand.
    ///
    /// It may be called any number of times for a sequence, in any order.
    /// Stretches that overlap or touch are merged; where they overlap, their
    /// letters must agree (letter case aside, the earlier call's is kept).
    /// No length or MD5 is recorded. Refused for a sequence stored whole.
    pub fn add_query_fragment(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        start: u64,
        letters: &[u8],
    ) -> Result<()> {
        self.add_fragment(0, name, alphabet, start, letters)
    }

    /// As [`Writer::add_query_fragment`], for a target sequence.
    pub fn add_target_fragment(
        &mut self,
        name: &str,
        alphabet: Alphabet,
        start: u64,
        letters: &[u8],
    ) -> Result<()> {
        self.add_fragment(1, name, alphabet, start, letters)
    }

    fn add_fragment(
        &mut self,
        which: usize,
        name: &str,
        alphabet: Alphabet,
        start: u64,
        letters: &[u8],
    ) -> Result<()> {
        let refuse = |m: String| Err(Error::SequenceNotAccepted(format!("{name}: {m}")));
        if alphabet == Alphabet::Unknown {
            return refuse("letters need an alphabet".into());
        }
        self.describe(which, name, alphabet, None)?;
        let i = self.sides[which].intern(name);
        let e = &mut self.sides[which].entries[i];
        if e.letters.is_some() {
            return refuse("letters are already stored".into());
        }
        if letters.is_empty() {
            return Ok(());
        }
        if start == 0 {
            return refuse("a stretch starts at position 0".into());
        }
        check_letters(name, alphabet, letters)?;
        let at = start - 1;
        let end = at + letters.len() as u64;
        if e.info.length.is_some_and(|n| end > n) {
            return refuse(format!("a stretch ends at {end}, past the sequence's length"));
        }
        let frags = &mut e.fragments;
        // The stored stretches this one overlaps or touches: [lo, hi).
        let lo = frags.partition_point(|(a, l)| a + (l.len() as u64) < at);
        let hi = lo + frags[lo..].partition_point(|(a, _)| *a <= end);
        // Where they overlap, the letters must agree.
        for (a, l) in &frags[lo..hi] {
            let (from, to) = (at.max(*a), end.min(a + l.len() as u64));
            if from < to {
                let old = &l[(from - a) as usize..(to - a) as usize];
                let new = &letters[(from - at) as usize..(to - at) as usize];
                if let Some(k) = (0..old.len()).find(|&k| !old[k].eq_ignore_ascii_case(&new[k])) {
                    return refuse(format!(
                        "position {} is given as {} and as {}",
                        from + k as u64 + 1,
                        old[k] as char,
                        new[k] as char
                    ));
                }
            }
        }
        if lo == hi {
            frags.insert(lo, (at, letters.to_vec()));
        } else {
            // Merge into the first of them, which is extended in place when
            // stretches arrive in order.
            let rest: Vec<(u64, Vec<u8>)> = frags.drain(lo + 1..hi).collect();
            let (a, l) = &mut frags[lo];
            if at < *a {
                let mut joined = letters[..(*a - at) as usize].to_vec();
                joined.append(l);
                (*a, *l) = (at, joined);
            }
            let mut pieces: Vec<(u64, &[u8])> = rest.iter().map(|(a, l)| (*a, l.as_slice())).collect();
            pieces.push((at, letters));
            pieces.sort_by_key(|p| p.0);
            for (pa, pl) in pieces {
                let have = *a + l.len() as u64;
                let pend = pa + pl.len() as u64;
                if pend > have {
                    l.extend_from_slice(&pl[(have - pa) as usize..]);
                }
            }
        }
        e.info.has_letters = true;
        e.info.partial = true;
        Ok(())
    }

    pub fn write_record(&mut self, r: &Record) -> Result<()> {
        let cigar = r
            .cigar
            .as_ref()
            .ok_or_else(|| Error::InvalidRecord("record has no cigar".into()))?;
        r.validate_coords()?;
        let qi = self.sides[0].intern(&r.query_id);
        let ti = self.sides[1].intern(&r.target_id);
        let q_alphabet = self.sides[0].entries[qi].info.alphabet;
        let t_alphabet = self.sides[1].entries[ti].info.alphabet;
        check_pair(q_alphabet, t_alphabet, r.orient_c)?;
        {
            let (q, t) = (&self.sides[0].entries[qi], &self.sides[1].entries[ti]);
            if r.target_circular != t.info.circular && (t.used || t.info.circular) {
                return Err(Error::InvalidRecord(format!(
                    "target {} is {} but a record on it at {}:{} says otherwise",
                    r.target_id,
                    if t.info.circular { "circular" } else { "not circular" },
                    r.query_id,
                    r.query_start
                )));
            }
            let past = |what: &str, id: &str, at: u64, n: u64| {
                Err(Error::InvalidRecord(format!(
                    "record {what} {at} on {id}, past its length of {n}"
                )))
            };
            if let Some(n) = q.info.length.filter(|&n| r.query_end > n) {
                return past("ends at", &r.query_id, r.query_end, n);
            }
            match t.info.length {
                Some(n) if r.target_circular && r.target_start > n => {
                    return past("starts at", &r.target_id, r.target_start, n)
                }
                Some(n) if !r.target_circular && r.target_end > n => {
                    return past("ends at", &r.target_id, r.target_end, n)
                }
                _ => {}
            }
            let first = self.lead.is_empty() && self.blocks.is_empty();
            let key = match self.options.require_sort {
                Some(SortOrder::Query) => Some((0, qi as u64, r.query_start)),
                Some(SortOrder::Target) => Some((1, ti as u64, r.target_start)),
                _ => None,
            };
            if let Some((side, idx, start)) = key.filter(|_| !first) {
                let t = &self.tracks[side];
                if (idx, start) < (t.idx, t.start) {
                    let name = |i: u64| &self.sides[side].entries[i as usize].info.name;
                    return Err(Error::InvalidRecord(format!(
                        "records are not sorted by {}: {}:{} follows {}:{}",
                        if side == 0 { "query" } else { "target" },
                        name(idx),
                        start,
                        name(t.idx),
                        t.start
                    )));
                }
            }
        }
        if self.options.check_spans {
            let (qu, tu) = pair_kind(q_alphabet, t_alphabet).units();
            let (q_need, t_need) = cigar.ungapped_span_lengths();
            if q_need != r.query_len() * qu || t_need != r.target_len() * tu {
                return Err(Error::SpanMismatch(format!(
                    "gap list spans query={q_need} target={t_need} but the record spans \
                     query={} target={} (in gap-list units) on {}:{}-{} / {}:{}-{}",
                    r.query_len() * qu,
                    r.target_len() * tu,
                    r.query_id,
                    r.query_start,
                    r.query_end,
                    r.target_id,
                    r.target_start,
                    r.target_end
                )));
            }
        }
        let q = &mut self.sides[0].entries[qi];
        q.used = true;
        q.max_end = q.max_end.max(r.query_end);
        q.max_start = q.max_start.max(r.query_start);
        let t = &mut self.sides[1].entries[ti];
        t.used = true;
        t.max_end = t.max_end.max(r.target_end);
        t.max_start = t.max_start.max(r.target_start);
        if r.target_circular {
            t.info.circular = true;
        }
        let mat = r.scoring_system.as_deref().unwrap_or(UNKNOWN_SCORING_SYSTEM);
        let midx = match self.mat_index.get(mat) {
            Some(&i) => i,
            None => {
                let i = self.mats.len() as u64;
                self.mat_index.insert(mat.to_string(), i);
                self.mats.push(mat.to_string());
                i
            }
        };

        // The leading fields are encoded when the block is complete.
        let mut body = std::mem::take(&mut self.rest);
        put_uleb(r.query_len(), &mut body);
        put_uleb(r.target_len(), &mut body);
        put_uleb(midx, &mut body);

        // A whole-number score that a float32 holds exactly is written as a varint.
        let int_score = r
            .score
            .filter(|s| s.fract() == 0.0 && s.abs() < 16_777_216.0)
            .map(|s| s as i64);
        let mut fl = 0u64;
        if r.orient_c {
            fl |= flags::ORIENT_C;
        }
        if r.score.is_some() {
            fl |= flags::HAS_SCORE;
        }
        if int_score.is_some() {
            fl |= flags::SCORE_INT;
        }
        if r.evalue.is_some() {
            fl |= flags::HAS_EVAL;
        }
        if r.div_pm.is_some() {
            fl |= flags::HAS_DIV;
        }
        if r.bit_score.is_some() {
            fl |= flags::HAS_BITSCORE;
        }
        if !r.tags.is_empty() {
            fl |= flags::HAS_TAGS;
        }
        put_uleb(fl, &mut body);
        match (int_score, r.score) {
            (Some(i), _) => put_uleb(zigzag(i), &mut body),
            (None, Some(s)) => body.extend_from_slice(&s.to_le_bytes()),
            (None, None) => {}
        }
        if let Some(v) = r.evalue {
            body.extend_from_slice(&v.to_le_bytes());
        }
        if let Some(v) = r.div_pm {
            body.extend_from_slice(&v.to_le_bytes());
        }
        if let Some(v) = r.bit_score {
            body.extend_from_slice(&v.to_le_bytes());
        }
        if !r.tags.is_empty() {
            put_uleb(r.tags.len() as u64, &mut body);
            for (name, value) in &r.tags {
                let kind = tag_type(value);
                let i = match self.tag_index.get(name) {
                    Some(&i) => i,
                    None => {
                        self.tag_index.insert(name.clone(), self.tags.len());
                        self.tags.push((name.clone(), kind));
                        self.tags.len() - 1
                    }
                };
                if self.tags[i].1 != kind {
                    self.rest = body;
                    self.rest.truncate(self.rest_ends.last().copied().unwrap_or(0));
                    return Err(Error::InvalidRecord(format!(
                        "tag {name} was given values of two types"
                    )));
                }
                put_uleb(i as u64, &mut body);
                match value {
                    TagValue::Int(v) => put_uleb(zigzag(*v), &mut body),
                    TagValue::Float(v) => body.extend_from_slice(&v.to_le_bytes()),
                    TagValue::Text(v) => {
                        put_uleb(v.len() as u64, &mut body);
                        body.extend_from_slice(v.as_bytes());
                    }
                }
            }
        }
        cigar.encode(&mut body);

        let first = self.lead.is_empty() && self.blocks.is_empty();
        for (t, (idx, start, end)) in self.tracks.iter_mut().zip([
            (qi as u64, r.query_start, r.query_end),
            (ti as u64, r.target_start, r.target_end),
        ]) {
            if !first && (idx, start) < (t.idx, t.start) {
                t.sorted = false;
            }
            t.reach = if !first && idx == t.idx { t.reach.max(end) } else { end };
            (t.idx, t.start) = (idx, start);
        }

        self.rest = body;
        self.rest_ends.push(self.rest.len());
        self.lead.push([qi as u64, r.query_start, ti as u64, r.target_start]);
        if self.lead.len() >= self.options.block_records as usize {
            self.flush_block()?;
        }
        Ok(())
    }

    pub fn write_records<'r, I: IntoIterator<Item = &'r Record>>(
        &mut self,
        records: I,
    ) -> Result<()> {
        for r in records {
            self.write_record(r)?;
        }
        Ok(())
    }

    fn flush_block(&mut self) -> Result<()> {
        if self.lead.is_empty() {
            return Ok(());
        }
        // For each leading field, the bytes it takes as it is and as differences.
        let (mut plain, mut diff) = ([0u64; 4], [0u64; 4]);
        let mut prev = Lead::default();
        for f in &self.lead {
            let bases = prev.bases(f[0], f[2]);
            for i in 0..4 {
                plain[i] += uleb_len(f[i]);
                diff[i] += uleb_len(zigzag(f[i].wrapping_sub(bases[i]) as i64));
            }
            prev = Lead { qidx: f[0], q_start: f[1], tidx: f[2], t_start: f[3] };
        }
        let mut mask = 0u8;
        for i in 0..4 {
            if self.options.delta && diff[i] < plain[i] {
                mask |= 1 << i;
            }
        }
        let mut raw = std::mem::take(&mut self.raw);
        let mut head = std::mem::take(&mut self.scratch);
        let mut prev = Lead::default();
        let mut rest_start = 0;
        for (f, &rest_end) in self.lead.iter().zip(&self.rest_ends) {
            head.clear();
            let bases = prev.bases(f[0], f[2]);
            for i in 0..4 {
                if mask & (1 << i) != 0 {
                    put_uleb(zigzag(f[i].wrapping_sub(bases[i]) as i64), &mut head);
                } else {
                    put_uleb(f[i], &mut head);
                }
            }
            put_uleb((head.len() + rest_end - rest_start) as u64, &mut raw);
            raw.extend_from_slice(&head);
            raw.extend_from_slice(&self.rest[rest_start..rest_end]);
            rest_start = rest_end;
            prev = Lead { qidx: f[0], q_start: f[1], tidx: f[2], t_start: f[3] };
        }
        self.scratch = head;
        let n_records = self.lead.len() as u64;
        let first = self.lead[0];
        self.lead.clear();
        self.rest.clear();
        self.rest_ends.clear();
        let packed = match self.options.compression {
            Compression::None => None,
            Compression::Zstd(level) => Some(compress(&raw, level)?),
        };
        // A block that does not shrink is stored as it is.
        let (codec, payload) = match &packed {
            Some(p) if p.len() < raw.len() => (CODEC_ZSTD, p.as_slice()),
            _ => (CODEC_NONE, raw.as_slice()),
        };
        let key = |side: usize| BlockKey {
            first_idx: first[2 * side],
            first_start: first[2 * side + 1],
            last_idx: self.tracks[side].idx,
            reach: self.tracks[side].reach,
        };
        self.blocks.push(BlockIndex {
            offset: self.written,
            n_records,
            keys: [key(0), key(1)],
        });
        let mut head = vec![codec, mask];
        put_uleb(n_records, &mut head);
        put_uleb(raw.len() as u64, &mut head);
        put_uleb(payload.len() as u64, &mut head);
        let crc = crc32(&[&head, payload]);
        self.put(&head)?;
        self.put(payload)?;
        self.put(&crc.to_le_bytes())?;
        self.raw = raw;
        self.raw.clear();
        Ok(())
    }

    /// Write the last block, the tail and the footer, and return the sink.
    #[allow(clippy::needless_range_loop)]
    pub fn finish(mut self) -> Result<W> {
        if let Some(e) = self.sides[1]
            .entries
            .iter()
            .find(|e| e.info.circular && e.info.length.is_none())
        {
            return Err(Error::InvalidSequence(format!(
                "{}: a circular target needs its length",
                e.info.name
            )));
        }
        self.flush_block()?;
        // Stored letters go between the blocks and the tail, as they are, so
        // a span can be fetched without unpacking anything else.
        let mut placed: [Vec<Option<(u64, u64)>>; 2] = [Vec::new(), Vec::new()];
        for which in 0..2 {
            let mut entries = std::mem::take(&mut self.sides[which].entries);
            for e in entries.iter_mut().filter(|e| !e.fragments.is_empty()) {
                let mut blob = Vec::new();
                put_uleb(e.fragments.len() as u64, &mut blob);
                let mut prev_end = 0;
                let mut all = Vec::new();
                for (at, l) in &e.fragments {
                    put_uleb(at - prev_end, &mut blob);
                    put_uleb(l.len() as u64, &mut blob);
                    prev_end = at + l.len() as u64;
                    all.extend_from_slice(l);
                }
                if e.info.alphabet == Alphabet::Nucleotide {
                    blob.extend(encode_sequence(&all).map_err(|err| match err {
                        Error::InvalidSequence(m) => {
                            Error::InvalidSequence(format!("{}: {m}", e.info.name))
                        }
                        other => other,
                    })?);
                } else {
                    blob.extend_from_slice(&all);
                }
                e.letters = Some(blob);
                e.fragments = Vec::new();
            }
            for e in &entries {
                placed[which].push(match &e.letters {
                    Some(l) => {
                        let at = self.written;
                        self.put(l)?;
                        Some((at, l.len() as u64))
                    }
                    None => None,
                });
            }
            self.sides[which].entries = entries;
        }

        let tail_start = self.written;
        let mut buf = Vec::new();
        let string = |s: &str, buf: &mut Vec<u8>| {
            put_uleb(s.len() as u64, buf);
            buf.extend_from_slice(s.as_bytes());
        };
        put_uleb(self.mats.len() as u64, &mut buf);
        for m in &self.mats {
            string(m, &mut buf);
        }
        for which in 0..2 {
            put_uleb(self.sides[which].entries.len() as u64, &mut buf);
            for (e, place) in self.sides[which].entries.iter().zip(&placed[which]) {
                string(&e.info.name, &mut buf);
                // Stored letters identify the sequence themselves, so a digest
                // is written only for a sequence that is not stored.
                let md5 = e.info.md5.filter(|_| place.is_none() || e.info.partial);
                let mut k = e.info.alphabet.code() as u64;
                if e.info.circular {
                    k |= kind::CIRCULAR;
                }
                if e.info.length.is_some() {
                    k |= kind::HAS_LENGTH;
                }
                if md5.is_some() {
                    k |= kind::HAS_MD5;
                }
                if place.is_some() {
                    k |= kind::HAS_LETTERS;
                    if e.info.partial {
                        k |= kind::PARTIAL;
                    }
                }
                if e.info.length.is_some() && e.info.length_stated {
                    k |= kind::LENGTH_STATED;
                }
                put_uleb(k, &mut buf);
                if let Some(n) = e.info.length {
                    put_uleb(n, &mut buf);
                }
                if let Some(d) = &md5 {
                    buf.extend_from_slice(d);
                }
                if let Some((at, n)) = place {
                    put_uleb(*at, &mut buf);
                    put_uleb(*n, &mut buf);
                }
            }
        }
        // The order the records arrived in, checked as they came. A file in
        // both orders is called sorted by query.
        let sort = match (self.blocks.is_empty(), self.tracks[0].sorted, self.tracks[1].sorted) {
            (true, ..) | (_, false, false) => SortOrder::Unsorted,
            (_, true, _) => SortOrder::Query,
            _ => SortOrder::Target,
        };
        buf.push(sort as u8);
        put_uleb(self.blocks.len() as u64, &mut buf);
        for b in &self.blocks {
            put_uleb(b.offset, &mut buf);
            put_uleb(b.n_records, &mut buf);
            if sort != SortOrder::Unsorted {
                let k = &b.keys[sort as usize - 1];
                put_uleb(k.first_idx, &mut buf);
                put_uleb(k.first_start, &mut buf);
                put_uleb(k.last_idx, &mut buf);
                put_uleb(k.reach, &mut buf);
            }
        }
        put_uleb(self.tags.len() as u64, &mut buf);
        for (name, kind) in &self.tags {
            string(name, &mut buf);
            buf.push(*kind);
        }
        let mut origin = 0u8;
        for (bit, present) in [self.files[0].is_some(), self.files[1].is_some(), self.row_check.is_some()]
            .into_iter()
            .enumerate()
        {
            origin |= u8::from(present) << bit;
        }
        buf.push(origin);
        for f in self.files.iter().flatten() {
            string(f, &mut buf);
        }
        if let Some(c) = &self.row_check {
            for n in [c.matched, c.masked, c.differed, c.no_sequence] {
                put_uleb(n, &mut buf);
            }
        }
        put_uleb(self.meta.len() as u64, &mut buf);
        for (k, v) in &self.meta {
            string(k, &mut buf);
            string(v, &mut buf);
        }
        // Sections: version 1 defines none.
        put_uleb(0, &mut buf);
        // The tail is one unit, compressed like a block.
        let packed = match self.options.compression {
            Compression::None => None,
            Compression::Zstd(level) => Some(compress(&buf, level)?),
        };
        let (codec, payload) = match &packed {
            Some(p) if p.len() < buf.len() => (CODEC_ZSTD, p.as_slice()),
            _ => (CODEC_NONE, buf.as_slice()),
        };
        let mut head = vec![codec];
        put_uleb(buf.len() as u64, &mut head);
        put_uleb(payload.len() as u64, &mut head);
        let crc = crc32(&[&head, payload]);
        self.put(&head)?;
        self.put(payload)?;
        self.put(&crc.to_le_bytes())?;
        self.put(&tail_start.to_le_bytes())?;
        self.put(MAGIC)?;
        self.sink.flush()?;
        Ok(self.sink)
    }
}

#[cfg(feature = "zstd-c")]
fn compress(raw: &[u8], level: i32) -> Result<Vec<u8>> {
    zstd::bulk::compress(raw, level).map_err(|e| Error::BadBlock(format!("zstd: {e}")))
}

#[cfg(all(feature = "zstd", not(feature = "zstd-c")))]
fn compress(raw: &[u8], level: i32) -> Result<Vec<u8>> {
    Ok(rusted_zstd::compress(raw, level))
}

#[cfg(not(feature = "zstd"))]
fn compress(_raw: &[u8], _level: i32) -> Result<Vec<u8>> {
    Err(Error::UnsupportedCodec { codec: CODEC_ZSTD })
}

#[cfg(feature = "zstd-c")]
fn decompress(stored: &[u8], raw_len: usize) -> Result<Vec<u8>> {
    zstd::bulk::decompress(stored, raw_len).map_err(|e| Error::BadBlock(format!("zstd: {e}")))
}

#[cfg(all(feature = "zstd", not(feature = "zstd-c")))]
fn decompress(stored: &[u8], raw_len: usize) -> Result<Vec<u8>> {
    rusted_zstd::decompress(stored, raw_len).map_err(|e| Error::BadBlock(format!("zstd: {e}")))
}

#[cfg(not(feature = "zstd"))]
fn decompress(_stored: &[u8], _raw_len: usize) -> Result<Vec<u8>> {
    Err(Error::UnsupportedCodec { codec: CODEC_ZSTD })
}

/// Where one block lies and what it holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Block {
    pub offset: u64,
    pub n_records: u64,
    /// Number of the block's first record, counting from 0.
    pub first_record: u64,
    /// Present when the file is sorted; it describes the sorted side.
    pub key: Option<BlockKey>,
}

struct Stored {
    info: SeqInfo,
    letters: Option<(usize, usize)>,
}

/// What a block's header says, and how long that header is.
struct BlockHead {
    codec: u8,
    mask: u8,
    raw_len: u64,
    head_len: usize,
    stored_len: usize,
}

/// Reads a version 1 file.
///
/// [`Reader::open`] reads the tail and then only the blocks and stored
/// letters a call needs. [`Reader::from_path`] and [`Reader::from_vec`] hold
/// the whole file in memory, which is quicker when most of it will be read.
pub struct Reader {
    src: Source,
    tail_start: usize,
    tail_raw_len: usize,
    letters_bytes: u64,
    mats: Vec<String>,
    sides: [Vec<Stored>; 2],
    names: [HashMap<String, usize>; 2],
    blocks: Vec<Block>,
    n_records: u64,
    meta: Vec<(String, String)>,
    sections: Vec<(u64, Vec<u8>)>,
    sort: SortOrder,
    tags: Vec<(String, u8)>,
    files: [Option<String>; 2],
    row_check: Option<RowCheck>,
}

fn read_string(c: &mut Cursor<'_>, what: &'static str) -> Result<String> {
    let n = c.uleb(what)?;
    if n > c.remaining() as u64 {
        return Err(Error::Truncated { what });
    }
    let bytes = c.take(n as usize, what)?;
    std::str::from_utf8(bytes)
        .map(str::to_string)
        .map_err(|_| Error::InvalidUtf8 { table: what })
}

impl Reader {
    /// Read the whole file into memory.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Reader> {
        Reader::from_vec(std::fs::read(path)?)
    }

    /// Open a file and read only its header, footer and tail. Blocks and
    /// stored letters are read from the file when they are asked for.
    pub fn open(path: impl AsRef<Path>) -> Result<Reader> {
        Reader::from_source(Source::open(File::open(path)?)?)
    }

    pub fn from_vec(data: Vec<u8>) -> Result<Reader> {
        Reader::from_source(Source::Memory(data))
    }

    fn from_source(src: Source) -> Result<Reader> {
        let (tail_start, tail) = Self::read_tail(&src)?;
        Self::parse_tail(src, tail_start, tail)
    }

    /// Check the header and footer; return where the tail starts and its
    /// uncompressed bytes.
    fn read_tail(src: &Source) -> Result<(usize, Vec<u8>)> {
        let len = src.len();
        if len < (HEADER_LEN + FOOTER_LEN) as u64 {
            return Err(Error::TooShort { len: len as usize });
        }
        let off = len - FOOTER_LEN as u64;
        let head = src.read(0, HEADER_LEN, "header")?;
        let foot = src.read(off, FOOTER_LEN, "footer")?;
        if !head.starts_with(MAGIC) || &foot[8..] != MAGIC {
            return Err(Error::BadMagic);
        }
        let version = head[MAGIC.len()];
        if version != VERSION {
            return Err(Error::UnsupportedVersion {
                found: version,
                supported: VERSION,
            });
        }
        if head[MAGIC.len() + 1] != 0 {
            return Err(Error::BadBlock("the header's reserved byte is not 0".into()));
        }
        let tail_start = u64::from_le_bytes(foot[..8].try_into().unwrap());
        if tail_start < HEADER_LEN as u64 || tail_start > off {
            return Err(Error::BadTablesStart {
                tables_start: tail_start,
                len: len as usize,
            });
        }
        // The tail is stored like a block: a codec, two lengths, the bytes.
        let bytes = src.read(tail_start, (off - tail_start) as usize, "tail")?;
        let mut outer = Cursor::new(&bytes, 0, bytes.len());
        let codec = outer.u8("tail codec")?;
        let raw_len = outer.uleb("tail raw length")?;
        let stored_len = outer.uleb("tail stored length")?;
        if raw_len > MAX_BLOCK_BYTES || stored_len.checked_add(4) != Some(outer.remaining() as u64) {
            return Err(Error::BadBlock(format!(
                "the tail has an impossible size (raw {raw_len}, stored {stored_len})"
            )));
        }
        let stored = outer.take(stored_len as usize, "tail bytes")?;
        let covered = &bytes[..outer.pos()];
        let crc = u32::from_le_bytes(outer.take(4, "tail checksum")?.try_into().unwrap());
        if crc != crc32(&[covered]) {
            return Err(Error::BadBlock("the tail does not match its checksum".into()));
        }
        let tail = match codec {
            CODEC_NONE => stored.to_vec(),
            CODEC_ZSTD => decompress(stored, raw_len as usize)?,
            other => return Err(Error::UnsupportedCodec { codec: other }),
        };
        if tail.len() as u64 != raw_len {
            return Err(Error::BadBlock("the tail did not decode to its stated size".into()));
        }
        Ok((tail_start as usize, tail))
    }

    fn parse_tail(src: Source, tail_start: usize, tail: Vec<u8>) -> Result<Reader> {
        let mut c = Cursor::new(&tail, 0, tail.len());
        let mut letters_bytes = 0u64;

        let count = |c: &mut Cursor<'_>, what: &'static str| -> Result<usize> {
            let n = c.uleb(what)?;
            // Every entry takes at least one byte.
            if n > c.remaining() as u64 {
                return Err(Error::Truncated { what });
            }
            Ok(n as usize)
        };
        let n = count(&mut c, "mats count")?;
        let mut mats = Vec::with_capacity(n);
        for _ in 0..n {
            mats.push(read_string(&mut c, "mats")?);
        }

        let mut sides: [Vec<Stored>; 2] = [Vec::new(), Vec::new()];
        let mut names: [HashMap<String, usize>; 2] = [HashMap::new(), HashMap::new()];
        for which in 0..2 {
            let n = count(&mut c, "sequence table count")?;
            for i in 0..n {
                let name = read_string(&mut c, "sequence name")?;
                let k = c.uleb("sequence kind")?;
                let bad = if k & !kind::KNOWN != 0 {
                    Some("unknown kind bits")
                } else if k & kind::LENGTH_STATED != 0 && k & kind::HAS_LENGTH == 0 {
                    Some("LENGTH_STATED without a length")
                } else if k & kind::PARTIAL != 0 && k & kind::HAS_LETTERS == 0 {
                    Some("PARTIAL without stored letters")
                } else if k & kind::CIRCULAR != 0 && which == 0 {
                    Some("CIRCULAR on a query")
                } else if k & kind::CIRCULAR != 0 && k & kind::HAS_LENGTH == 0 {
                    Some("CIRCULAR without a length")
                } else {
                    None
                };
                if let Some(what) = bad {
                    return Err(Error::InvalidSequence(format!("{name}: {what}")));
                }
                let length = if k & kind::HAS_LENGTH != 0 {
                    Some(c.uleb("sequence length")?)
                } else {
                    None
                };
                let md5 = if k & kind::HAS_MD5 != 0 {
                    Some(c.take(16, "sequence md5")?.try_into().unwrap())
                } else {
                    None
                };
                let letters = if k & kind::HAS_LETTERS != 0 {
                    let at = c.uleb("sequence letters offset")?;
                    let n = c.uleb("sequence letters length")?;
                    if at < HEADER_LEN as u64 || at.checked_add(n).is_none_or(|e| e > tail_start as u64) {
                        return Err(Error::InvalidSequence(format!(
                            "{name}: stored letters lie outside the file's data area"
                        )));
                    }
                    letters_bytes += n;
                    Some((at as usize, n as usize))
                } else {
                    None
                };
                names[which].insert(name.clone(), i);
                sides[which].push(Stored {
                    info: SeqInfo {
                        name,
                        alphabet: Alphabet::from_code((k & kind::ALPHABET) as u8)?,
                        circular: k & kind::CIRCULAR != 0,
                        length,
                        md5,
                        has_letters: letters.is_some(),
                        partial: letters.is_some() && k & kind::PARTIAL != 0,
                        length_stated: length.is_some() && k & kind::LENGTH_STATED != 0,
                    },
                    letters,
                });
            }
        }

        let sort = match c.u8("sort order")? {
            0 => SortOrder::Unsorted,
            1 => SortOrder::Query,
            2 => SortOrder::Target,
            other => return Err(Error::BadBlock(format!("unknown sort order {other}"))),
        };
        let n = count(&mut c, "block index count")?;
        let mut blocks = Vec::with_capacity(n);
        let mut n_records = 0u64;
        for _ in 0..n {
            let b = Block {
                offset: c.uleb("block offset")?,
                n_records: c.uleb("block record count")?,
                first_record: n_records,
                key: if sort == SortOrder::Unsorted {
                    None
                } else {
                    Some(BlockKey {
                        first_idx: c.uleb("block first index")?,
                        first_start: c.uleb("block first start")?,
                        last_idx: c.uleb("block last index")?,
                        reach: c.uleb("block reach")?,
                    })
                },
            };
            let after = blocks.last().map_or(HEADER_LEN as u64, |p: &Block| p.offset + 1);
            if b.offset < after || b.offset >= tail_start as u64 {
                return Err(Error::BadBlock(format!(
                    "block offset {} is out of order or outside the block area",
                    b.offset
                )));
            }
            n_records = n_records
                .checked_add(b.n_records)
                .ok_or_else(|| Error::BadBlock("record count overflows".into()))?;
            blocks.push(b);
        }
        let n = count(&mut c, "tag count")?;
        let mut tags = Vec::with_capacity(n);
        for _ in 0..n {
            let name = read_string(&mut c, "tag name")?;
            let kind = c.u8("tag type")?;
            if kind > TAG_TEXT {
                return Err(Error::InvalidRecord(format!("tag {name} has unknown type {kind}")));
            }
            tags.push((name, kind));
        }
        let origin = c.u8("origin flags")?;
        if origin & !0x07 != 0 {
            return Err(Error::BadBlock(format!("unknown origin bits {origin:#04x}")));
        }
        let mut files = [None, None];
        for (bit, f) in files.iter_mut().enumerate() {
            if origin & (1 << bit) != 0 {
                *f = Some(read_string(&mut c, "sequence file name")?);
            }
        }
        let row_check = if origin & 0x04 != 0 {
            Some(RowCheck {
                matched: c.uleb("row check")?,
                masked: c.uleb("row check")?,
                differed: c.uleb("row check")?,
                no_sequence: c.uleb("row check")?,
            })
        } else {
            None
        };
        let n = count(&mut c, "meta count")?;
        let mut meta = Vec::with_capacity(n);
        for _ in 0..n {
            let k = read_string(&mut c, "meta key")?;
            meta.push((k, read_string(&mut c, "meta value")?));
        }
        // Sections added by later revisions; version 1 knows none and skips them.
        let n = count(&mut c, "section count")?;
        let mut sections = Vec::with_capacity(n);
        for _ in 0..n {
            let id = c.uleb("section id")?;
            let len = c.uleb("section length")?;
            if len > c.remaining() as u64 {
                return Err(Error::Truncated { what: "section" });
            }
            sections.push((id, c.take(len as usize, "section")?.to_vec()));
        }
        if c.remaining() != 0 {
            return Err(Error::BadBlock("bytes follow the tail's last section".into()));
        }

        let reader = Reader {
            tail_raw_len: tail.len(),
            letters_bytes,
            src,
            tail_start,
            mats,
            sides,
            names,
            blocks,
            n_records,
            meta,
            sections,
            sort,
            tags,
            files,
            row_check,
        };
        // Stored letters lie between the last block and the tail (spec §7).
        // A last block too damaged to measure is reported when it is read.
        let blocks_end = match reader.blocks.len().checked_sub(1).map(|i| (i, reader.block_head(i))) {
            Some((i, Ok(h))) => reader.blocks[i].offset as usize + h.head_len + h.stored_len + 4,
            _ => HEADER_LEN,
        };
        for s in reader.sides.iter().flatten() {
            if s.letters.is_some_and(|(at, _)| at < blocks_end) {
                return Err(Error::InvalidSequence(format!(
                    "{}: stored letters begin before the end of the last block",
                    s.info.name
                )));
            }
        }
        Ok(reader)
    }

    /// The order of the records, as the writer verified it.
    pub fn sort_order(&self) -> SortOrder {
        self.sort
    }

    /// The names and types ("int", "float", "text") of the tags records carry.
    pub fn tag_names(&self) -> impl Iterator<Item = (&str, &'static str)> {
        self.tags.iter().map(|(n, k)| (n.as_str(), ["int", "float", "text"][*k as usize]))
    }

    /// The file the query sequences came from, if the writer recorded it.
    pub fn query_file(&self) -> Option<&str> {
        self.files[0].as_deref()
    }

    /// The file the target sequences came from, if the writer recorded it.
    pub fn target_file(&self) -> Option<&str> {
        self.files[1].as_deref()
    }

    /// The outcome of the check against the original sequences, if one was
    /// made when the file was built.
    pub fn row_check(&self) -> Option<RowCheck> {
        self.row_check
    }

    /// The records that overlap `start..=end` on sequence `name` of the side
    /// the file is sorted by. Only the blocks that can hold them are read.
    pub fn overlapping(&self, name: &str, start: u64, end: u64) -> Result<Vec<Record>> {
        let side = match self.sort {
            SortOrder::Unsorted => {
                return Err(Error::BadBlock("the file is not sorted: no region lookup".into()))
            }
            SortOrder::Query => 0,
            SortOrder::Target => 1,
        };
        let Some(&idx) = self.names[side].get(name) else {
            return Ok(Vec::new());
        };
        let idx = idx as u64;
        let key = |b: &Block| b.key.unwrap_or_default();
        let from = self
            .blocks
            .partition_point(|b| (key(b).last_idx, key(b).reach) < (idx, start));
        let mut out = Vec::new();
        for i in from..self.blocks.len() {
            let k = key(&self.blocks[i]);
            if (k.first_idx, k.first_start) > (idx, end) {
                break;
            }
            // Only a record that overlaps is decoded in full; of the others
            // the leading fields and the two lengths are enough.
            let (raw, mask) = self.block_raw(i)?;
            let mut pos = 0;
            let mut prev = Lead::default();
            for _ in 0..self.blocks[i].n_records {
                let before = prev;
                let (mut c, body_end) = read_lead(&raw, pos, mask, &mut prev)?;
                let q_len = c.uleb("q_len")?;
                let t_len = c.uleb("t_len")?;
                let (on, a, len) = if side == 0 {
                    (prev.qidx, prev.q_start, q_len)
                } else {
                    (prev.tidx, prev.t_start, t_len)
                };
                if on == idx && a <= end && a.saturating_add(len) > start {
                    prev = before;
                    out.push(self.decode(&raw, pos, mask, &mut prev)?.0);
                }
                pos = body_end;
            }
        }
        Ok(out)
    }

    /// Number of records, from the block index; no block is read.
    pub fn record_count(&self) -> u64 {
        self.n_records
    }

    pub fn blocks(&self) -> &[Block] {
        &self.blocks
    }

    pub fn meta(&self) -> &[(String, String)] {
        &self.meta
    }

    /// Tail sections this reader does not interpret, as `(id, bytes)`.
    /// Version 1 defines none; a later revision may add them.
    pub fn unknown_sections(&self) -> &[(u64, Vec<u8>)] {
        &self.sections
    }

    pub fn scoring_systems(&self) -> &[String] {
        &self.mats
    }

    pub fn queries(&self) -> impl ExactSizeIterator<Item = &SeqInfo> {
        self.sides[0].iter().map(|s| &s.info)
    }

    pub fn targets(&self) -> impl ExactSizeIterator<Item = &SeqInfo> {
        self.sides[1].iter().map(|s| &s.info)
    }

    /// The index of a query sequence in the query table, which is the order
    /// a file sorted by query follows.
    pub fn query_index(&self, name: &str) -> Option<usize> {
        self.names[0].get(name).copied()
    }

    /// As [`Reader::query_index`], for a target sequence.
    pub fn target_index(&self, name: &str) -> Option<usize> {
        self.names[1].get(name).copied()
    }

    pub fn query_info(&self, name: &str) -> Option<&SeqInfo> {
        self.names[0].get(name).map(|&i| &self.sides[0][i].info)
    }

    pub fn target_info(&self, name: &str) -> Option<&SeqInfo> {
        self.names[1].get(name).map(|&i| &self.sides[1][i].info)
    }

    /// Bytes in the file, in its tail as stored, in its tail uncompressed,
    /// and in stored sequence letters.
    pub fn sizes(&self) -> (usize, usize, usize, u64) {
        (
            self.src.len() as usize,
            self.src.len() as usize - FOOTER_LEN - self.tail_start,
            self.tail_raw_len,
            self.letters_bytes,
        )
    }

    /// Bytes read from the file so far by a reader made with
    /// [`Reader::open`]. A reader that holds the file in memory reports the
    /// file's size.
    pub fn bytes_read(&self) -> u64 {
        self.src.bytes_read()
    }

    /// The codec, stored size, uncompressed size and `delta` byte of block `i`.
    pub fn block_sizes(&self, i: usize) -> Result<(u8, u64, u64, u8)> {
        let h = self.block_head(i)?;
        Ok((h.codec, h.stored_len as u64, h.raw_len, h.mask))
    }

    fn block_head(&self, i: usize) -> Result<BlockHead> {
        let b = self
            .blocks
            .get(i)
            .ok_or_else(|| Error::BadBlock(format!("no block {i}")))?;
        // A header is two bytes and three varints: 32 bytes at most.
        let room = self.tail_start as u64 - b.offset;
        let bytes = self.src.read(b.offset, room.min(32) as usize, "block header")?;
        let mut c = Cursor::new(&bytes, 0, bytes.len());
        let codec = c.u8("block codec")?;
        let mask = c.u8("block delta byte")?;
        if mask & !delta::KNOWN != 0 {
            return Err(Error::BadBlock(format!(
                "block {i} has unknown delta bits {mask:#04x}"
            )));
        }
        let n = c.uleb("block record count")?;
        let raw_len = c.uleb("block raw length")?;
        let stored_len = c.uleb("block stored length")?;
        if n != b.n_records {
            return Err(Error::BadBlock(format!(
                "block {i} holds {n} records but the index says {}",
                b.n_records
            )));
        }
        let left = room - c.pos() as u64;
        if raw_len > MAX_BLOCK_BYTES || stored_len > left {
            return Err(Error::BadBlock(format!(
                "block {i} has an impossible size (raw {raw_len}, stored {stored_len})"
            )));
        }
        if left - stored_len < 4 {
            return Err(Error::Truncated { what: "block checksum" });
        }
        Ok(BlockHead {
            codec,
            mask,
            raw_len,
            head_len: c.pos(),
            stored_len: stored_len as usize,
        })
    }

    /// The uncompressed bytes of block `i`, and its `delta` byte.
    fn block_raw(&self, i: usize) -> Result<(Vec<u8>, u8)> {
        let h = self.block_head(i)?;
        let covered = h.head_len + h.stored_len;
        let bytes = self.src.read(self.blocks[i].offset, covered + 4, "block")?;
        let crc = u32::from_le_bytes(bytes[covered..].try_into().unwrap());
        if crc != crc32(&[&bytes[..covered]]) {
            return Err(Error::BadBlock(format!("block {i} does not match its checksum")));
        }
        let stored = &bytes[h.head_len..covered];
        let raw = match h.codec {
            CODEC_NONE => stored.to_vec(),
            CODEC_ZSTD => decompress(stored, h.raw_len as usize)?,
            other => return Err(Error::UnsupportedCodec { codec: other }),
        };
        if raw.len() as u64 != h.raw_len {
            return Err(Error::BadBlock(format!(
                "block {i} decoded to {} bytes, not {}",
                raw.len(),
                h.raw_len
            )));
        }
        Ok((raw, h.mask))
    }

    /// All records of block `i`.
    pub fn block_records(&self, i: usize) -> Result<Vec<Record>> {
        let (raw, mask) = self.block_raw(i)?;
        let n = self.blocks[i].n_records;
        let mut out = Vec::with_capacity(n.min(1 << 20) as usize);
        let mut pos = 0;
        let mut prev = Lead::default();
        for _ in 0..n {
            let (r, next) = self.decode(&raw, pos, mask, &mut prev)?;
            out.push(r);
            pos = next;
        }
        if pos != raw.len() {
            return Err(Error::BadBlock(format!(
                "block {i} has {} bytes after its last record",
                raw.len() - pos
            )));
        }
        Ok(out)
    }

    /// Record number `n` (from 0). Only its block is read.
    pub fn record(&self, n: u64) -> Result<Record> {
        if n >= self.n_records {
            return Err(Error::BadBlock(format!(
                "no record {n}: the file holds {}",
                self.n_records
            )));
        }
        let i = self.blocks.partition_point(|b| b.first_record + b.n_records <= n);
        let (raw, mask) = self.block_raw(i)?;
        let mut pos = 0;
        let mut prev = Lead::default();
        // Of the records before the one wanted, only the leading fields are
        // decoded, since later records may be measured from them.
        for _ in 0..n - self.blocks[i].first_record {
            let (_, body_end) = read_lead(&raw, pos, mask, &mut prev)?;
            pos = body_end;
        }
        Ok(self.decode(&raw, pos, mask, &mut prev)?.0)
    }

    /// Every record in file order.
    pub fn records(&self) -> Records<'_> {
        Records {
            reader: self,
            block: 0,
            raw: Vec::new(),
            mask: 0,
            prev: Lead::default(),
            pos: 0,
            left: 0,
            done: false,
        }
    }

    fn decode(&self, raw: &[u8], pos: usize, mask: u8, prev: &mut Lead) -> Result<(Record, usize)> {
        let (mut c, body_end) = read_lead(raw, pos, mask, prev)?;
        let Lead { qidx, q_start, tidx, t_start } = *prev;
        let q_len = c.uleb("q_len")?;
        let t_len = c.uleb("t_len")?;
        let midx = c.uleb("midx")?;
        let fl = c.uleb("flags")?;
        if fl & !flags::KNOWN != 0 {
            return Err(Error::UnknownFlags { flags: fl });
        }
        let score = if fl & flags::HAS_SCORE == 0 {
            None
        } else if fl & flags::SCORE_INT != 0 {
            Some(c.zigzag_uleb("score")? as f32)
        } else {
            Some(c.f32_le("score")?)
        };
        let evalue = if fl & flags::HAS_EVAL != 0 {
            Some(c.f64_le("evalue")?)
        } else {
            None
        };
        let div_pm = if fl & flags::HAS_DIV != 0 {
            Some(c.u16_le("divergence")?)
        } else {
            None
        };
        let bit_score = if fl & flags::HAS_BITSCORE != 0 {
            Some(c.f32_le("bit_score")?)
        } else {
            None
        };
        let mut tags = Vec::new();
        if fl & flags::HAS_TAGS != 0 {
            let n = c.uleb("tag count")?;
            if n > c.remaining() as u64 {
                return Err(Error::Truncated { what: "tags" });
            }
            for _ in 0..n {
                let i = c.uleb("tag number")?;
                let (name, kind) = self.tags.get(i as usize).ok_or(Error::IndexOutOfRange {
                    table: "tags",
                    index: i,
                    len: self.tags.len(),
                })?;
                let value = match *kind {
                    TAG_INT => TagValue::Int(c.zigzag_uleb("tag value")?),
                    TAG_FLOAT => TagValue::Float(c.f32_le("tag value")?),
                    _ => TagValue::Text(read_string(&mut c, "tag value")?),
                };
                tags.push((name.clone(), value));
            }
        }
        let cigar = Cigar::decode(&mut c)?;
        if q_len == 0 || t_len == 0 || q_start == 0 || t_start == 0 {
            return Err(Error::InvalidRecord("zero-length span or start".into()));
        }
        let (Some(q_end), Some(t_end)) = (q_start.checked_add(q_len - 1), t_start.checked_add(t_len - 1))
        else {
            return Err(Error::InvalidRecord("coordinates overflow".into()));
        };
        let side = |which: usize, idx: u64, table: &'static str| {
            self.sides[which]
                .get(idx as usize)
                .map(|s| &s.info)
                .ok_or(Error::IndexOutOfRange {
                    table,
                    index: idx,
                    len: self.sides[which].len(),
                })
        };
        let (q, t) = (side(0, qidx, "queries")?, side(1, tidx, "targets")?);
        check_pair(q.alphabet, t.alphabet, fl & flags::ORIENT_C != 0)?;
        let rec = Record {
            query_id: q.name.clone(),
            target_id: t.name.clone(),
            query_start: q_start,
            query_end: q_end,
            target_start: t_start,
            target_end: t_end,
            orient_c: fl & flags::ORIENT_C != 0,
            target_circular: t.circular,
            scoring_system: Some(
                self.mats
                    .get(midx as usize)
                    .cloned()
                    .unwrap_or_else(|| UNKNOWN_SCORING_SYSTEM.to_string()),
            ),
            score,
            evalue,
            div_pm,
            bit_score,
            cigar: Some(cigar),
            tags,
        };
        Ok((rec, body_end))
    }

    /// Whether `rec` aligns a nucleotide sequence to a protein, and which way round.
    pub fn pair_kind(&self, rec: &Record) -> PairKind {
        let alphabet = |info: Option<&SeqInfo>| info.map(|i| i.alphabet).unwrap_or_default();
        pair_kind(
            alphabet(self.query_info(&rec.query_id)),
            alphabet(self.target_info(&rec.target_id)),
        )
    }

    /// The query sequences this file knows, as a source of letters and lengths.
    pub fn query_sequences(&self) -> Result<Sequences<'_>> {
        self.sequences(0)
    }

    /// The target sequences this file knows.
    pub fn target_sequences(&self) -> Result<Sequences<'_>> {
        self.sequences(1)
    }

    fn sequences(&self, which: usize) -> Result<Sequences<'_>> {
        let side = &self.sides[which];
        let mut loaded = HashMap::new();
        // A file in memory is checked whole here. One read from disk is
        // checked a sequence at a time, as each is first asked for.
        if matches!(self.src, Source::Memory(_)) {
            for (i, s) in side.iter().enumerate() {
                loaded.insert(i, Rc::new(self.letters(s)?));
            }
        }
        Ok(Sequences {
            reader: self,
            which,
            loaded: RefCell::new(loaded),
            stored: side.iter().filter(|s| s.letters.is_some()).count(),
            fallback: None,
        })
    }

    /// Locate and check the stored letters of one sequence.
    fn letters(&self, s: &Stored) -> Result<Letters<'_>> {
        let Some((at, n)) = s.letters else {
            return Ok(Letters::None);
        };
        let named = |e| match e {
            Error::InvalidSequence(m) => Error::InvalidSequence(format!("{}: {m}", s.info.name)),
            other => other,
        };
        // The stretch list has no stated size: read more until it parses.
        let mut list = None;
        let mut want = n.min(1 << 16);
        while s.info.partial && list.is_none() {
            let bytes = self.src.read(at as u64, want, "intervals")?;
            match read_intervals(&bytes) {
                Err(Error::Truncated { .. }) if want < n => want = n.min(want.saturating_mul(4)),
                Err(e) => return Err(named(e)),
                Ok(found) => list = Some(found),
            }
        }
        let skip = list.as_ref().map_or(0, |l| l.used);
        let (at, n) = (at + skip, n - skip);
        let whole = match (&self.src, s.info.alphabet == Alphabet::Nucleotide) {
            (Source::Memory(data), true) => {
                Whole::Nucleotide(SeqEntry::parse(&data[at..at + n]).map_err(named)?)
            }
            (Source::Memory(data), false) => Whole::Bytes(&data[at..at + n]),
            (src, true) => Whole::NucleotideAt(src, SeqAt::open(src, at as u64, n as u64).map_err(named)?),
            (src, false) => Whole::BytesAt(src, at as u64, n as u64),
        };
        let Some(list) = list else {
            return Ok(Letters::Whole(whole));
        };
        if s.info.length.is_some_and(|n| list.end > n) {
            return Err(named(Error::InvalidSequence(
                "stored stretches run past the sequence's length".into(),
            )));
        }
        if whole.len() != list.held {
            return Err(named(Error::InvalidSequence(format!(
                "intervals cover {} letters but {} are stored",
                list.held,
                whole.len()
            ))));
        }
        Ok(Letters::Partial(list.intervals, whole))
    }

    /// Rebuild the aligned rows of `rec`, whatever its alphabets.
    ///
    /// For a record between a nucleotide sequence and a protein the layout of
    /// the rows is given by the third value; otherwise it is `None` and the
    /// rows have one column per letter.
    pub fn reconstruct<Q: SequenceSource + ?Sized, T: SequenceSource + ?Sized>(
        &self,
        rec: &Record,
        query_src: &Q,
        target_src: &T,
    ) -> Result<(String, String, Option<RowUnit>)> {
        match self.pair_kind(rec) {
            PairKind::Same => {
                let (q, t) = rec.reconstruct(query_src, target_src)?;
                Ok((q, t, None))
            }
            kind => {
                let (q, t, unit) = reconstruct_translated(rec, kind, query_src, target_src)?;
                Ok((q, t, Some(unit)))
            }
        }
    }
}

/// Read a record's length prefix and its four leading fields, updating `prev`
/// to this record's values. Returns a cursor on the rest of the body and the
/// offset at which the body ends.
fn read_lead<'a>(
    raw: &'a [u8],
    pos: usize,
    mask: u8,
    prev: &mut Lead,
) -> Result<(Cursor<'a>, usize)> {
    let mut outer = Cursor::new(raw, pos, raw.len());
    let reclen = outer.uleb("record length")?;
    if reclen > outer.remaining() as u64 {
        return Err(Error::Truncated {
            what: "record body",
        });
    }
    let body_end = outer.pos() + reclen as usize;
    let mut c = Cursor::new(raw, outer.pos(), body_end);
    let field = |c: &mut Cursor<'a>, bit: u8, base: u64, what: &'static str| -> Result<u64> {
        if mask & bit == 0 {
            c.uleb(what)
        } else {
            Ok(base.wrapping_add(c.zigzag_uleb(what)? as u64))
        }
    };
    let qidx = field(&mut c, delta::QIDX, prev.qidx, "qidx")?;
    let q_base = if qidx == prev.qidx { prev.q_start } else { 0 };
    let q_start = field(&mut c, delta::Q_START, q_base, "q_start")?;
    let tidx = field(&mut c, delta::TIDX, prev.tidx, "tidx")?;
    let t_base = if tidx == prev.tidx { prev.t_start } else { 0 };
    let t_start = field(&mut c, delta::T_START, t_base, "t_start")?;
    *prev = Lead { qidx, q_start, tidx, t_start };
    Ok((c, body_end))
}

/// Iterator over all records of a version 1 file. Yields `Err` once, then stops.
pub struct Records<'a> {
    reader: &'a Reader,
    block: usize,
    raw: Vec<u8>,
    mask: u8,
    prev: Lead,
    pos: usize,
    left: u64,
    done: bool,
}

impl Iterator for Records<'_> {
    type Item = Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        while self.left == 0 {
            if self.block >= self.reader.blocks.len() {
                self.done = true;
                return None;
            }
            match self.reader.block_raw(self.block) {
                Ok((raw, mask)) => {
                    self.raw = raw;
                    self.mask = mask;
                    self.prev = Lead::default();
                    self.pos = 0;
                    self.left = self.reader.blocks[self.block].n_records;
                    self.block += 1;
                }
                Err(e) => {
                    self.done = true;
                    return Some(Err(e));
                }
            }
        }
        match self.reader.decode(&self.raw, self.pos, self.mask, &mut self.prev) {
            Ok((r, next)) => {
                self.pos = next;
                self.left -= 1;
                Some(Ok(r))
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}

/// Letters held end to end, in memory or at a place in the file.
enum Whole<'a> {
    Nucleotide(SeqEntry<'a>),
    Bytes(&'a [u8]),
    NucleotideAt(&'a Source, SeqAt),
    BytesAt(&'a Source, u64, u64),
}

impl Whole<'_> {
    fn len(&self) -> u64 {
        match self {
            Whole::Nucleotide(e) => e.len(),
            Whole::Bytes(b) => b.len() as u64,
            Whole::NucleotideAt(_, e) => e.len(),
            Whole::BytesAt(_, _, n) => *n,
        }
    }

    /// `count` letters from 0-based `at`.
    fn fetch(&self, id: &str, at: u64, count: u64) -> Result<Vec<u8>> {
        let named = |e| match e {
            Error::SpanMismatch(m) => Error::SpanMismatch(format!("{id}: {m}")),
            other => other,
        };
        if matches!(self, Whole::Bytes(_) | Whole::BytesAt(..)) && at + count > self.len() {
            return Err(Error::SpanMismatch(format!(
                "{id}:{}-{} is past the end of the sequence ({})",
                at + 1,
                at + count,
                self.len()
            )));
        }
        match self {
            Whole::Nucleotide(e) => e.fetch(at, count).map_err(named),
            Whole::NucleotideAt(src, e) => e.fetch(src, at, count).map_err(named),
            Whole::Bytes(b) => Ok(b[at as usize..(at + count) as usize].to_vec()),
            Whole::BytesAt(src, base, _) => {
                Ok(src.read(base + at, count as usize, "stored letters")?.into_owned())
            }
        }
    }
}

/// One stored stretch of a partly stored sequence: where it starts (0-based),
/// its length, and how many stored letters come before it.
struct Interval {
    start: u64,
    len: u64,
    held: u64,
}

/// The stretch list at the start of a partly stored sequence's entry.
struct IntervalList {
    intervals: Vec<Interval>,
    /// Bytes the list takes.
    used: usize,
    /// Where the last stretch ends.
    end: u64,
    /// Letters in all stretches.
    held: u64,
}

fn read_intervals(bytes: &[u8]) -> Result<IntervalList> {
    let mut c = Cursor::new(bytes, 0, bytes.len());
    let count = c.uleb("interval count")?;
    if count > c.remaining() as u64 {
        return Err(Error::Truncated { what: "intervals" });
    }
    let mut intervals = Vec::new();
    let (mut end, mut held) = (0u64, 0u64);
    for _ in 0..count {
        let gap = c.uleb("interval gap")?;
        let len = c.uleb("interval length")?;
        let start = end.checked_add(gap);
        let stop = start.and_then(|s| s.checked_add(len));
        let (Some(start), Some(stop)) = (start, stop) else {
            return Err(Error::InvalidSequence("interval overflows".into()));
        };
        intervals.push(Interval { start, len, held });
        held += len;
        end = stop;
    }
    Ok(IntervalList { intervals, used: c.pos(), end, held })
}

enum Letters<'a> {
    None,
    Whole(Whole<'a>),
    Partial(Vec<Interval>, Whole<'a>),
}

/// One side's sequences from a version 1 file, as a [`SequenceSource`].
///
/// Lengths come from the file's table when it has them. Letters come from
/// the file when stored, otherwise from the fallback given with
/// [`Sequences::or`].
pub struct Sequences<'a> {
    reader: &'a Reader,
    which: usize,
    /// By index into the sequence table.
    loaded: RefCell<HashMap<usize, Rc<Letters<'a>>>>,
    stored: usize,
    fallback: Option<&'a dyn SequenceSource>,
}

impl<'a> Sequences<'a> {
    pub fn or(mut self, fallback: &'a dyn SequenceSource) -> Self {
        self.fallback = Some(fallback);
        self
    }

    /// Number of sequences whose letters are stored in the file.
    pub fn stored(&self) -> usize {
        self.stored
    }

    /// The table entry of `id` and its letters, read on first use.
    fn entry(&self, id: &str) -> Result<Option<(&'a SeqInfo, Rc<Letters<'a>>)>> {
        let reader = self.reader;
        let Some(&i) = reader.names[self.which].get(id) else {
            return Ok(None);
        };
        let stored = &reader.sides[self.which][i];
        if let Some(l) = self.loaded.borrow().get(&i) {
            return Ok(Some((&stored.info, l.clone())));
        }
        let l = Rc::new(reader.letters(stored)?);
        self.loaded.borrow_mut().insert(i, l.clone());
        Ok(Some((&stored.info, l)))
    }

    /// The stored stretches of a partly stored sequence, as 1-based closed
    /// spans. `None` for a sequence stored whole or not at all, and for one
    /// whose entry cannot be read.
    pub fn stretches(&self, id: &str) -> Option<Vec<(u64, u64)>> {
        match &*self.entry(id).ok()??.1 {
            Letters::Partial(intervals, _) => {
                Some(intervals.iter().map(|iv| (iv.start + 1, iv.start + iv.len)).collect())
            }
            _ => None,
        }
    }
}

impl SequenceSource for Sequences<'_> {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let entry = self.entry(id)?;
        let letters = entry.as_ref().map_or(&Letters::None, |e| &*e.1);
        if start == 0 || end < start {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} is not a 1-based closed span"
            )));
        }
        let protein =
            |w: &Whole<'_>| matches!(w, Whole::Bytes(_) | Whole::BytesAt(..)) && strand == Strand::Minus;
        let mut out = match letters {
            Letters::None => {
                return match self.fallback {
                    Some(f) => f.get(id, start, end, strand),
                    None => Err(Error::SequenceNotStored { id: id.to_string() }),
                }
            }
            Letters::Whole(w) | Letters::Partial(_, w) if protein(w) => {
                return Err(Error::InvalidRecord(format!(
                    "{id} is a protein and has no minus strand"
                )));
            }
            Letters::Whole(w) => w.fetch(id, start - 1, end - start + 1)?,
            Letters::Partial(intervals, w) => {
                // The stretch that starts at or before the span must hold all of it.
                let i = intervals.partition_point(|iv| iv.start < start);
                match i.checked_sub(1).map(|i| &intervals[i]) {
                    Some(iv) if end <= iv.start + iv.len => {
                        w.fetch(id, iv.held + (start - 1 - iv.start), end - start + 1)?
                    }
                    _ => {
                        return match self.fallback {
                            Some(f) => f.get(id, start, end, strand),
                            None => Err(Error::SpanMismatch(format!(
                                "{id}:{start}-{end} is not inside a stored stretch of the sequence"
                            ))),
                        }
                    }
                }
            }
        };
        if strand == Strand::Minus {
            out.reverse();
            for b in &mut out {
                *b = complement(*b);
            }
        }
        Ok(String::from_utf8(out).expect("stored letters are ASCII"))
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        let known = match self.reader.names[self.which].get(id) {
            Some(&i) => self.reader.sides[self.which][i].info.length,
            None => None,
        };
        if known.is_some() {
            return Ok(known);
        }
        match self.entry(id)?.as_ref().map(|e| &*e.1) {
            Some(Letters::Whole(w)) => Ok(Some(w.len())),
            _ => match self.fallback {
                Some(f) => f.sequence_len(id),
                None => Ok(None),
            },
        }
    }
}

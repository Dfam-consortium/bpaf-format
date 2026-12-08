//! BPAF — Binary Pairwise Alignment Format, version 0.
//!
//! A Rust implementation of the on-disk specification in `docs/bpaf-format-v0.md`,
//! interoperable with the Python codec in RMSK-Proto (`telib/formats/bpaf.py`).
//!
//! BPAF stores pairwise alignments as coordinates plus a compact CIGAR, with query,
//! target, and scoring-system names interned into three string tables. Sequence
//! letters are not stored by default; aligned rows are reconstructed on demand
//! from the original sequences via [`Record::reconstruct`]. The optional
//! `EXT_SEQUENCES` extension embeds sequences in the file: write them with
//! [`Writer::with_sequences`] and read them back with
//! [`Reader::query_sequences`] and [`Reader::target_sequences`].
//!
//! ```
//! use bpaf_format::{Cigar, Reader, Record, encode_to_vec};
//!
//! let cigar = Cigar::from_aligned("ACGT--ACGT", "ACGTTTAC-T")?;
//! // 8 ungapped query letters, 9 ungapped target letters
//! let mut rec = Record::new("chr1", "AluY", 1, 8, 100, 108, false, cigar);
//! rec.score = Some(1234.0);
//! rec.scoring_system = Some("20p43g.matrix".into());
//!
//! let bytes = encode_to_vec([&rec])?;
//! let reader = Reader::from_slice(&bytes)?;
//! let decoded: Vec<Record> = reader.records().collect::<Result<_, _>>()?;
//! assert_eq!(decoded[0].query_id, "chr1");
//! assert_eq!(decoded[0].cigar.as_ref().unwrap().to_string(), "4M2I2M1D1M");
//! # Ok::<(), bpaf_format::Error>(())
//! ```

#![forbid(unsafe_code)]

mod cigar;
mod crc32;
mod error;
mod md5;
mod reader;
mod record;
mod seq;
mod source;
pub mod translate;
pub mod v1;
mod varint;
mod writer;

pub use cigar::{Cigar, Pair, Reference};
pub use error::{Error, Result};
pub use md5::{hex, sequence_md5, SequenceMd5};
pub use reader::{Reader, Records, Tables};
pub use record::{flags, Record, SequenceSource, Strand, TagValue, UNKNOWN_SCORING_SYSTEM};
pub use seq::{complement, encode_sequence, EmbeddedSequences, SeqEntry};
pub use varint::{unzigzag, zigzag};
pub use writer::{encode_to_path, encode_to_vec, Writer};

/// File signature. The trailing `\x01` is part of the signature, not the version.
pub const MAGIC: &[u8; 5] = b"BPAF\x01";

/// Format version implemented by this crate.
pub const VERSION: u8 = 0;

/// Extensions bitfield written by [`Writer::new`]: no extension data.
pub const EXTENSIONS: u8 = 0;

/// Header `extensions` bit: the `qseqs` and `tseqs` sequence-letter tables
/// follow `mats` (spec §6.2). Written by [`Writer::with_sequences`].
pub const EXT_SEQUENCES: u8 = 0x01;

/// Every extension bit this crate reads.
pub const KNOWN_EXTENSIONS: u8 = EXT_SEQUENCES;

/// `MAGIC` + `version` + `extensions`.
pub const HEADER_LEN: usize = MAGIC.len() + 2;

/// `tables_start` (u64 LE) + trailing `MAGIC`.
pub const FOOTER_LEN: usize = 8 + MAGIC.len();

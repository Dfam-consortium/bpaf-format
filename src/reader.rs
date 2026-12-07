//! BPAF reader (spec §8).
//!
//! The footer walk-back means the whole file must be addressable, so a reader is
//! built over a byte buffer. Use [`Reader::from_slice`] to borrow bytes you already
//! hold (e.g. an mmap) and avoid a copy.

use std::borrow::Cow;
use std::collections::HashMap;
use std::io::Read;
use std::path::Path;

use crate::cigar::Cigar;
use crate::error::{Error, Result};
use crate::record::{flags, Record, UNKNOWN_SCORING_SYSTEM};
use crate::seq::{EmbeddedSequences, SeqEntry};
use crate::varint::Cursor;
use crate::{EXT_SEQUENCES, FOOTER_LEN, HEADER_LEN, KNOWN_EXTENSIONS, MAGIC, VERSION};

/// The three interned string tables (spec §6.1).
#[derive(Debug, Clone, Default)]
pub struct Tables {
    pub qids: Vec<String>,
    pub tids: Vec<String>,
    pub mats: Vec<String>,
}

pub struct Reader<'a> {
    data: Cow<'a, [u8]>,
    version: u8,
    extensions: u8,
    tables_start: usize,
    tables: Tables,
    /// Byte range of each `qseqs` / `tseqs` entry; empty when the file has no
    /// sequence tables. A zero-length range is an entry that is not stored.
    qseqs: Vec<(usize, usize)>,
    tseqs: Vec<(usize, usize)>,
}

impl Reader<'static> {
    pub fn from_path(path: impl AsRef<Path>) -> Result<Self> {
        Reader::from_vec(std::fs::read(path)?)
    }

    pub fn from_reader<R: Read>(mut r: R) -> Result<Self> {
        let mut buf = Vec::new();
        r.read_to_end(&mut buf)?;
        Reader::from_vec(buf)
    }

    pub fn from_vec(data: Vec<u8>) -> Result<Self> {
        Reader::build(Cow::Owned(data))
    }
}

impl<'a> Reader<'a> {
    pub fn from_slice(data: &'a [u8]) -> Result<Self> {
        Reader::build(Cow::Borrowed(data))
    }

    fn build(data: Cow<'a, [u8]>) -> Result<Self> {
        let len = data.len();
        if len < HEADER_LEN + FOOTER_LEN {
            return Err(Error::TooShort { len });
        }
        if !data.starts_with(MAGIC) || &data[len - MAGIC.len()..] != MAGIC {
            return Err(Error::BadMagic);
        }

        let version = data[MAGIC.len()];
        if version != VERSION {
            return Err(Error::UnsupportedVersion {
                found: version,
                supported: VERSION,
            });
        }
        // Unknown `extensions` bits are not fatal (spec §7.2).
        let extensions = data[MAGIC.len() + 1];

        let off = len - FOOTER_LEN;
        let tables_start = u64::from_le_bytes(data[off..off + 8].try_into().unwrap());
        if tables_start < HEADER_LEN as u64 || tables_start > (len - FOOTER_LEN) as u64 {
            return Err(Error::BadTablesStart { tables_start, len });
        }
        let tables_start = tables_start as usize;

        let mut c = Cursor::new(&data, tables_start, len - FOOTER_LEN);
        let tables = Tables {
            qids: read_table(&mut c, "qids")?,
            tids: read_table(&mut c, "tids")?,
            mats: read_table(&mut c, "mats")?,
        };
        let (qseqs, tseqs) = if extensions & EXT_SEQUENCES != 0 {
            (
                read_seq_table(&mut c, "qseqs", tables.qids.len())?,
                read_seq_table(&mut c, "tseqs", tables.tids.len())?,
            )
        } else {
            (Vec::new(), Vec::new())
        };

        Ok(Reader {
            data,
            version,
            extensions,
            tables_start,
            tables,
            qseqs,
            tseqs,
        })
    }

    pub fn version(&self) -> u8 {
        self.version
    }

    /// Raw `extensions` bitfield. See spec §7.2 for the defined bits.
    pub fn extensions(&self) -> u8 {
        self.extensions
    }

    /// True if an extension bit this crate does not implement is set. Its data
    /// is skipped (spec §7.2).
    pub fn has_unknown_extensions(&self) -> bool {
        self.extensions & !KNOWN_EXTENSIONS != 0
    }

    /// True if the file has the `qseqs` and `tseqs` tables (spec §6.2). Any one
    /// entry may still be "not stored".
    pub fn has_sequences(&self) -> bool {
        self.extensions & EXT_SEQUENCES != 0
    }

    /// The stored query sequences, as a source for [`Record::reconstruct`].
    /// Every stored entry is validated here, once.
    pub fn query_sequences(&self) -> Result<EmbeddedSequences<'_>> {
        self.embedded(&self.tables.qids, &self.qseqs)
    }

    /// The stored target sequences, as a source for [`Record::reconstruct`].
    /// Every stored entry is validated here, once.
    pub fn target_sequences(&self) -> Result<EmbeddedSequences<'_>> {
        self.embedded(&self.tables.tids, &self.tseqs)
    }

    fn embedded<'s>(
        &'s self,
        ids: &'s [String],
        ranges: &[(usize, usize)],
    ) -> Result<EmbeddedSequences<'s>> {
        let mut entries = HashMap::new();
        for (id, &(start, len)) in ids.iter().zip(ranges) {
            if len > 0 {
                let entry = SeqEntry::parse(&self.data[start..start + len]).map_err(|e| match e {
                    crate::Error::InvalidSequence(m) => {
                        crate::Error::InvalidSequence(format!("{id}: {m}"))
                    }
                    other => other,
                })?;
                entries.insert(id.as_str(), entry);
            }
        }
        Ok(EmbeddedSequences::new(entries))
    }

    pub fn tables(&self) -> &Tables {
        &self.tables
    }

    pub fn bytes(&self) -> &[u8] {
        &self.data
    }

    /// Iterate decoded records.
    pub fn records(&self) -> Records<'_> {
        Records {
            data: &self.data,
            pos: HEADER_LEN,
            end: self.tables_start,
            tables: &self.tables,
            done: false,
        }
    }

    /// Count records by walking length prefixes without decoding bodies.
    pub fn count_records(&self) -> Result<u64> {
        let mut n = 0u64;
        let mut c = Cursor::new(&self.data, HEADER_LEN, self.tables_start);
        while c.remaining() > 0 {
            let reclen = c.uleb("record length")?;
            if reclen > c.remaining() as u64 {
                return Err(Error::Truncated {
                    what: "record body",
                });
            }
            c.set_pos(c.pos() + reclen as usize);
            n += 1;
        }
        Ok(n)
    }
}

/// Walk one sequence-letter table (spec §6.2), noting where each entry lies.
fn read_seq_table(
    c: &mut Cursor<'_>,
    name: &'static str,
    ids: usize,
) -> Result<Vec<(usize, usize)>> {
    let count = c.uleb("sequence table count")?;
    if count != ids as u64 {
        return Err(Error::BadSequenceTable {
            table: name,
            entries: count,
            ids,
        });
    }
    let mut out = Vec::with_capacity(ids);
    for _ in 0..count {
        let n = c.uleb("sequence entry length")?;
        if n > c.remaining() as u64 {
            return Err(Error::Truncated {
                what: "sequence entry",
            });
        }
        out.push((c.pos(), n as usize));
        c.take(n as usize, "sequence entry")?;
    }
    Ok(out)
}

fn read_table(c: &mut Cursor<'_>, name: &'static str) -> Result<Vec<String>> {
    let count = c.uleb("table count")?;
    // Every entry costs >= 1 byte, so a hostile count cannot force a huge alloc.
    if count > c.remaining() as u64 {
        return Err(Error::Truncated {
            what: "table entries",
        });
    }
    let mut out = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let n = c.uleb("string length")?;
        if n > c.remaining() as u64 {
            return Err(Error::Truncated {
                what: "string bytes",
            });
        }
        let bytes = c.take(n as usize, "string bytes")?;
        let s = std::str::from_utf8(bytes).map_err(|_| Error::InvalidUtf8 { table: name })?;
        out.push(s.to_string());
    }
    Ok(out)
}

/// Iterator over the record stream. Yields `Err` at most once, then stops.
pub struct Records<'a> {
    data: &'a [u8],
    pos: usize,
    end: usize,
    tables: &'a Tables,
    done: bool,
}

impl Iterator for Records<'_> {
    type Item = Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done || self.pos >= self.end {
            return None;
        }
        match decode_record(self.data, self.pos, self.end, self.tables) {
            Ok((rec, next)) => {
                self.pos = next;
                Some(Ok(rec))
            }
            Err(e) => {
                self.done = true;
                Some(Err(e))
            }
        }
    }
}

fn lookup(table: &[String], idx: u64, name: &'static str) -> Result<String> {
    table
        .get(idx as usize)
        .cloned()
        .ok_or(Error::IndexOutOfRange {
            table: name,
            index: idx,
            len: table.len(),
        })
}

fn decode_record(data: &[u8], pos: usize, end: usize, tables: &Tables) -> Result<(Record, usize)> {
    let mut outer = Cursor::new(data, pos, end);
    let reclen = outer.uleb("record length")?;
    if reclen > outer.remaining() as u64 {
        return Err(Error::Truncated {
            what: "record body",
        });
    }
    let body_start = outer.pos();
    let body_end = body_start + reclen as usize;

    let mut c = Cursor::new(data, body_start, body_end);

    let qidx = c.uleb("qidx")?;
    let tidx = c.uleb("tidx")?;
    let q_start = c.uleb("q_start")?;
    let q_len = c.uleb("q_len")?;
    let t_start = c.uleb("t_start")?;
    let t_len = c.uleb("t_len")?;
    let midx = c.uleb("midx")?;

    let fl = c.u8("flags")?;
    if fl & flags::RESERVED != 0 {
        return Err(Error::ReservedFlagBits { flags: fl });
    }

    let score = if fl & flags::HAS_SCORE != 0 {
        Some(c.f32_le("score")?)
    } else {
        None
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

    let cigar = Cigar::decode(&mut c)?;

    if c.pos() > body_end {
        return Err(Error::RecordOverrun {
            reclen: reclen as usize,
            consumed: c.pos() - body_start,
        });
    }
    // Unconsumed trailing bytes inside the body are tolerated (spec §7.2).

    if q_len == 0 || t_len == 0 {
        return Err(Error::InvalidRecord("zero-length span".into()));
    }

    // `midx` is tolerated out of range for forward compatibility with writers that
    // omit a scoring system; a bad `qidx`/`tidx` is fatal.
    let scoring_system = tables
        .mats
        .get(midx as usize)
        .cloned()
        .unwrap_or_else(|| UNKNOWN_SCORING_SYSTEM.to_string());

    let rec = Record {
        query_id: lookup(&tables.qids, qidx, "qids")?,
        target_id: lookup(&tables.tids, tidx, "tids")?,
        query_start: q_start,
        query_end: q_start + q_len - 1,
        target_start: t_start,
        target_end: t_start + t_len - 1,
        orient_c: fl & flags::ORIENT_C != 0,
        target_circular: fl & flags::TARGET_CIRCULAR != 0,
        scoring_system: Some(scoring_system),
        score,
        evalue,
        div_pm,
        bit_score,
        cigar: Some(cigar),
        tags: Vec::new(),
    };

    Ok((rec, body_end))
}

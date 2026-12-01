//! BPAF writer.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::error::{Error, Result};
use crate::record::{flags, Record, UNKNOWN_SCORING_SYSTEM};
use crate::varint::put_uleb;
use crate::{EXTENSIONS, MAGIC, VERSION};

#[derive(Default)]
struct Interner {
    index: HashMap<String, u64>,
    strings: Vec<String>,
}

impl Interner {
    fn intern(&mut self, s: &str) -> u64 {
        if let Some(&i) = self.index.get(s) {
            return i;
        }
        let i = self.strings.len() as u64;
        self.index.insert(s.to_string(), i);
        self.strings.push(s.to_string());
        i
    }
}

/// Streams records out, interning identifiers, then writes the tables and footer.
///
/// [`Writer::finish`] **must** be called; dropping the writer without it leaves a
/// headerless-looking, unreadable file.
pub struct Writer<W: Write> {
    sink: W,
    written: u64,
    qids: Interner,
    tids: Interner,
    mats: Interner,
    scratch: Vec<u8>,
    check_spans: bool,
}

impl Writer<BufWriter<File>> {
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        Writer::new(BufWriter::new(File::create(path)?))
    }
}

impl<W: Write> Writer<W> {
    /// Writes the 7-byte header immediately.
    pub fn new(sink: W) -> Result<Self> {
        let mut w = Writer {
            sink,
            written: 0,
            qids: Interner::default(),
            tids: Interner::default(),
            mats: Interner::default(),
            scratch: Vec::with_capacity(64),
            check_spans: true,
        };
        w.raw(MAGIC)?;
        w.raw(&[VERSION, EXTENSIONS])?;
        Ok(w)
    }

    /// Verify each record's CIGAR against its coordinates before writing (default `true`).
    pub fn check_spans(mut self, yes: bool) -> Self {
        self.check_spans = yes;
        self
    }

    fn raw(&mut self, b: &[u8]) -> Result<()> {
        self.sink.write_all(b)?;
        self.written += b.len() as u64;
        Ok(())
    }

    pub fn write_record(&mut self, r: &Record) -> Result<()> {
        let cigar = r
            .cigar
            .as_ref()
            .ok_or_else(|| Error::InvalidRecord("record has no cigar".into()))?;
        r.validate_coords()?;
        if self.check_spans {
            r.validate_spans()?;
        }

        let qidx = self.qids.intern(&r.query_id);
        let tidx = self.tids.intern(&r.target_id);
        let midx = self.mats.intern(
            r.scoring_system
                .as_deref()
                .unwrap_or(UNKNOWN_SCORING_SYSTEM),
        );

        let mut body = std::mem::take(&mut self.scratch);
        body.clear();

        put_uleb(qidx, &mut body);
        put_uleb(tidx, &mut body);
        put_uleb(r.query_start, &mut body);
        put_uleb(r.query_len(), &mut body);
        put_uleb(r.target_start, &mut body);
        put_uleb(r.target_len(), &mut body);
        put_uleb(midx, &mut body);

        let mut fl = 0u8;
        if r.orient_c {
            fl |= flags::ORIENT_C;
        }
        if r.target_circular {
            fl |= flags::TARGET_CIRCULAR;
        }
        if r.score.is_some() {
            fl |= flags::HAS_SCORE;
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
        body.push(fl);

        // Optional fields, ascending bit order (spec §4.3).
        if let Some(v) = r.score {
            body.extend_from_slice(&v.to_le_bytes());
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

        cigar.encode(&mut body);

        let mut prefix = Vec::with_capacity(5);
        put_uleb(body.len() as u64, &mut prefix);
        self.raw(&prefix)?;
        self.raw(&body)?;

        self.scratch = body;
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

    /// Write the string tables and footer, flush, and return the sink.
    pub fn finish(mut self) -> Result<W> {
        let tables_start = self.written;

        let tables = [
            std::mem::take(&mut self.qids.strings),
            std::mem::take(&mut self.tids.strings),
            std::mem::take(&mut self.mats.strings),
        ];
        for strings in &tables {
            let mut buf = Vec::new();
            put_uleb(strings.len() as u64, &mut buf);
            for s in strings {
                put_uleb(s.len() as u64, &mut buf);
                buf.extend_from_slice(s.as_bytes());
            }
            self.raw(&buf)?;
        }

        self.raw(&tables_start.to_le_bytes())?;
        self.raw(MAGIC)?;
        self.sink.flush()?;
        Ok(self.sink)
    }
}

/// Encode records into a `Vec<u8>`.
pub fn encode_to_vec<'r, I: IntoIterator<Item = &'r Record>>(records: I) -> Result<Vec<u8>> {
    let mut w = Writer::new(Vec::new())?;
    w.write_records(records)?;
    w.finish()
}

/// Encode records to a file path.
pub fn encode_to_path<'r, I: IntoIterator<Item = &'r Record>>(
    path: impl AsRef<Path>,
    records: I,
) -> Result<()> {
    let mut w = Writer::create(path)?;
    w.write_records(records)?;
    w.finish()?;
    Ok(())
}

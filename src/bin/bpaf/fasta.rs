//! A FASTA file held in memory, as a source of sequence letters.

use std::collections::HashMap;

use bpaf_format::{complement, Error, Result, SequenceSource, Strand};

pub struct Fasta(pub HashMap<String, Vec<u8>>);

impl Fasta {
    /// Names are the header text up to the first white space.
    /// Lines that start with `;` are comments, and white space is not sequence.
    pub fn load(path: &str) -> std::io::Result<Fasta> {
        let text = std::fs::read(path)?;
        let mut seqs = HashMap::new();
        let mut name: Option<String> = None;
        let mut seq = Vec::new();
        for line in text.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            if let Some(header) = line.strip_prefix(b">") {
                if let Some(n) = name.take() {
                    seqs.insert(n, std::mem::take(&mut seq));
                }
                let header = String::from_utf8_lossy(header);
                name = Some(header.split_whitespace().next().unwrap_or("").to_string());
            } else if name.is_some() && line.first() != Some(&b';') {
                seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
            }
        }
        if let Some(n) = name {
            seqs.insert(n, seq);
        }
        Ok(Fasta(seqs))
    }
}

impl SequenceSource for Fasta {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SequenceNotStored { id: id.to_string() })?;
        if start == 0 || end < start || end > seq.len() as u64 {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} is outside the sequence (length {})",
                seq.len()
            )));
        }
        let sub = &seq[start as usize - 1..end as usize];
        let bytes: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        String::from_utf8(bytes)
            .map_err(|_| Error::SpanMismatch(format!("{id} holds bytes that are not ASCII")))
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        Ok(self.0.get(id).map(|s| s.len() as u64))
    }
}

/// A source with no sequences.
pub struct Nothing;

impl SequenceSource for Nothing {
    fn get(&self, id: &str, _: u64, _: u64, _: Strand) -> Result<String> {
        Err(Error::SequenceNotStored { id: id.to_string() })
    }
}

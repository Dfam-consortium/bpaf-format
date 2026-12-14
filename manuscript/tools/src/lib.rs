use std::collections::HashMap;
use bpaf_format::{complement, Error, Result, SequenceSource, Strand};

pub struct Fasta(pub HashMap<String, Vec<u8>>, pub Vec<String>);
impl Fasta {
    pub fn load(path: &str) -> Fasta {
        let text = std::fs::read(path).unwrap();
        let mut m = HashMap::new();
        let mut order = Vec::new();
        let mut name = String::new();
        let mut seq = Vec::new();
        for line in text.split(|&b| b == b'\n') {
            if line.first() == Some(&b'>') {
                if !name.is_empty() { m.insert(name.clone(), std::mem::take(&mut seq)); }
                name = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
                order.push(name.clone());
            } else if line.first() != Some(&b';') {
                seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
            }
        }
        if !name.is_empty() { m.insert(name, seq); }
        Fasta(m, order)
    }
}
impl SequenceSource for Fasta {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self.0.get(id).ok_or_else(|| Error::SpanMismatch(format!("no sequence named {id}")))?;
        if end as usize > seq.len() { return Err(Error::SpanMismatch(format!("{id}:{start}-{end} past end {}", seq.len()))); }
        let sub = &seq[start as usize - 1..end as usize];
        let b: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        Ok(String::from_utf8(b).unwrap())
    }
    fn sequence_len(&self, id: &str) -> Result<Option<u64>> { Ok(self.0.get(id).map(|s| s.len() as u64)) }
}

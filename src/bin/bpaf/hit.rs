//! One alignment as read from a text format, before it is written as BPAF.

use bpaf_format::v1::Alphabet;
use bpaf_format::Record;

pub struct Hit {
    pub rec: Record,
    /// The aligned rows as the source file shows them.
    pub q_row: String,
    pub t_row: String,
    pub q_alphabet: Alphabet,
    pub t_alphabet: Alphabet,
    /// Whole-sequence lengths, when the source file states them.
    pub q_len: Option<u64>,
    pub t_len: Option<u64>,
}

/// What a parser reports when it is done.
#[derive(Default)]
pub struct ParseStats {
    pub hits: u64,
    pub skipped: u64,
    /// The first few reasons for skipping.
    pub messages: Vec<String>,
}

impl ParseStats {
    pub fn skip(&mut self, why: String) {
        self.skipped += 1;
        if self.messages.len() < 10 {
            self.messages.push(why);
        }
    }
}

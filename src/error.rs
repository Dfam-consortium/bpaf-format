use std::fmt;

pub type Result<T> = std::result::Result<T, Error>;

#[derive(Debug)]
pub enum Error {
    Io(std::io::Error),

    /// Leading or trailing `MAGIC` signature is absent.
    BadMagic,
    /// File is smaller than a header plus a footer.
    TooShort {
        len: usize,
    },
    /// `version` byte names a layout this reader does not implement.
    UnsupportedVersion {
        found: u8,
        supported: u8,
    },
    /// Footer `tables_start` is outside `[HEADER_LEN, len - FOOTER_LEN]`.
    BadTablesStart {
        tables_start: u64,
        len: usize,
    },

    /// Ran off the end of the buffer while decoding `what`.
    Truncated {
        what: &'static str,
    },
    /// A ULEB128 varint encodes a value wider than 64 bits.
    VarintOverflow,
    /// A record body declared a length shorter than its own fields.
    RecordOverrun {
        reclen: usize,
        consumed: usize,
    },
    /// Bits 6-7 of the `flags` byte must be zero in version 0.
    ReservedFlagBits {
        flags: u8,
    },
    /// A table index in a record body points past the end of its table.
    IndexOutOfRange {
        table: &'static str,
        index: u64,
        len: usize,
    },
    /// A string-table entry is not valid UTF-8.
    InvalidUtf8 {
        table: &'static str,
    },

    /// A record could not be written because it is internally inconsistent.
    InvalidRecord(String),
    /// The CIGAR's ungapped span lengths disagree with the record coordinates,
    /// or with the sequence letters supplied for reconstruction.
    SpanMismatch(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Io(e) => write!(f, "BPAF: i/o error: {e}"),
            Error::BadMagic => write!(f, "BPAF: invalid file signature"),
            Error::TooShort { len } => {
                write!(f, "BPAF: file too short to be valid ({len} bytes)")
            }
            Error::UnsupportedVersion { found, supported } => write!(
                f,
                "BPAF: unsupported format version {found} (this reader supports {supported})"
            ),
            Error::BadTablesStart { tables_start, len } => write!(
                f,
                "BPAF: invalid tables_start offset {tables_start} for a {len}-byte file"
            ),
            Error::Truncated { what } => write!(f, "BPAF: truncated input while reading {what}"),
            Error::VarintOverflow => write!(f, "BPAF: varint does not fit in 64 bits"),
            Error::RecordOverrun { reclen, consumed } => write!(
                f,
                "BPAF: record body consumed {consumed} bytes but declared only {reclen}"
            ),
            Error::ReservedFlagBits { flags } => write!(
                f,
                "BPAF: reserved flag bits set in flags byte {flags:#04x} (must be 0 in version 0)"
            ),
            Error::IndexOutOfRange { table, index, len } => write!(
                f,
                "BPAF: {table} index {index} out of range ({len} entries)"
            ),
            Error::InvalidUtf8 { table } => write!(f, "BPAF: invalid UTF-8 in {table} table"),
            Error::InvalidRecord(m) => write!(f, "BPAF: invalid record: {m}"),
            Error::SpanMismatch(m) => write!(f, "BPAF reconstruction mismatch: {m}"),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Error::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

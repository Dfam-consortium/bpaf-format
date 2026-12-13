//! Zstandard compression and decompression, written in Rust with no C code.
//!
//! The format is the one described in RFC 8878, so frames written here are
//! read by any Zstandard decoder and the reverse.
//!
//! ```
//! let data = b"an example, an example, an example".repeat(10);
//! let packed = rusted_zstd::compress(&data, 3);
//! let back = rusted_zstd::decompress(&packed, data.len()).unwrap();
//! assert_eq!(back, data);
//! ```

mod bits;
mod decode;
mod encode;
mod fse;
mod huf;
mod xxh;

pub use decode::Decompressor;
pub use encode::{compress, Compressor};
#[cfg(feature = "prof")]
pub use decode::{PAR_PROF, PROF};
#[cfg(feature = "prof")]
pub use huf::HPROF;
pub use xxh::xxh64;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// The input ends before the frame does.
    Truncated,
    /// The input does not start with a Zstandard frame.
    BadMagic,
    /// The input is not a valid frame; the text says what was wrong.
    Corrupt(&'static str),
    /// The decompressed data does not fit in the space given.
    OutputTooSmall,
    /// The frame is valid but uses something this crate does not handle.
    Unsupported(&'static str),
    /// The content does not match the frame's checksum.
    ChecksumMismatch,
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Error::Truncated => write!(f, "input is truncated"),
            Error::BadMagic => write!(f, "not a Zstandard frame"),
            Error::Corrupt(what) => write!(f, "corrupt frame: {what}"),
            Error::OutputTooSmall => write!(f, "output does not fit"),
            Error::Unsupported(what) => write!(f, "not supported: {what}"),
            Error::ChecksumMismatch => write!(f, "content checksum does not match"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = core::result::Result<T, Error>;

/// Decompresses every frame in `src`. `capacity` is the most the result may
/// hold.
pub fn decompress(src: &[u8], capacity: usize) -> Result<Vec<u8>> {
    Decompressor::new().decompress(src, capacity)
}

/// Decompresses every frame in `src` into `dst`. Returns the bytes written.
pub fn decompress_into(src: &[u8], dst: &mut [u8]) -> Result<usize> {
    Decompressor::new().decompress_into(src, dst)
}

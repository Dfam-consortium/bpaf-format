//! Where a reader's bytes come from: a buffer in memory, or a file read a
//! piece at a time.

use std::borrow::Cow;
use std::fs::File;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::error::{Error, Result};

pub(crate) enum Source {
    Memory(Vec<u8>),
    File {
        file: FileAt,
        len: u64,
        /// Bytes read so far.
        read: AtomicU64,
    },
}

impl Source {
    pub(crate) fn open(file: File) -> Result<Source> {
        let len = file.metadata()?.len();
        Ok(Source::File {
            file: FileAt::new(file),
            len,
            read: AtomicU64::new(0),
        })
    }

    pub(crate) fn len(&self) -> u64 {
        match self {
            Source::Memory(data) => data.len() as u64,
            Source::File { len, .. } => *len,
        }
    }

    /// Bytes fetched from the file so far; for a buffer, its size.
    pub(crate) fn bytes_read(&self) -> u64 {
        match self {
            Source::Memory(data) => data.len() as u64,
            Source::File { read, .. } => read.load(Ordering::Relaxed),
        }
    }

    /// `n` bytes from offset `at`. An error if they are not all there.
    pub(crate) fn read(&self, at: u64, n: usize, what: &'static str) -> Result<Cow<'_, [u8]>> {
        if at.checked_add(n as u64).is_none_or(|end| end > self.len()) {
            return Err(Error::Truncated { what });
        }
        match self {
            Source::Memory(data) => Ok(Cow::Borrowed(&data[at as usize..at as usize + n])),
            Source::File { file, read, .. } => {
                let mut buf = vec![0u8; n];
                file.read_exact_at(&mut buf, at)?;
                read.fetch_add(n as u64, Ordering::Relaxed);
                Ok(Cow::Owned(buf))
            }
        }
    }

    /// The little-endian `u32` at offset `at`.
    pub(crate) fn u32(&self, at: u64, what: &'static str) -> Result<u32> {
        let b = self.read(at, 4, what)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }
}

/// A file read at stated offsets through a shared reference.
#[cfg(any(unix, windows))]
pub(crate) struct FileAt(File);

#[cfg(any(unix, windows))]
impl FileAt {
    fn new(file: File) -> Self {
        FileAt(file)
    }

    #[cfg(unix)]
    fn read_exact_at(&self, buf: &mut [u8], at: u64) -> std::io::Result<()> {
        std::os::unix::fs::FileExt::read_exact_at(&self.0, buf, at)
    }

    #[cfg(windows)]
    fn read_exact_at(&self, mut buf: &mut [u8], mut at: u64) -> std::io::Result<()> {
        use std::os::windows::fs::FileExt;
        while !buf.is_empty() {
            match self.0.seek_read(buf, at) {
                Ok(0) => return Err(std::io::ErrorKind::UnexpectedEof.into()),
                Ok(n) => {
                    buf = &mut buf[n..];
                    at += n as u64;
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

/// Where the platform has no positioned read, seek and read under a lock.
#[cfg(not(any(unix, windows)))]
pub(crate) struct FileAt(std::sync::Mutex<File>);

#[cfg(not(any(unix, windows)))]
impl FileAt {
    fn new(file: File) -> Self {
        FileAt(std::sync::Mutex::new(file))
    }

    fn read_exact_at(&self, buf: &mut [u8], at: u64) -> std::io::Result<()> {
        use std::io::{Read, Seek, SeekFrom};
        let mut file = self.0.lock().unwrap_or_else(|e| e.into_inner());
        file.seek(SeekFrom::Start(at))?;
        file.read_exact(buf)
    }
}

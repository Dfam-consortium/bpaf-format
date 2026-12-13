# rusted-zstd

Zstandard compression and decompression in Rust, with no C code and no
dependencies.

The crate was written from the format specification
([RFC 8878](https://www.rfc-editor.org/rfc/rfc8878)), not translated from the C
library. Frames written here are read by any Zstandard decoder, and frames
from any Zstandard compressor are read here. The compressed bytes are not
identical to the C library's for the same input and level; sizes are usually
within 1%.

```rust
let data = b"an example, an example, an example".repeat(10);
let packed = rusted_zstd::compress(&data, 3);
let back = rusted_zstd::decompress(&packed, data.len()).unwrap();
assert_eq!(back, data);
```

## Threads

Both directions can use several threads on one frame. The output of the
threaded compressor is an ordinary frame, and the threaded decoder reads
ordinary frames, including those written by other libraries.

```rust
let data = vec![7u8; 8 << 20];

let mut c = rusted_zstd::Compressor::new(3);
c.threads(4);
let packed = c.compress(&data);

let mut d = rusted_zstd::Decompressor::new();
d.threads(4);
let back = d.decompress(&packed, data.len()).unwrap();
assert_eq!(back, data);
```

Threads are used only for frames of four or more blocks (more than about
400 KiB of input), and the threaded decoder only on 64-bit targets. Smaller
frames take the one-thread path.

## Limits

- Compression levels 1 to 12.
- No dictionaries.
- No streaming interface: input and output are whole buffers.

## License

CC0-1.0.

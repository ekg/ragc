// Archive I/O
// Custom binary format for storing compressed genome data in streams/parts

use crate::varint::{read_varint, write_varint};
use anyhow::{Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
#[cfg(unix)]
use std::os::unix::fs::FileExt;
use std::path::Path;
#[cfg(not(unix))]
use std::sync::Mutex;

struct ArchiveReader {
    #[cfg(unix)]
    file: File,
    #[cfg(not(unix))]
    reader: Mutex<BufReader<File>>,
}

impl ArchiveReader {
    fn new(reader: BufReader<File>) -> Self {
        Self {
            #[cfg(unix)]
            file: reader.into_inner(),
            #[cfg(not(unix))]
            reader: Mutex::new(reader),
        }
    }

    fn read_exact_at(&self, buffer: &mut [u8], offset: u64) -> io::Result<()> {
        #[cfg(unix)]
        {
            self.file.read_exact_at(buffer, offset)
        }
        #[cfg(not(unix))]
        {
            let mut reader = self
                .reader
                .lock()
                .map_err(|_| io::Error::other("Archive reader lock is poisoned"))?;
            reader.seek(SeekFrom::Start(offset))?;
            reader.read_exact(buffer)
        }
    }
}

/// A part within a stream (offset and size in file)
#[derive(Debug, Clone)]
struct Part {
    offset: u64,
    size: u64,
}

impl Part {
    fn new(offset: u64, size: u64) -> Self {
        Part { offset, size }
    }
}

/// A stream containing multiple parts
#[derive(Debug)]
struct Stream {
    stream_name: String,
    cur_id: usize,
    raw_size: u64,
    packed_size: u64,
    packed_data_size: u64,
    parts: Vec<Part>,
}

impl Stream {
    fn new(stream_name: String) -> Self {
        Stream {
            stream_name,
            cur_id: 0,
            raw_size: 0,
            packed_size: 0,
            packed_data_size: 0,
            parts: Vec::new(),
        }
    }
}

/// Archive for reading/writing AGC data
pub struct Archive {
    input_mode: bool,
    reader: Option<ArchiveReader>,
    data_end: u64,
    writer: Option<BufWriter<File>>,
    f_offset: u64,
    streams: Vec<Stream>,
    stream_map: HashMap<String, usize>,
    /// Write buffer for parallel Phase 3 (C++ AGC: m_buffer)
    /// Maps stream_id -> Vec of (data, metadata) tuples
    /// BTreeMap ensures writes are flushed in sorted stream_id order for determinism
    write_buffer: BTreeMap<usize, Vec<(Vec<u8>, u64)>>,
}

impl Archive {
    /// Create a new archive in input (read) mode
    pub fn new_reader() -> Self {
        Archive {
            input_mode: true,
            reader: None,
            data_end: 0,
            writer: None,
            f_offset: 0,
            streams: Vec::new(),
            stream_map: HashMap::new(),
            write_buffer: BTreeMap::new(),
        }
    }

    /// Create a new archive in output (write) mode
    pub fn new_writer() -> Self {
        Archive {
            input_mode: false,
            reader: None,
            data_end: 0,
            writer: None,
            f_offset: 0,
            streams: Vec::new(),
            stream_map: HashMap::new(),
            write_buffer: BTreeMap::new(),
        }
    }

    /// Open an archive file
    pub fn open<P: AsRef<Path>>(&mut self, path: P) -> Result<()> {
        if self.input_mode {
            let file = File::open(path).context("Failed to open archive for reading")?;
            let mut reader = BufReader::new(file);
            self.deserialize(&mut reader)?;
            self.reader = Some(ArchiveReader::new(reader));
        } else {
            let file = File::create(path).context("Failed to create archive for writing")?;
            // Use 4MB buffer to batch writes and minimize syscalls
            // Default 8KB buffer causes ~200 syscalls for typical archives
            self.writer = Some(BufWriter::with_capacity(4 * 1024 * 1024, file));
        }
        self.f_offset = 0;
        Ok(())
    }

    /// Close the archive (writes footer in write mode)
    pub fn close(&mut self) -> Result<()> {
        if !self.input_mode {
            if let Some(ref mut writer) = self.writer {
                writer.flush()?;
            }
            self.serialize()?;
        }

        self.reader = None;
        self.writer = None;
        Ok(())
    }

    /// Register a new stream and return its ID
    pub fn register_stream(&mut self, stream_name: &str) -> usize {
        // Check if already registered
        if let Some(&id) = self.stream_map.get(stream_name) {
            return id;
        }

        let id = self.streams.len();
        self.streams.push(Stream::new(stream_name.to_string()));
        self.stream_map.insert(stream_name.to_string(), id);
        id
    }

    /// Get stream ID by name (returns None if not found)
    pub fn get_stream_id(&self, stream_name: &str) -> Option<usize> {
        self.stream_map.get(stream_name).copied()
    }

    /// Get list of all stream names
    pub fn get_stream_names(&self) -> Vec<String> {
        self.streams.iter().map(|s| s.stream_name.clone()).collect()
    }

    /// Add a part to a stream
    pub fn add_part(&mut self, stream_id: usize, data: &[u8], metadata: u64) -> Result<()> {
        if stream_id >= self.streams.len() {
            anyhow::bail!("Invalid stream ID: {stream_id}");
        }

        let writer = self
            .writer
            .as_mut()
            .context("Archive not open for writing")?;

        // Record part offset (before writing anything)
        let part_offset = self.f_offset;

        // Write metadata as varint
        let mut metadata_buf = Vec::new();
        write_varint(&mut metadata_buf, metadata)?;
        writer.write_all(&metadata_buf)?;
        self.f_offset += metadata_buf.len() as u64;

        // Write data
        writer.write_all(data)?;
        self.f_offset += data.len() as u64;

        // Record part (size is only the data size, not including metadata)
        self.streams[stream_id]
            .parts
            .push(Part::new(part_offset, data.len() as u64));

        // packed_size includes both metadata and data
        let total_size = self.f_offset - part_offset;
        self.streams[stream_id].packed_size += total_size;
        self.streams[stream_id].packed_data_size += data.len() as u64;

        Ok(())
    }

    /// Buffer a part for later writing (C++ AGC: AddPartBuffered)
    /// This allows parallel compression while maintaining deterministic write order.
    /// Call flush_buffers() after all parts are buffered to write in sorted stream_id order.
    pub fn add_part_buffered(&mut self, stream_id: usize, data: Vec<u8>, metadata: u64) {
        self.write_buffer
            .entry(stream_id)
            .or_default()
            .push((data, metadata));
    }

    /// Flush all buffered parts to disk in sorted stream_id order (C++ AGC: flush_out_buffers)
    /// This ensures deterministic output regardless of which thread buffered the data.
    pub fn flush_buffers(&mut self) -> Result<()> {
        // BTreeMap iterates in sorted key order (stream_id)
        // This matches C++ AGC's flush_out_buffers() which iterates m_buffer (std::map)
        let buffer = std::mem::take(&mut self.write_buffer);
        for (stream_id, parts) in buffer {
            for (data, metadata) in parts {
                self.add_part(stream_id, &data, metadata)?;
            }
        }
        Ok(())
    }

    /// Set raw (uncompressed) size for a stream
    pub fn set_raw_size(&mut self, stream_id: usize, raw_size: u64) {
        if stream_id < self.streams.len() {
            self.streams[stream_id].raw_size = raw_size;
        }
    }

    /// Get raw size for a stream
    pub fn get_raw_size(&self, stream_id: usize) -> u64 {
        if stream_id < self.streams.len() {
            self.streams[stream_id].raw_size
        } else {
            0
        }
    }

    /// Get packed (compressed) size for a stream
    pub fn get_packed_size(&self, stream_id: usize) -> u64 {
        if stream_id < self.streams.len() {
            self.streams[stream_id].packed_size
        } else {
            0
        }
    }

    /// Get packed data size (compressed data only, without metadata)
    pub fn get_packed_data_size(&self, stream_id: usize) -> u64 {
        if stream_id < self.streams.len() {
            self.streams[stream_id].packed_data_size
        } else {
            0
        }
    }

    /// Get stream name by ID
    pub fn get_stream_name(&self, stream_id: usize) -> Option<&str> {
        if stream_id < self.streams.len() {
            Some(&self.streams[stream_id].stream_name)
        } else {
            None
        }
    }

    /// Get number of streams
    pub fn get_num_streams(&self) -> usize {
        self.streams.len()
    }

    /// Get number of parts in a stream
    pub fn get_num_parts(&self, stream_id: usize) -> usize {
        if stream_id < self.streams.len() {
            self.streams[stream_id].parts.len()
        } else {
            0
        }
    }

    /// Get the next part from a stream (sequential reading)
    pub fn get_part(&mut self, stream_id: usize) -> Result<Option<(Vec<u8>, u64)>> {
        if stream_id >= self.streams.len() {
            anyhow::bail!("Invalid stream ID: {stream_id}");
        }

        let stream = &mut self.streams[stream_id];
        if stream.cur_id >= stream.parts.len() {
            return Ok(None); // No more parts
        }

        let part = stream.parts[stream.cur_id].clone();
        stream.cur_id += 1;

        self.read_part_data(&part).map(Some)
    }

    /// Get a specific part by ID from a stream (random access)
    pub fn get_part_by_id(&self, stream_id: usize, part_id: usize) -> Result<(Vec<u8>, u64)> {
        let stream = self
            .streams
            .get(stream_id)
            .with_context(|| format!("Invalid stream ID: {stream_id}"))?;
        let part = stream
            .parts
            .get(part_id)
            .with_context(|| format!("Invalid part ID: {part_id}"))?;
        self.read_part_data(part)
    }

    fn read_part_data(&self, part: &Part) -> Result<(Vec<u8>, u64)> {
        if part.size == 0 {
            return Ok((Vec::new(), 0));
        }

        let reader = self
            .reader
            .as_ref()
            .context("Archive not open for reading")?;

        let available = self
            .data_end
            .checked_sub(part.offset)
            .context("Part offset is past the archive data")?;
        anyhow::ensure!(part.size < available, "Part extends past the archive data");

        // The metadata starts with a one-byte length. Read enough to cover any
        // value that read_varint accepts, plus the start of the payload if it fits.
        let mut prefix = [0u8; u8::MAX as usize + 1];
        let prefix_len = available.min(prefix.len() as u64) as usize;
        let prefix = &mut prefix[..prefix_len];
        reader.read_exact_at(prefix, part.offset)?;
        let mut payload_prefix: &[u8] = prefix;
        let (metadata, metadata_len) = read_varint(&mut payload_prefix)?;
        anyhow::ensure!(
            part.size <= available - metadata_len as u64,
            "Part extends past the archive data"
        );

        let mut data = vec![0u8; usize::try_from(part.size).context("Part size is too large")?];
        let copied = data.len().min(payload_prefix.len());
        data[..copied].copy_from_slice(&payload_prefix[..copied]);
        if copied < data.len() {
            let offset = part.offset + (metadata_len + copied) as u64;
            reader.read_exact_at(&mut data[copied..], offset)?;
        }
        Ok((data, metadata))
    }

    /// Serialize footer to file (write mode)
    fn serialize(&mut self) -> Result<()> {
        let writer = self
            .writer
            .as_mut()
            .context("Archive not open for writing")?;

        let mut footer = Vec::new();

        // Write number of streams
        write_varint(&mut footer, self.streams.len() as u64)?;

        // Write each stream's metadata
        for stream in &mut self.streams {
            // Stream name (null-terminated string)
            footer.extend_from_slice(stream.stream_name.as_bytes());
            footer.push(0);

            // Number of parts
            write_varint(&mut footer, stream.parts.len() as u64)?;

            // Raw size
            write_varint(&mut footer, stream.raw_size)?;

            // Part offsets and sizes
            for part in &stream.parts {
                write_varint(&mut footer, part.offset)?;
                write_varint(&mut footer, part.size)?;
            }

            // Update packed size to include footer overhead
            stream.packed_size += footer.len() as u64;
        }

        // Write footer
        writer.write_all(&footer)?;

        // Write footer size as fixed 8-byte value
        let footer_size = footer.len() as u64;
        writer.write_all(&footer_size.to_le_bytes())?;

        writer.flush()?;
        Ok(())
    }

    /// Deserialize footer from file (read mode)
    fn deserialize(&mut self, reader: &mut BufReader<File>) -> Result<()> {
        let file_size = reader.get_ref().metadata()?.len();
        let size_offset = file_size
            .checked_sub(8)
            .context("Archive is missing its footer size")?;
        reader.seek(SeekFrom::Start(size_offset))?;
        let mut footer_size_bytes = [0u8; 8];
        reader.read_exact(&mut footer_size_bytes)?;
        let footer_size = u64::from_le_bytes(footer_size_bytes);
        let footer_offset = size_offset
            .checked_sub(footer_size)
            .context("Archive footer extends past the start of the file")?;
        reader.seek(SeekFrom::Start(footer_offset))?;
        let mut footer =
            vec![0u8; usize::try_from(footer_size).context("Archive footer is too large")?];
        reader.read_exact(&mut footer)?;

        // Parse footer
        let mut cursor = std::io::Cursor::new(&footer);

        // Read number of streams
        let (num_streams, _) = read_varint(&mut cursor)?;

        let mut streams = Vec::new();
        let mut stream_map = HashMap::new();

        for i in 0..num_streams {
            // Read stream name (null-terminated)
            let mut stream_name = String::new();
            loop {
                let mut byte = [0u8; 1];
                cursor.read_exact(&mut byte)?;
                if byte[0] == 0 {
                    break;
                }
                stream_name.push(byte[0] as char);
            }

            // Read number of parts
            let (num_parts, _) = read_varint(&mut cursor)?;

            // Read raw size
            let (raw_size, _) = read_varint(&mut cursor)?;

            // Create stream
            let mut stream = Stream::new(stream_name.clone());
            stream.raw_size = raw_size;

            // Read parts
            for _ in 0..num_parts {
                let (offset, _) = read_varint(&mut cursor)?;
                let (size, _) = read_varint(&mut cursor)?;
                stream.parts.push(Part::new(offset, size));
            }

            // Reset cur_id for reading
            stream.cur_id = 0;

            streams.push(stream);
            stream_map.insert(stream_name, i as usize);
        }

        self.streams = streams;
        self.stream_map = stream_map;
        self.data_end = footer_offset;
        Ok(())
    }
}

impl Drop for Archive {
    fn drop(&mut self) {
        let _ = self.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn test_parallel_part_reads() {
        let path = "test_parallel_archive.agc";
        let mut writer = Archive::new_writer();
        writer.open(path).unwrap();
        let stream = writer.register_stream("parts");
        let sizes = [1, 257, 10_000, 256, 255, 31];
        let metadata = [0, u64::MAX, 7, 0x1234, 1, 0];
        for (i, (&size, &value)) in sizes.iter().zip(&metadata).enumerate() {
            writer
                .add_part(stream, &vec![i as u8; size], value)
                .unwrap();
        }
        writer.close().unwrap();

        let mut archive = Archive::new_reader();
        archive.open(path).unwrap();
        std::thread::scope(|scope| {
            for worker in 0..sizes.len() {
                let archive = &archive;
                scope.spawn(move || {
                    for step in 0..(16 * sizes.len()) {
                        let i = (worker + step) % sizes.len();
                        let (data, value) = archive.get_part_by_id(stream, i).unwrap();
                        assert_eq!(data, vec![i as u8; sizes[i]]);
                        assert_eq!(value, metadata[i]);
                    }
                });
            }
        });
        archive.close().unwrap();
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn test_rejects_truncated_footer_and_invalid_part_offset() {
        let path = "test_invalid_archive.agc";
        let mut archive = Archive::new_reader();
        fs::write(path, []).unwrap();
        assert!(archive.open(path).is_err());
        fs::write(path, 1u64.to_le_bytes()).unwrap();
        assert!(archive.open(path).is_err());

        let mut footer = Vec::new();
        write_varint(&mut footer, 1).unwrap(); // One stream
        footer.extend_from_slice(b"stream\0");
        for value in [1, 1, 1024, 1] {
            write_varint(&mut footer, value).unwrap(); // Part count, raw size, offset, part size
        }
        footer.extend_from_slice(&(footer.len() as u64).to_le_bytes());
        fs::write(path, footer).unwrap();
        archive.open(path).unwrap();
        assert!(archive.get_part_by_id(0, 0).is_err());
        archive.close().unwrap();
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn test_archive_write_read() {
        let path = "test_archive.agc";

        // Write
        {
            let mut archive = Archive::new_writer();
            archive.open(path).unwrap();

            let stream_id = archive.register_stream("test_stream");
            archive.add_part(stream_id, b"Hello", 42).unwrap();
            archive.add_part(stream_id, b"World", 99).unwrap();
            archive.set_raw_size(stream_id, 100);

            archive.close().unwrap();
        }

        // Read
        {
            let mut archive = Archive::new_reader();
            archive.open(path).unwrap();

            let stream_id = archive.get_stream_id("test_stream").unwrap();
            assert_eq!(archive.get_num_parts(stream_id), 2);
            assert_eq!(archive.get_raw_size(stream_id), 100);

            let (data1, meta1) = archive.get_part(stream_id).unwrap().unwrap();
            assert_eq!(data1, b"Hello");
            assert_eq!(meta1, 42);

            let (data2, meta2) = archive.get_part(stream_id).unwrap().unwrap();
            assert_eq!(data2, b"World");
            assert_eq!(meta2, 99);

            assert!(archive.get_part(stream_id).unwrap().is_none());
        }

        fs::remove_file(path).unwrap();
    }

    #[test]
    fn test_multiple_streams() {
        let path = "test_multi_stream.agc";

        // Write
        {
            let mut archive = Archive::new_writer();
            archive.open(path).unwrap();

            let stream1 = archive.register_stream("stream1");
            let stream2 = archive.register_stream("stream2");

            archive.add_part(stream1, b"Data1", 1).unwrap();
            archive.add_part(stream2, b"Data2", 2).unwrap();
            archive.add_part(stream1, b"Data3", 3).unwrap();

            archive.close().unwrap();
        }

        // Read
        {
            let mut archive = Archive::new_reader();
            archive.open(path).unwrap();

            let stream1 = archive.get_stream_id("stream1").unwrap();
            let stream2 = archive.get_stream_id("stream2").unwrap();

            assert_eq!(archive.get_num_parts(stream1), 2);
            assert_eq!(archive.get_num_parts(stream2), 1);

            let (data, meta) = archive.get_part_by_id(stream1, 0).unwrap();
            assert_eq!(data, b"Data1");
            assert_eq!(meta, 1);

            let (data, meta) = archive.get_part_by_id(stream2, 0).unwrap();
            assert_eq!(data, b"Data2");
            assert_eq!(meta, 2);
        }

        fs::remove_file(path).unwrap();
    }
}

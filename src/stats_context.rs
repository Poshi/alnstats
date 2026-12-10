//! Shared context made available to the statistics when they are built.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{Arc, Mutex, Weak};

use noodles::fasta::Repository;
use noodles::sam::Header;
use noodles::sam::alignment::Record;

use crate::error::AppError;

/// Something able to load a whole reference sequence by name.
pub trait SequenceSource {
    /// The bases of the named sequence, or `None` if it is unknown.
    fn load(&mut self, name: &[u8]) -> io::Result<Option<Vec<u8>>>;
}

impl SequenceSource for Repository {
    fn load(&mut self, name: &[u8]) -> io::Result<Option<Vec<u8>>> {
        let sequence = self.get(name).transpose()?;
        // Keep only what is returned, the repository would cache everything otherwise
        self.clear();
        Ok(sequence.map(|sequence| sequence.as_ref().as_ref().to_vec()))
    }
}

/// An entry of a FASTA index (`.fai`) file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct FaiEntry {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

/// A FASTA file read through its `.fai` index.
///
/// Each sequence is read with a single read of its byte range, then the line
/// terminators are removed, which is much faster than parsing it line by line.
pub struct IndexedFasta {
    file: File,
    index: HashMap<Vec<u8>, FaiEntry>,
}

fn invalid_data(message: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn parse_fai<R: BufRead>(reader: R) -> io::Result<HashMap<Vec<u8>, FaiEntry>> {
    let mut index = HashMap::new();

    for line in reader.lines() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let number = |i: usize| -> io::Result<u64> {
            fields
                .get(i)
                .and_then(|field| field.parse().ok())
                .ok_or_else(|| invalid_data(format!("invalid FASTA index line: {line}")))
        };
        let entry = FaiEntry {
            length: number(1)?,
            offset: number(2)?,
            line_bases: number(3)?,
            line_width: number(4)?,
        };
        if entry.line_bases == 0 || entry.line_width < entry.line_bases {
            return Err(invalid_data(format!("invalid FASTA index line: {line}")));
        }
        index.insert(fields[0].as_bytes().to_vec(), entry);
    }

    Ok(index)
}

impl IndexedFasta {
    /// Open a FASTA file, using the index at `<path>.fai`.
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let path = path.as_ref();
        let mut fai_path = path.as_os_str().to_owned();
        fai_path.push(".fai");

        Ok(Self {
            file: File::open(path)?,
            index: parse_fai(BufReader::new(File::open(fai_path)?))?,
        })
    }
}

/// Remove the line terminators from the raw bytes of a FASTA sequence.
fn strip_line_terminators(raw: &[u8], entry: &FaiEntry) -> Vec<u8> {
    let mut sequence = Vec::with_capacity(entry.length as usize);
    for line in raw.chunks(entry.line_width as usize) {
        let bases = line.len().min(entry.line_bases as usize);
        sequence.extend_from_slice(&line[..bases]);
    }
    sequence.truncate(entry.length as usize);
    sequence
}

impl SequenceSource for IndexedFasta {
    fn load(&mut self, name: &[u8]) -> io::Result<Option<Vec<u8>>> {
        let Some(entry) = self.index.get(name).copied() else {
            return Ok(None);
        };

        let full_lines = entry.length / entry.line_bases;
        let remainder = entry.length % entry.line_bases;
        let byte_length = full_lines * entry.line_width + remainder;

        let mut raw = Vec::with_capacity(byte_length as usize);
        self.file.seek(SeekFrom::Start(entry.offset))?;
        (&mut self.file).take(byte_length).read_to_end(&mut raw)?;
        if raw.len() as u64 != byte_length {
            return Err(invalid_data(format!(
                "FASTA file truncated reading {}",
                String::from_utf8_lossy(name)
            )));
        }

        Ok(Some(strip_line_terminators(&raw, &entry)))
    }
}

/// Reference sequences shared by all the threads.
///
/// Each sequence is loaded (and upper cased) once, and kept in memory only while
/// some [`ReferenceCache`] uses it.
pub struct ReferenceStore {
    header: Arc<Header>,
    source: Mutex<Box<dyn SequenceSource + Send>>,
    loaded: Mutex<HashMap<usize, Weak<Vec<u8>>>>,
}

impl ReferenceStore {
    pub fn new(header: Arc<Header>, source: Box<dyn SequenceSource + Send>) -> Self {
        Self {
            header,
            source: Mutex::new(source),
            loaded: Mutex::new(HashMap::new()),
        }
    }

    /// The (upper cased) reference sequence with the given index in the header.
    fn get(&self, id: usize) -> Result<Arc<Vec<u8>>, AppError> {
        // Holding the lock while loading avoids loading a sequence twice
        let mut loaded = self.loaded.lock().expect("reference store lock poisoned");

        if let Some(sequence) = loaded.get(&id).and_then(Weak::upgrade) {
            return Ok(sequence);
        }

        let Some((name, _)) = self.header.reference_sequences().get_index(id) else {
            return Err(AppError::Reference(format!(
                "reference sequence index {id} not found in the header"
            )));
        };

        let mut sequence = self
            .source
            .lock()
            .expect("reference source lock poisoned")
            .load(name)?
            .ok_or_else(|| {
                AppError::Reference(format!("sequence {name} not found in the FASTA"))
            })?;
        // Comparisons against the reference are case insensitive; upper casing it
        // once lets them use plain byte comparisons
        sequence.make_ascii_uppercase();
        let sequence = Arc::new(sequence);

        loaded.retain(|_, weak| weak.strong_count() > 0);
        loaded.insert(id, Arc::downgrade(&sequence));

        Ok(sequence)
    }
}

/// Gives a statistic access to the reference sequence a record is aligned to.
///
/// It keeps the last requested sequence, so this works best with coordinate
/// sorted inputs (an unsorted input will work, but it will reload sequences
/// from disk very often).
pub struct ReferenceCache {
    store: Arc<ReferenceStore>,
    current: Option<(usize, Arc<Vec<u8>>)>,
}

impl ReferenceCache {
    pub fn new(store: Arc<ReferenceStore>) -> Self {
        Self {
            store,
            current: None,
        }
    }

    /// The (upper cased) reference sequence the record is aligned to, if any.
    pub fn sequence_for(&mut self, record: &dyn Record) -> Result<Option<Arc<Vec<u8>>>, AppError> {
        let Some(id) = record
            .reference_sequence_id(&self.store.header)
            .transpose()?
        else {
            return Ok(None);
        };

        if let Some((current_id, sequence)) = &self.current
            && *current_id == id
        {
            return Ok(Some(Arc::clone(sequence)));
        }

        // Release the previous sequence before getting the next one
        self.current = None;
        let sequence = self.store.get(id)?;
        self.current = Some((id, Arc::clone(&sequence)));

        Ok(Some(sequence))
    }
}

/// Context shared by all the statistics of a run (and all the threads).
#[derive(Clone, Default)]
pub struct StatsContext {
    /// The alignment file header.
    pub header: Arc<Header>,
    /// Access to the reference, when a FASTA file has been provided.
    pub reference: Option<Arc<ReferenceStore>>,
}

impl StatsContext {
    pub fn new<S: SequenceSource + Send + 'static>(header: Arc<Header>, source: Option<S>) -> Self {
        Self {
            reference: source
                .map(|source| Arc::new(ReferenceStore::new(Arc::clone(&header), Box::new(source)))),
            header,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::core::Position;
    use noodles::fasta;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    use std::num::NonZeroUsize;

    fn header() -> Arc<Header> {
        Arc::new(
            Header::builder()
                .add_reference_sequence(
                    "chr1",
                    Map::<ReferenceSequence>::new(NonZeroUsize::new(8).unwrap()),
                )
                .add_reference_sequence(
                    "chr2",
                    Map::<ReferenceSequence>::new(NonZeroUsize::new(4).unwrap()),
                )
                .build(),
        )
    }

    fn repository() -> Repository {
        Repository::new(vec![
            fasta::Record::new(
                fasta::record::Definition::new("chr1", None),
                fasta::record::Sequence::from(b"ACGTACGT".to_vec()),
            ),
            fasta::Record::new(
                fasta::record::Definition::new("chr2", None),
                fasta::record::Sequence::from(b"TTTT".to_vec()),
            ),
        ])
    }

    fn record(id: Option<usize>) -> RecordBuf {
        let mut builder = RecordBuf::builder();
        if let Some(id) = id {
            builder = builder
                .set_reference_sequence_id(id)
                .set_alignment_start(Position::MIN);
        }
        builder.build()
    }

    #[test]
    fn test_sequence_for() {
        let store = Arc::new(ReferenceStore::new(header(), Box::new(repository())));
        let mut cache = ReferenceCache::new(Arc::clone(&store));

        assert!(cache.sequence_for(&record(None)).unwrap().is_none());

        let chr1 = cache.sequence_for(&record(Some(0))).unwrap().unwrap();
        assert_eq!(chr1.as_slice(), b"ACGTACGT");

        // Another cache shares the loaded sequence
        let mut other = ReferenceCache::new(Arc::clone(&store));
        let chr1_again = other.sequence_for(&record(Some(0))).unwrap().unwrap();
        assert!(Arc::ptr_eq(&chr1, &chr1_again));

        let chr2 = cache.sequence_for(&record(Some(1))).unwrap().unwrap();
        assert_eq!(chr2.as_slice(), b"TTTT");
        assert_eq!(cache.current.as_ref().unwrap().0, 1);

        // Once nobody uses a sequence, it is released
        drop((chr1, chr1_again, other));
        {
            let loaded = store.loaded.lock().unwrap();
            assert!(loaded.get(&0).and_then(Weak::upgrade).is_none());
        }

        assert!(cache.sequence_for(&record(Some(5))).is_err());
    }

    #[test]
    fn test_indexed_fasta() {
        // Lines of 4 bases, with \n (chr1, 10 bases) and \r\n (chr2, 8 bases) terminators
        let fasta = b">chr1\nACGT\nACGT\nAC\n>chr2 description\r\nTTTT\r\nGGGG\r\n";
        let fai = "chr1\t10\t6\t4\t5\nchr2\t8\t38\t4\t6\n";
        let dir = std::env::temp_dir().join(format!("alnstats-fai-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ref.fa");
        std::fs::write(&path, fasta).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();

        let mut reader = IndexedFasta::open(&path).unwrap();
        assert_eq!(reader.load(b"chr1").unwrap().unwrap(), b"ACGTACGTAC");
        assert_eq!(reader.load(b"chr2").unwrap().unwrap(), b"TTTTGGGG");
        assert!(reader.load(b"chr3").unwrap().is_none());

        // Close the file first: on NFS, removing an open file leaves a .nfsXXXX
        // placeholder behind and the directory cannot be removed
        drop(reader);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn test_parse_fai_rejects_invalid_lines() {
        assert!(parse_fai(&b"chr1\t10\t6\n"[..]).is_err());
        assert!(parse_fai(&b"chr1\t10\t6\t0\t1\n"[..]).is_err());
    }

    #[test]
    fn test_context_without_reference() {
        let ctx = StatsContext::new::<Repository>(header(), None);
        assert!(ctx.reference.is_none());
    }
}

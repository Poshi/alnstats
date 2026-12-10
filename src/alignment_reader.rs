//! Alignment file reader giving access to the concrete record types.
//!
//! BAM and CRAM files are read with their own readers, so records can be
//! decoded without going through `Box<dyn Record>` (see [`crate::record_view`]).
//! Any other format (SAM, gzipped SAM) is read through `noodles_util`.

use std::fs::File;
use std::io::{self, Read};
use std::num::NonZeroUsize;
use std::path::Path;

use noodles::bam;
use noodles::bgzf;
use noodles::cram;
use noodles::fasta::Repository;
use noodles::sam;
use noodles_util::alignment::io::reader::Builder as UtilBuilder;

use crate::record_view::RecordRef;

pub enum AlignmentReader {
    Bam(bam::io::Reader<bgzf::io::Reader<File>>),
    /// BAM decompressed by several threads (with a single thread, the plain
    /// reader is much faster)
    BamMultithreaded(bam::io::Reader<bgzf::io::MultithreadedReader<File>>),
    Cram(cram::io::Reader<File>),
    Other(noodles_util::alignment::io::Reader<File>),
}

#[derive(Debug, PartialEq, Eq)]
enum Format {
    Bam,
    Cram,
    Other,
}

fn detect_format(path: &Path) -> io::Result<Format> {
    const CRAM_MAGIC: &[u8] = b"CRAM";
    const GZIP_MAGIC: &[u8] = &[0x1f, 0x8b];
    const BAM_MAGIC: &[u8] = b"BAM\x01";

    let mut magic = Vec::with_capacity(4);
    File::open(path)?.take(4).read_to_end(&mut magic)?;

    if magic == CRAM_MAGIC {
        return Ok(Format::Cram);
    }

    if magic.starts_with(GZIP_MAGIC) {
        let mut decompressed = Vec::with_capacity(4);
        bgzf::io::Reader::new(File::open(path)?)
            .take(4)
            .read_to_end(&mut decompressed)?;
        if decompressed == BAM_MAGIC {
            return Ok(Format::Bam);
        }
    }

    Ok(Format::Other)
}

fn read_bam_records<R, F>(reader: &mut bam::io::Reader<R>, mut f: F)
where
    R: Read,
    F: FnMut(io::Result<RecordRef<'_>>),
{
    let mut record = bam::Record::default();
    loop {
        match reader.read_record(&mut record) {
            Ok(0) => break,
            Ok(_) => f(Ok(RecordRef::Bam(&record))),
            Err(e) => {
                f(Err(e));
                break;
            }
        }
    }
}

impl AlignmentReader {
    /// Open an alignment file; BAM files are decompressed with `threads` threads.
    pub fn open<P: AsRef<Path>>(
        path: P,
        repository: Option<&Repository>,
        threads: NonZeroUsize,
    ) -> io::Result<Self> {
        let path = path.as_ref();

        Ok(match detect_format(path)? {
            Format::Bam if threads.get() == 1 => {
                Self::Bam(bam::io::reader::Builder.build_from_path(path)?)
            }
            Format::Bam => Self::BamMultithreaded(bam::io::Reader::from(
                bgzf::io::MultithreadedReader::with_worker_count(threads, File::open(path)?),
            )),
            Format::Cram => {
                let mut builder = cram::io::reader::Builder::default();
                if let Some(repository) = repository {
                    builder = builder.set_reference_sequence_repository(repository.clone());
                }
                Self::Cram(builder.build_from_path(path)?)
            }
            Format::Other => {
                let mut builder = UtilBuilder::default();
                if let Some(repository) = repository {
                    builder = builder.set_reference_sequence_repository(repository.clone());
                }
                Self::Other(builder.build_from_path(path)?)
            }
        })
    }

    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        match self {
            Self::Bam(reader) => reader.read_header(),
            Self::BamMultithreaded(reader) => reader.read_header(),
            Self::Cram(reader) => reader.read_header(),
            Self::Other(reader) => reader.read_header(),
        }
    }

    /// Call `f` with every record of the file.
    ///
    /// A BAM read error stops the iteration, as the position in the stream is
    /// then unknown; for the other formats, iteration goes on after an error.
    pub fn for_each_record<F>(&mut self, header: &sam::Header, mut f: F)
    where
        F: FnMut(io::Result<RecordRef<'_>>),
    {
        match self {
            Self::Bam(reader) => read_bam_records(reader, f),
            Self::BamMultithreaded(reader) => read_bam_records(reader, f),
            Self::Cram(reader) => {
                for result in reader.records(header) {
                    match result {
                        Ok(record) => f(Ok(RecordRef::Buf(&record))),
                        Err(e) => f(Err(e)),
                    }
                }
            }
            Self::Other(reader) => {
                for result in reader.records(header) {
                    match result {
                        Ok(record) => f(Ok(RecordRef::Dyn(record.as_ref()))),
                        Err(e) => f(Err(e)),
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_detect_format() {
        assert_eq!(
            detect_format(Path::new("test_data/test.1650.bam")).unwrap(),
            Format::Bam
        );
        assert_eq!(
            detect_format(Path::new("test_data/test.small.cram")).unwrap(),
            Format::Cram
        );
        assert_eq!(
            detect_format(Path::new("Cargo.toml")).unwrap(),
            Format::Other
        );
    }

    #[test]
    fn test_read_bam() {
        for threads in [1, 3] {
            let threads = NonZeroUsize::new(threads).unwrap();
            let mut reader =
                AlignmentReader::open("test_data/test.1650.bam", None, threads).unwrap();
            let header = reader.read_header().unwrap();
            let mut n = 0;
            reader.for_each_record(&header, |record| {
                record.unwrap();
                n += 1;
            });
            assert_eq!(n, 1);
        }
    }
}

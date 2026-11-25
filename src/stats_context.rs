//! Shared context made available to the statistics when they are built.

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

use noodles::fasta::Repository;
use noodles::fasta::record::Sequence;
use noodles::sam::Header;
use noodles::sam::alignment::Record;

use crate::error::AppError;

/// Gives access to the reference sequence a record is aligned to.
///
/// Only the last requested reference sequence is kept in memory, so this works
/// best with coordinate sorted inputs (an unsorted input will work, but it will
/// reload sequences from disk very often).
pub struct ReferenceCache {
    header: Arc<Header>,
    repository: Repository,
    current: Option<(usize, Arc<Sequence>)>,
}

impl ReferenceCache {
    pub fn new(header: Arc<Header>, repository: Repository) -> Self {
        Self {
            header,
            repository,
            current: None,
        }
    }

    /// The reference sequence the record is aligned to, if any.
    pub fn sequence_for(&mut self, record: &dyn Record) -> Result<Option<Arc<Sequence>>, AppError> {
        let Some(id) = record.reference_sequence_id(&self.header).transpose()? else {
            return Ok(None);
        };

        if let Some((current_id, sequence)) = &self.current
            && *current_id == id
        {
            return Ok(Some(Arc::clone(sequence)));
        }

        let Some((name, _)) = self.header.reference_sequences().get_index(id) else {
            return Err(AppError::Reference(format!(
                "reference sequence index {id} not found in the header"
            )));
        };

        // Drop the previous sequence from memory before loading the next one
        self.current = None;
        self.repository.clear();

        let sequence = self.repository.get(name).ok_or_else(|| {
            AppError::Reference(format!("sequence {name} not found in the FASTA"))
        })??;

        self.current = Some((id, Arc::clone(&sequence)));

        Ok(Some(sequence))
    }
}

/// Context shared by all the statistics of a run.
#[derive(Clone, Default)]
pub struct StatsContext {
    /// The alignment file header.
    pub header: Arc<Header>,
    /// Access to the reference, when a FASTA file has been provided.
    pub reference: Option<Rc<RefCell<ReferenceCache>>>,
}

impl StatsContext {
    pub fn new(header: Arc<Header>, repository: Option<Repository>) -> Self {
        Self {
            reference: repository.map(|repository| {
                Rc::new(RefCell::new(ReferenceCache::new(
                    Arc::clone(&header),
                    repository,
                )))
            }),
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
                Sequence::from(b"ACGTACGT".to_vec()),
            ),
            fasta::Record::new(
                fasta::record::Definition::new("chr2", None),
                Sequence::from(b"TTTT".to_vec()),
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
        let mut cache = ReferenceCache::new(header(), repository());

        assert!(cache.sequence_for(&record(None)).unwrap().is_none());

        let chr1 = cache.sequence_for(&record(Some(0))).unwrap().unwrap();
        assert_eq!(chr1.as_ref().as_ref(), b"ACGTACGT");

        let chr2 = cache.sequence_for(&record(Some(1))).unwrap().unwrap();
        assert_eq!(chr2.as_ref().as_ref(), b"TTTT");
        assert_eq!(cache.current.as_ref().unwrap().0, 1);

        assert!(cache.sequence_for(&record(Some(5))).is_err());
    }

    #[test]
    fn test_context_without_reference() {
        let ctx = StatsContext::new(header(), None);
        assert!(ctx.reference.is_none());
    }
}

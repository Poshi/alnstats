use std::any::Any;

#[cfg(test)]
use noodles::sam::alignment::Record;

use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::record_view::{Needs, RecordView};
#[cfg(test)]
use crate::record_view::{RecordRef, RecordScratch};

/// Trait to accumulate information from a BAM `Record`.
///
/// This trait is object-safe so it can be used as `Box<dyn Statistic>`.
/// Statistics are `Send`, so they can be filled in by worker threads and
/// merged afterwards.
pub trait Statistic: Any + Send {
    /// Accumulate a decoded record into the stats object.
    ///
    /// Only the fields requested by [`Statistic::needs`] are guaranteed to be
    /// decoded in the view.
    fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError>;

    /// The record fields this statistic needs decoded in the views it gets.
    fn needs(&self) -> Needs {
        Needs::default()
    }

    /// Accumulate a record into the stats object (decoding it first).
    #[cfg(test)]
    fn add_record(&mut self, record: &dyn Record) -> Result<(), AppError> {
        let mut scratch = RecordScratch::default();
        let view = scratch.view(RecordRef::Dyn(record), Needs::ALL)?;
        self.add_view(&view)
    }

    /// Return a JSON representation of the current state.
    /// Implementations should rely on `serde` to build the value.
    fn as_json(&self) -> Result<serde_json::Value, AppError>;

    /// A short static key identifying the kind of stats. Used by the caller
    /// to decide where to write the output (for example, "yield" or "duplicate").
    fn kind(&self) -> StatisticKind;

    /// Return self as `Any` for downcasting.
    fn as_any(&self) -> &dyn Any;

    /// Add another `AddRecord` trait object to self.
    fn add_assign_to_statistic(&mut self, other: &dyn Statistic);
}

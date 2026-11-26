use crate::alignment_reader::AlignmentReader;
use crate::bam_stats_collector::BamStatsCollector;
use crate::cli::{Aggregation, Args};
use crate::constants::{RECORDS_LOG_INTERVAL, ReadGroupTag, UNKNOWN};
use crate::error::AppError;
use crate::record_view::{Needs, RecordRef, RecordScratch, RecordView, TagValue};
use crate::stats_context::{IndexedFasta, StatsContext};
use log::{info, trace, warn};

use noodles::bam;
use noodles::cram;
use noodles::fasta::Repository;
use noodles::fasta::io::indexed_reader;
use noodles::fasta::repository::adapters::IndexedReader;
use noodles::sam::Header;
#[cfg(test)]
use noodles::sam::alignment::Record;
use noodles::sam::alignment::record::data::field::Tag;
#[cfg(test)]
use noodles::sam::alignment::record::data::field::Value;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::sync::{Arc, Condvar, Mutex, mpsc};
use std::thread;
use std::time::Instant;

#[derive(PartialEq, Eq, Hash, Clone, Debug)]
pub enum AggregationKey {
    Sample(String),
    Library(String, String),
}

fn get_read_groups(header: &Header) -> HashMap<String, HashMap<String, String>> {
    header
        .read_groups()
        .iter()
        .map(|(k, map)| {
            let read_group_id = k.to_string().clone();

            let entry: HashMap<String, String> =
                std::iter::once((ReadGroupTag::Id.as_ref().to_string(), read_group_id.clone()))
                    .chain(
                        map.other_fields()
                            .iter()
                            .map(|(tag, value)| (format!("{tag}"), value.to_string().clone())),
                    )
                    .collect();

            (read_group_id, entry)
        })
        .collect()
}

/// Call `f` with the read group of the record, without allocating it.
#[cfg(test)]
fn with_rg_tag<T>(record: &dyn Record, f: impl FnOnce(Option<&str>) -> T) -> T {
    let data = record.data();
    let rg = match data.get(&Tag::READ_GROUP) {
        Some(Ok(Value::String(s))) => std::str::from_utf8(s).ok(),
        _ => None, // RG should always be a String, but just in case
    };
    f(rg)
}

#[cfg(test)]
fn get_rg_tag(record: &dyn Record) -> Option<String> {
    with_rg_tag(record, |rg| rg.map(str::to_string))
}

fn get_rg_info(rg_map: Option<&HashMap<String, String>>, tag: &str) -> String {
    rg_map
        .and_then(|rg| rg.get(tag))
        .cloned()
        .unwrap_or_else(|| UNKNOWN.to_string())
}

pub type StatsPerRG = HashMap<String, BamStatsCollector>;
pub type StatsPerKey = HashMap<AggregationKey, BamStatsCollector>;

fn process_single_record(
    stats_per_rg: &mut StatsPerRG,
    view: &RecordView<'_>,
    args: &Args,
    ctx: &StatsContext,
) {
    let [rg] = view.tags([Tag::READ_GROUP]);
    let rg_id = rg
        .as_ref()
        .and_then(TagValue::as_bytes)
        .and_then(|rg| std::str::from_utf8(rg).ok())
        .unwrap_or(UNKNOWN);

    if !stats_per_rg.contains_key(rg_id) {
        stats_per_rg.insert(rg_id.to_string(), BamStatsCollector::new(args, ctx));
    }
    let collector = stats_per_rg
        .get_mut(rg_id)
        .expect("collector just inserted");

    if let Err(e) = collector.add_view(view) {
        warn!("Error processing record: {}", e);
    }
}

/// Logs the processing progress.
struct Progress {
    start: Instant,
    total_records: usize,
    last_log_instant: Instant,
    last_log_records: usize,
}

impl Progress {
    fn start() -> Self {
        let start_time = chrono::Local::now();
        info!(
            "Processing started at {} on host {} by user {}",
            start_time.format("%Y-%m-%d %H:%M:%S"),
            whoami::hostname().unwrap_or_else(|_| "unknown".to_string()),
            whoami::username().unwrap_or_else(|_| "unknown".to_string())
        );

        let now = Instant::now();
        Self {
            start: now,
            total_records: 0,
            last_log_instant: now,
            last_log_records: 0,
        }
    }

    fn add(&mut self, records: usize) {
        let previous_intervals = self.total_records / RECORDS_LOG_INTERVAL;
        self.total_records += records;

        if self.total_records / RECORDS_LOG_INTERVAL > previous_intervals {
            let now = Instant::now();
            let duration_interval = now.duration_since(self.last_log_instant);
            let elapsed_interval = duration_interval.as_secs_f64();
            let records_interval = self.total_records - self.last_log_records;
            let speed = if elapsed_interval > 0.0 {
                records_interval as f64 / elapsed_interval
            } else {
                0.0
            };

            info!(
                "{} elements processed ({:.2} records/s, last interval took {:.2?})...",
                self.total_records, speed, duration_interval
            );

            self.last_log_instant = now;
            self.last_log_records = self.total_records;
        }
    }

    fn finish(&self) {
        let total_elapsed = self.start.elapsed();
        let total_elapsed_secs = total_elapsed.as_secs_f64();
        let avg_speed = if total_elapsed_secs > 0.0 {
            self.total_records as f64 / total_elapsed_secs
        } else {
            0.0
        };

        let end_time = chrono::Local::now();
        info!(
            "Processing finished at {}: {} records processed in {:.2?} (avg speed: {:.2} records/s)",
            end_time.format("%Y-%m-%d %H:%M:%S"),
            self.total_records,
            total_elapsed,
            avg_speed
        );
    }
}

/// Process every record of a (non CRAM) alignment file, one at a time.
fn process_records(
    reader: &mut AlignmentReader,
    header: &Header,
    args: &Args,
    ctx: &StatsContext,
    progress: &mut Progress,
) -> StatsPerRG {
    let mut stats_per_rg: StatsPerRG = HashMap::new();

    // Every collector has the same statistics, so they all need the same fields
    let needs = BamStatsCollector::new(args, ctx).needs();
    let mut scratch = RecordScratch::default();

    reader.for_each_record(header, |rec| {
        match rec {
            Ok(record) => match scratch.view(record, needs) {
                Ok(view) => process_single_record(&mut stats_per_rg, &view, args, ctx),
                Err(e) => warn!("Error decoding record {}: {e}", progress.total_records),
            },
            Err(e) => warn!("Error reading record {}: {e}", progress.total_records),
        }
        progress.add(1);
    });

    stats_per_rg
}

/// Decode the records of a CRAM container and add them to the statistics.
///
/// Returns the number of records processed.
#[allow(clippy::too_many_arguments)]
fn process_container(
    container: &cram::io::reader::Container,
    header: &Header,
    repository: &Repository,
    scratch: &mut RecordScratch,
    needs: Needs,
    stats_per_rg: &mut StatsPerRG,
    args: &Args,
    ctx: &StatsContext,
) -> io::Result<usize> {
    let compression_header = container.compression_header()?;
    let mut n = 0;

    for slice in container.slices() {
        let slice = slice?;
        let (core_data_src, external_data_srcs) = slice.decode_blocks()?;
        let records = slice.records(
            repository.clone(),
            header,
            &compression_header,
            &core_data_src,
            &external_data_srcs,
        )?;

        for record in &records {
            match scratch.view(RecordRef::Dyn(record), needs) {
                Ok(view) => process_single_record(stats_per_rg, &view, args, ctx),
                Err(e) => warn!("Error decoding record: {e}"),
            }
            n += 1;
        }
    }

    Ok(n)
}

/// Add the statistics of `from` into `into`.
fn merge_stats(into: &mut StatsPerRG, from: StatsPerRG) {
    for (rg_id, collector) in from {
        match into.get_mut(&rg_id) {
            Some(target) => *target += &collector,
            None => {
                into.insert(rg_id, collector);
            }
        }
    }
}

/// Number of BAM records sent to a worker at once.
const BAM_BATCH_SIZE: usize = 1024;

/// A batch of BAM records; the records are reused between batches.
#[derive(Default)]
struct BamBatch {
    records: Vec<bam::Record>,
    len: usize,
}

impl BamBatch {
    /// Fill the batch from the reader; returns `false` at the end of the input.
    fn fill<R: Read>(&mut self, reader: &mut bam::io::Reader<R>) -> io::Result<bool> {
        self.len = 0;
        while self.len < BAM_BATCH_SIZE {
            if self.records.len() == self.len {
                self.records.push(bam::Record::default());
            }
            if reader.read_record(&mut self.records[self.len])? == 0 {
                return Ok(false);
            }
            self.len += 1;
        }
        Ok(true)
    }
}

/// Process a BAM file reading the records in this thread and processing them,
/// in batches, in `threads` worker threads.
fn process_bam_records<R: Read>(
    reader: &mut bam::io::Reader<R>,
    threads: usize,
    args: &Args,
    ctx: &StatsContext,
    progress: &mut Progress,
) -> StatsPerRG {
    let needs = BamStatsCollector::new(args, ctx).needs();

    let (sender, receiver) = mpsc::sync_channel::<BamBatch>(threads * 2);
    let receiver = Mutex::new(receiver);
    // Processed batches come back to be filled again
    let (recycle_sender, recycle_receiver) = mpsc::channel::<BamBatch>();

    thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let recycle_sender = recycle_sender.clone();
                let receiver = &receiver;
                scope.spawn(move || {
                    let mut stats_per_rg: StatsPerRG = HashMap::new();
                    let mut scratch = RecordScratch::default();

                    loop {
                        let batch = receiver.lock().expect("receiver lock poisoned").recv();
                        let Ok(batch) = batch else {
                            break;
                        };

                        for record in &batch.records[..batch.len] {
                            match scratch.view(RecordRef::Bam(record), needs) {
                                Ok(view) => {
                                    process_single_record(&mut stats_per_rg, &view, args, ctx)
                                }
                                Err(e) => warn!("Error decoding record: {e}"),
                            }
                        }

                        // The reader may be done already
                        let _ = recycle_sender.send(batch);
                    }

                    stats_per_rg
                })
            })
            .collect();
        drop(recycle_sender);

        loop {
            let mut batch = recycle_receiver.try_recv().unwrap_or_default();
            let more = match batch.fill(reader) {
                Ok(more) => more,
                Err(e) => {
                    // As in the sequential path, a BAM read error stops the reading
                    warn!(
                        "Error reading record {}: {e}",
                        progress.total_records + batch.len
                    );
                    false
                }
            };

            progress.add(batch.len);
            if batch.len > 0 && sender.send(batch).is_err() {
                break;
            }
            if !more {
                break;
            }
        }

        // Closing the channel stops the workers once it is empty
        drop(sender);

        let mut stats_per_rg: StatsPerRG = HashMap::new();
        for worker in workers {
            let worker_stats = worker.join().expect("BAM worker thread panicked");
            merge_stats(&mut stats_per_rg, worker_stats);
        }
        stats_per_rg
    })
}

/// Process a CRAM file container by container, decoding them in `threads` threads.
///
/// The repository used to decode the records caches every sequence it loads; it is
/// emptied when it holds more than one, once the containers being decoded are done.
fn process_cram(
    reader: &mut cram::io::Reader<File>,
    header: &Header,
    repository: &Repository,
    threads: usize,
    args: &Args,
    ctx: &StatsContext,
    progress: &mut Progress,
) -> Result<StatsPerRG, AppError> {
    let needs = BamStatsCollector::new(args, ctx).needs();

    if threads <= 1 {
        let mut stats_per_rg: StatsPerRG = HashMap::new();
        let mut scratch = RecordScratch::default();
        let mut container = cram::io::reader::Container::default();

        while reader.read_container(&mut container)? > 0 {
            if repository.len() > 1 {
                repository.clear();
            }
            let record_count = container.header().record_count();
            if let Err(e) = process_container(
                &container,
                header,
                repository,
                &mut scratch,
                needs,
                &mut stats_per_rg,
                args,
                ctx,
            ) {
                warn!("Error decoding container: {e}");
            }
            progress.add(record_count);
        }

        return Ok(stats_per_rg);
    }

    let (sender, receiver) = mpsc::sync_channel::<cram::io::reader::Container>(threads * 2);
    let receiver = Mutex::new(receiver);
    // Number of containers sent and not processed yet
    let in_flight = (Mutex::new(0usize), Condvar::new());

    thread::scope(|scope| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(|| {
                    let mut stats_per_rg: StatsPerRG = HashMap::new();
                    let mut scratch = RecordScratch::default();

                    loop {
                        let container = receiver.lock().expect("receiver lock poisoned").recv();
                        let Ok(container) = container else {
                            break;
                        };

                        if let Err(e) = process_container(
                            &container,
                            header,
                            repository,
                            &mut scratch,
                            needs,
                            &mut stats_per_rg,
                            args,
                            ctx,
                        ) {
                            warn!("Error decoding container: {e}");
                        }

                        let (count, done) = &in_flight;
                        *count.lock().expect("counter lock poisoned") -= 1;
                        done.notify_all();
                    }

                    stats_per_rg
                })
            })
            .collect();

        let mut result = Ok(());
        loop {
            let mut container = cram::io::reader::Container::default();
            match reader.read_container(&mut container) {
                Ok(0) => break,
                Ok(_) => {}
                Err(e) => {
                    result = Err(e);
                    break;
                }
            }

            if repository.len() > 1 {
                // Wait for the containers being decoded before emptying the cache
                let (count, done) = &in_flight;
                let mut count = count.lock().expect("counter lock poisoned");
                while *count > 0 {
                    count = done.wait(count).expect("counter lock poisoned");
                }
                repository.clear();
            }

            progress.add(container.header().record_count());
            *in_flight.0.lock().expect("counter lock poisoned") += 1;
            if sender.send(container).is_err() {
                break;
            }
        }

        // Closing the channel stops the workers once it is empty
        drop(sender);

        let mut stats_per_rg: StatsPerRG = HashMap::new();
        for worker in workers {
            let worker_stats = worker.join().expect("CRAM worker thread panicked");
            merge_stats(&mut stats_per_rg, worker_stats);
        }

        result.map(|()| stats_per_rg).map_err(AppError::from)
    })
}

pub fn process_bam(aln_filename: &String, args: &Args) -> Result<(Header, StatsPerRG), AppError> {
    let repository = match &args.fasta {
        Some(fasta) => Some(
            indexed_reader::Builder::default()
                .build_from_path(fasta)
                .map(IndexedReader::new)
                .map(Repository::new)?,
        ),
        None => None,
    };

    // Open input file
    trace!("Opening input file: {aln_filename}");
    let mut reader = AlignmentReader::open(
        aln_filename,
        repository.as_ref(),
        args.decompression_threads(),
    )?;

    // Read the header to position the file pointer
    trace!("Reading alignment header...");
    let header = reader.read_header()?;

    // Statistics comparing against the reference read the FASTA file on their own
    let fasta = match &args.fasta {
        Some(fasta) => Some(IndexedFasta::open(fasta)?),
        None => None,
    };
    let ctx = StatsContext::new(Arc::new(header.clone()), fasta);

    let mut progress = Progress::start();

    // Traverse input file while filling in the stats
    trace!("Processing alignment records...");
    let threads = args.worker_threads().get();
    let stats_per_rg = match &mut reader {
        AlignmentReader::Cram(cram_reader) => {
            let repository = repository.unwrap_or_default();
            process_cram(
                cram_reader,
                &header,
                &repository,
                threads,
                args,
                &ctx,
                &mut progress,
            )?
        }
        AlignmentReader::Bam(bam_reader) if threads > 1 => {
            process_bam_records(bam_reader, threads, args, &ctx, &mut progress)
        }
        AlignmentReader::BamMultithreaded(bam_reader) if threads > 1 => {
            process_bam_records(bam_reader, threads, args, &ctx, &mut progress)
        }
        _ => process_records(&mut reader, &header, args, &ctx, &mut progress),
    };

    progress.finish();

    Ok((header, stats_per_rg))
}

pub fn aggregate_stats(
    stats_per_rg: &StatsPerRG,
    header: &Header,
    args: &Args,
) -> HashMap<AggregationKey, BamStatsCollector> {
    let mut aggregated_stats: StatsPerKey = HashMap::new();
    let read_groups_info = get_read_groups(header);

    for (rg_id, stats_collector) in stats_per_rg {
        let rg_map = read_groups_info.get(rg_id);

        let sample = get_rg_info(rg_map, ReadGroupTag::Sample.as_ref());
        let aggregation_key = match &args.aggregation {
            Aggregation::Sample => AggregationKey::Sample(sample),
            Aggregation::Library => {
                let library = get_rg_info(rg_map, ReadGroupTag::Library.as_ref());
                AggregationKey::Library(sample, library)
            }
        };

        let target_stats_collector = aggregated_stats
            .entry(aggregation_key)
            .or_insert_with(|| BamStatsCollector::new(args, &StatsContext::default()));

        *target_stats_collector += stats_collector;
    }

    aggregated_stats
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::Args;
    use crate::constants::DEFAULT_DUP_TAG;
    use crate::duplicate_stats::DuplicateCounts;
    use crate::duplicate_stats::DuplicateStats;
    use clap::Parser;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf;
    use noodles::sam::header::record::value::map::read_group::tag;
    use noodles::sam::header::record::value::{Map, map::ReadGroup};
    use std::any::TypeId;
    use std::collections::HashSet;

    /// Run all the statistics on a file and return their JSON output per key.
    fn run_all_stats(
        input: &str,
        threads: &str,
    ) -> std::collections::BTreeMap<String, serde_json::Value> {
        let args = Args::parse_from([
            "alnstats",
            "-i",
            input,
            "-f",
            "test_data/hsapiens.GRCh38.hl.fasta",
            "-t",
            threads,
            "--base-distribution",
            "bd.json",
            "--mean-quality-by-cycle",
            "mq.json",
            "--quality-distribution",
            "qd.json",
            "--insert-size",
            "is.json",
            "--alignment-summary",
            "asm.json",
            "-m",
            "metrics.json",
            "-y",
            "yield.json",
        ]);
        let (header, stats_per_rg) = process_bam(&args.input, &args).unwrap();
        let aggregated = aggregate_stats(&stats_per_rg, &header, &args);

        let mut output = std::collections::BTreeMap::new();
        for (key, collector) in &aggregated {
            for stat in collector.stats.values() {
                output.insert(format!("{key:?} {}", stat.kind()), stat.as_json().unwrap());
            }
        }
        output
    }

    #[test]
    fn test_cram_results_do_not_depend_on_threads() {
        // Multi-container CRAM (2 read groups, chr1 end and chr2 start)
        let single = run_all_stats("test_data/test.small.cram", "1");
        let parallel = run_all_stats("test_data/test.small.cram", "4");

        assert_eq!(single.len(), 7);
        let total_reads =
            &single["Library(\"ABA64761\", \"1589AN\") alignment_summary"][2]["TOTAL_READS"];
        // 39018 records, 3 of them supplementary
        assert_eq!(total_reads, 39015);
        assert_eq!(single, parallel);
    }

    #[test]
    fn test_bam_results_do_not_depend_on_threads() {
        // Same records as test.small.cram, in several batches
        let single = run_all_stats("test_data/test.small.bam", "1");
        let parallel = run_all_stats("test_data/test.small.bam", "4");

        assert_eq!(single.len(), 7);
        assert_eq!(single, parallel);
        // And the same results as the CRAM version of the file
        assert_eq!(single, run_all_stats("test_data/test.small.cram", "2"));
    }

    #[test]
    fn test_merge_stats() {
        let args = Args::parse_from(["bamstats", "-i", "test.bam", "-m", "metrics.txt"]);
        let collector = |unpaired| {
            let mut collector = BamStatsCollector::new(&args, &StatsContext::default());
            collector.stats.insert(
                TypeId::of::<DuplicateStats>(),
                Box::new(DuplicateStats::for_test(
                    HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
                    DuplicateCounts {
                        unpaired_reads_examined: unpaired,
                        ..Default::default()
                    },
                )),
            );
            collector
        };

        let mut into = StatsPerRG::new();
        into.insert("rg1".to_string(), collector(10));
        let mut from = StatsPerRG::new();
        from.insert("rg1".to_string(), collector(5));
        from.insert("rg2".to_string(), collector(7));

        merge_stats(&mut into, from);

        let unpaired = |rg: &str| {
            into[rg].stats[&TypeId::of::<DuplicateStats>()]
                .as_any()
                .downcast_ref::<DuplicateStats>()
                .unwrap()
                .unpaired_reads_examined()
        };
        assert_eq!(into.len(), 2);
        assert_eq!(unpaired("rg1"), 15);
        assert_eq!(unpaired("rg2"), 7);
    }

    #[test]
    fn test_get_rg_tag() {
        let record = RecordBuf::builder()
            .set_data(
                [(
                    Tag::new(b'R', b'G'),
                    record_buf::data::field::Value::String("rg1".into()),
                )]
                .into_iter()
                .collect(),
            )
            .build();
        assert_eq!(get_rg_tag(&record), Some("rg1".to_string()));
    }

    #[test]
    fn test_get_rg_info() {
        let mut rg_map = HashMap::new();
        rg_map.insert("SM".to_string(), "sample1".to_string());
        assert_eq!(get_rg_info(Some(&rg_map), "SM"), "sample1".to_string());
        assert_eq!(get_rg_info(Some(&rg_map), "LB"), "unknown".to_string());
    }

    #[test]
    fn test_get_read_groups() {
        let mut header_builder = Header::builder();
        header_builder = header_builder.add_read_group("rg1", Map::<ReadGroup>::default());
        let rg2 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg2", rg2);

        let header = header_builder.build();
        let rg_info = get_read_groups(&header);

        assert_eq!(rg_info.len(), 2);
        assert_eq!(rg_info.get("rg1").unwrap().get("ID").unwrap(), "rg1");
        assert_eq!(rg_info.get("rg2").unwrap().get("SM").unwrap(), "sample1");
    }

    #[test]
    fn test_aggregate_stats_by_sample() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "-a",
            "sample",
        ]);
        let mut stats_per_rg = StatsPerRG::new();

        let mut collector1 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats1 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 10,
                ..Default::default()
            },
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 20,
                ..Default::default()
            },
        );
        collector2
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats2));
        stats_per_rg.insert("rg2".to_string(), collector2);

        let mut header_builder = Header::builder();
        let rg1 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg1", rg1);
        let rg2 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg2", rg2);
        let header = header_builder.build();

        let aggregated_stats = aggregate_stats(&stats_per_rg, &header, &args);

        assert_eq!(aggregated_stats.len(), 1);
        let key = AggregationKey::Sample("sample1".to_string());
        let collector = aggregated_stats.get(&key).unwrap();
        let dup_stats = collector
            .stats
            .get(&TypeId::of::<DuplicateStats>())
            .unwrap()
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(dup_stats.unpaired_reads_examined(), 30);
    }

    #[test]
    fn test_aggregate_stats_by_library() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "-a",
            "library",
        ]);
        let mut stats_per_rg = StatsPerRG::new();

        let mut collector1 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats1 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 10,
                ..Default::default()
            },
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 20,
                ..Default::default()
            },
        );
        collector2
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats2));
        stats_per_rg.insert("rg2".to_string(), collector2);

        let mut header_builder = Header::builder();
        let rg1 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .insert(tag::LIBRARY, b"library1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg1", rg1);
        let rg2 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .insert(tag::LIBRARY, b"library1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg2", rg2);
        let header = header_builder.build();

        let aggregated_stats = aggregate_stats(&stats_per_rg, &header, &args);

        assert_eq!(aggregated_stats.len(), 1);
        let key = AggregationKey::Library("sample1".to_string(), "library1".to_string());
        let collector = aggregated_stats.get(&key).unwrap();
        let dup_stats = collector
            .stats
            .get(&TypeId::of::<DuplicateStats>())
            .unwrap()
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(dup_stats.unpaired_reads_examined(), 30);
    }

    #[test]
    fn test_aggregate_stats_by_library_different_libraries() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "-a",
            "library",
        ]);
        let mut stats_per_rg = StatsPerRG::new();

        let mut collector1 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats1 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 10,
                ..Default::default()
            },
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            DuplicateCounts {
                unpaired_reads_examined: 20,
                ..Default::default()
            },
        );
        collector2
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats2));
        stats_per_rg.insert("rg2".to_string(), collector2);

        let mut header_builder = Header::builder();
        let rg1 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .insert(tag::LIBRARY, b"library1".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg1", rg1);
        let rg2 = Map::<ReadGroup>::builder()
            .insert(tag::SAMPLE, b"sample1".to_vec())
            .insert(tag::LIBRARY, b"library2".to_vec())
            .build()
            .unwrap();
        header_builder = header_builder.add_read_group("rg2", rg2);
        let header = header_builder.build();

        let aggregated_stats = aggregate_stats(&stats_per_rg, &header, &args);

        assert_eq!(aggregated_stats.len(), 2);
        let key = AggregationKey::Library("sample1".to_string(), "library1".to_string());
        let collector = aggregated_stats.get(&key).unwrap();
        let dup_stats = collector
            .stats
            .get(&TypeId::of::<DuplicateStats>())
            .unwrap()
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(dup_stats.unpaired_reads_examined(), 10);

        let key = AggregationKey::Library("sample1".to_string(), "library2".to_string());
        let collector = aggregated_stats.get(&key).unwrap();
        let dup_stats = collector
            .stats
            .get(&TypeId::of::<DuplicateStats>())
            .unwrap()
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(dup_stats.unpaired_reads_examined(), 20);
    }
}

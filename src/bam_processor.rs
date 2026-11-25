use crate::alignment_reader::AlignmentReader;
use crate::bam_stats_collector::BamStatsCollector;
use crate::cli::{Aggregation, Args};
use crate::constants::{RECORDS_LOG_INTERVAL, ReadGroupTag, UNKNOWN};
use crate::error::AppError;
use crate::record_view::{RecordScratch, RecordView, TagValue};
use crate::stats_context::{IndexedFasta, StatsContext};
use log::{info, trace, warn};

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
use std::sync::Arc;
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

fn get_rg_info<'a>(rg_map: Option<&'a HashMap<String, String>>, tag: &str) -> String {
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

    // The repository (used to decode CRAM files) caches every sequence it loads, so
    // it is emptied each time the input moves to another reference sequence
    let mut current_reference_id = None;

    // Statistics comparing against the reference read the FASTA file on their own
    let fasta = match &args.fasta {
        Some(fasta) => Some(IndexedFasta::open(fasta)?),
        None => None,
    };
    let ctx = StatsContext::new(Arc::new(header.clone()), fasta);

    let mut stats_per_rg: StatsPerRG = HashMap::new();

    // Log start information
    let start_time = chrono::Local::now();
    info!(
        "Processing started at {} on host {} by user {}",
        start_time.format("%Y-%m-%d %H:%M:%S"),
        whoami::hostname().unwrap_or_else(|_| "unknown".to_string()),
        whoami::username().unwrap_or_else(|_| "unknown".to_string())
    );

    let start_instant = Instant::now();
    let mut total_records = 0;
    let mut last_log_instant = start_instant;
    let mut last_log_records = 0;

    // Traverse input file while filling in the stats
    trace!("Processing alignment records...");
    // Every collector has the same statistics, so they all need the same fields
    let needs = BamStatsCollector::new(args, &ctx).needs();
    let mut scratch = RecordScratch::default();
    reader.for_each_record(&header, |rec| {
        match rec {
            Ok(record) => {
                if let Some(repository) = &repository {
                    let reference_id = record
                        .as_dyn()
                        .reference_sequence_id(&header)
                        .transpose()
                        .ok()
                        .flatten();
                    if reference_id.is_some() && reference_id != current_reference_id {
                        repository.clear();
                        current_reference_id = reference_id;
                    }
                }
                match scratch.view(record, needs) {
                    Ok(view) => process_single_record(&mut stats_per_rg, &view, args, &ctx),
                    Err(e) => warn!("Error decoding record {total_records}: {e}"),
                }
            }
            Err(e) => warn!("Error reading record {total_records}: {e}"),
        }

        total_records += 1;

        if total_records > 0 && total_records % RECORDS_LOG_INTERVAL == 0 {
            let now = Instant::now();
            let duration_interval = now.duration_since(last_log_instant);
            let elapsed_interval = duration_interval.as_secs_f64();
            let records_interval = total_records - last_log_records;
            let speed = if elapsed_interval > 0.0 {
                records_interval as f64 / elapsed_interval
            } else {
                0.0
            };

            info!(
                "{total_records} elements processed ({:.2} records/s, last interval took {:.2?})...",
                speed, duration_interval
            );

            last_log_instant = now;
            last_log_records = total_records;
        }
    });

    let total_elapsed = start_instant.elapsed();
    let total_elapsed_secs = total_elapsed.as_secs_f64();
    let avg_speed = if total_elapsed_secs > 0.0 {
        total_records as f64 / total_elapsed_secs
    } else {
        0.0
    };

    let end_time = chrono::Local::now();
    info!(
        "Processing finished at {}: {} records processed in {:.2?} (avg speed: {:.2} records/s)",
        end_time.format("%Y-%m-%d %H:%M:%S"),
        total_records,
        total_elapsed,
        avg_speed
    );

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
    use crate::duplicate_stats::DuplicateStats;
    use clap::Parser;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf;
    use noodles::sam::header::record::value::map::read_group::tag;
    use noodles::sam::header::record::value::{Map, map::ReadGroup};
    use std::any::TypeId;
    use std::collections::HashSet;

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
        let args = Args::parse_from(&[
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
            10,
            0,
            0,
            0,
            0,
            0,
            0,
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            20,
            0,
            0,
            0,
            0,
            0,
            0,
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
        let args = Args::parse_from(&[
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
            10,
            0,
            0,
            0,
            0,
            0,
            0,
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            20,
            0,
            0,
            0,
            0,
            0,
            0,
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
        let args = Args::parse_from(&[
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
            10,
            0,
            0,
            0,
            0,
            0,
            0,
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));
        stats_per_rg.insert("rg1".to_string(), collector1);

        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());
        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![DEFAULT_DUP_TAG.as_bytes().try_into().unwrap()]),
            20,
            0,
            0,
            0,
            0,
            0,
            0,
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

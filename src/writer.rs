use crate::bam_processor::{AggregationKey, StatsPerKey};
use crate::cli::Args;
use crate::error::AppError;
use log::trace;
use serde_json::Value;
use std::collections::HashMap;
use std::fs::File;
use std::io::BufWriter;

fn write_output(
    filename: &str,
    data: &serde_json::Map<String, serde_json::Value>,
) -> Result<(), AppError> {
    trace!("Output will be written to: {filename}");
    let file = File::create(filename)?;
    let writer = BufWriter::new(file);
    serde_json::to_writer_pretty(writer, data)?;

    Ok(())
}

fn insert_value(
    target_map: &mut serde_json::Map<String, Value>,
    key: &AggregationKey,
    json_val: Value,
) {
    let (leaf_map, leaf_key) = match key {
        AggregationKey::Sample(sample_name) => (target_map, sample_name.clone()),
        AggregationKey::Library(sample_name, library_name) => {
            let sample_entry = target_map
                .entry(sample_name.clone())
                .or_insert_with(|| Value::Object(serde_json::Map::new()))
                .as_object_mut()
                .unwrap();

            (sample_entry, library_name.clone())
        }
    };

    leaf_map.insert(leaf_key, json_val);
}

pub fn write_results(stats_per_aggregate_key: &StatsPerKey, args: &Args) -> Result<(), AppError> {
    trace!("Generating JSON output...");

    // Every requested output file gets written, even if no statistics ended up in it
    let mut results: HashMap<&str, serde_json::Map<String, Value>> = args
        .output_files()
        .map(|filename| (filename.as_str(), serde_json::Map::new()))
        .collect();

    for (key, stats_collector) in stats_per_aggregate_key {
        for stat in stats_collector.stats.values() {
            if let Some(filename) = args.output_for(&stat.kind()) {
                let destination = results.entry(filename.as_str()).or_default();
                insert_value(destination, key, stat.as_json()?);
            }
        }
    }

    for (filename, data) in &results {
        write_output(filename, data)?;
    }

    Ok(())
}

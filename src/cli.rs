use std::fmt;

use clap::{Parser, ValueEnum};

use crate::constants::{DEFAULT_DUP_TAG, StatisticKind};

#[derive(Debug, Clone, ValueEnum, Default)]
pub enum Aggregation {
    Sample,
    #[default]
    Library,
}

impl fmt::Display for Aggregation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let fmt_str = match self {
            Aggregation::Sample => "sample",
            Aggregation::Library => "library",
        };
        write!(f, "{fmt_str}")
    }
}

/// BAM file statistics calculator.
///
/// It computes yield and duplicate statistics.
/// Duplicate statistics are made to ressemble Picard ones.
#[derive(Debug, Parser)]
#[command(version, about, long_about = None)]
pub struct Args {
    /// The alignment file to process
    #[arg(short, long)]
    pub input: String,

    /// The fasta reference, needed for CRAM files
    #[arg(short, long)]
    pub fasta: Option<String>,

    /// Output file for the duplicate metrics
    #[arg(short, long)]
    pub metrics: Option<String>,

    /// Output file for the aggregate yield results
    #[arg(short, long = "yield", value_name = "YIELD")]
    pub yield_out: Option<String>,

    /// Output file for the base distribution by cycle metrics
    /// (equivalent to Picard CollectBaseDistributionByCycle)
    #[arg(long, value_name = "FILE")]
    pub base_distribution: Option<String>,

    /// The tag names used for marking the duplicate type
    #[arg(short, long, default_values=&[DEFAULT_DUP_TAG])]
    pub duplicate_type_tag: Vec<String>,

    /// Level at which we want the data to be aggregated
    #[arg(short, long, default_value_t)]
    pub aggregation: Aggregation,

    /// Be verbose
    #[command(flatten)]
    pub verbosity: clap_verbosity_flag::Verbosity,
}

impl Args {
    /// Output file associated to a given kind of statistic, if requested.
    pub fn output_for(&self, kind: &StatisticKind) -> Option<&String> {
        match kind {
            StatisticKind::YieldPE | StatisticKind::YieldSE => self.yield_out.as_ref(),
            StatisticKind::Duplicate => self.metrics.as_ref(),
            StatisticKind::BaseDistributionByCycle => self.base_distribution.as_ref(),
        }
    }

    /// All the output files requested by the user.
    pub fn output_files(&self) -> impl Iterator<Item = &String> {
        [&self.yield_out, &self.metrics, &self.base_distribution]
            .into_iter()
            .flatten()
    }
}

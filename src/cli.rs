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

    /// Output file for the mean quality by cycle
    /// (equivalent to Picard MeanQualityByCycle)
    #[arg(long, value_name = "FILE")]
    pub mean_quality_by_cycle: Option<String>,

    /// Output file for the quality score distribution
    /// (equivalent to Picard QualityScoreDistribution)
    #[arg(long, value_name = "FILE")]
    pub quality_distribution: Option<String>,

    /// Output file for the insert size metrics
    /// (equivalent to Picard CollectInsertSizeMetrics)
    #[arg(long, value_name = "FILE")]
    pub insert_size: Option<String>,

    /// Insert size metrics: number of median absolute deviations around the median
    /// used to trim the histogram before computing mean and standard deviation
    #[arg(long, default_value_t = 10.0)]
    pub insert_size_deviations: f64,

    /// Insert size metrics: minimum fraction of read pairs required to report
    /// a pair orientation
    #[arg(long, default_value_t = 0.05)]
    pub insert_size_min_pct: f32,

    /// Insert size metrics: include reads marked as duplicates
    #[arg(long)]
    pub include_duplicates: bool,

    /// Output file for the alignment summary metrics
    /// (equivalent to Picard CollectAlignmentSummaryMetrics).
    /// Mismatch based metrics are only computed when a FASTA reference is provided.
    #[arg(long, value_name = "FILE")]
    pub alignment_summary: Option<String>,

    /// Alignment summary metrics: pairs with a larger insert size are considered chimeric
    #[arg(long, default_value_t = 100_000)]
    pub max_insert_size: u64,

    /// The tag names used for marking the duplicate type
    #[arg(short, long, default_values=&[DEFAULT_DUP_TAG])]
    pub duplicate_type_tag: Vec<String>,

    /// Level at which we want the data to be aggregated
    #[arg(short, long, default_value_t)]
    pub aggregation: Aggregation,

    /// Number of worker threads, used to process BAM records and to decode CRAM
    /// containers (default: the available cores, up to 8)
    #[arg(short, long)]
    pub threads: Option<std::num::NonZeroUsize>,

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
            StatisticKind::MeanQualityByCycle => self.mean_quality_by_cycle.as_ref(),
            StatisticKind::QualityScoreDistribution => self.quality_distribution.as_ref(),
            StatisticKind::InsertSize => self.insert_size.as_ref(),
            StatisticKind::AlignmentSummary => self.alignment_summary.as_ref(),
        }
    }

    /// All the output files requested by the user.
    pub fn output_files(&self) -> impl Iterator<Item = &String> {
        [
            &self.yield_out,
            &self.metrics,
            &self.base_distribution,
            &self.mean_quality_by_cycle,
            &self.quality_distribution,
            &self.insert_size,
            &self.alignment_summary,
        ]
        .into_iter()
        .flatten()
    }
}

impl Args {
    /// Number of worker threads (CRAM decoding and record processing).
    pub fn worker_threads(&self) -> std::num::NonZeroUsize {
        const DEFAULT_MAX_THREADS: usize = 8;
        self.threads.unwrap_or_else(|| {
            let cores = std::thread::available_parallelism().map_or(1, usize::from);
            std::num::NonZeroUsize::new(cores.min(DEFAULT_MAX_THREADS))
                .unwrap_or(std::num::NonZeroUsize::MIN)
        })
    }

    /// Number of BAM decompression threads, given the number of worker threads.
    pub fn decompression_threads(&self) -> std::num::NonZeroUsize {
        let workers = self.worker_threads().get();
        if workers == 1 {
            return std::num::NonZeroUsize::MIN;
        }
        // Two decompression threads keep up with the thread reading the records
        // (measured); more only add system time
        const MAX_DECOMPRESSION_THREADS: usize = 2;
        std::num::NonZeroUsize::new(workers.min(MAX_DECOMPRESSION_THREADS))
            .unwrap_or(std::num::NonZeroUsize::MIN)
    }
}

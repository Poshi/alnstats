use crate::error::AppError;
use std::any::TypeId;
use std::collections::HashMap;
use std::ops::AddAssign;
use std::sync::Arc;

#[cfg(test)]
use noodles::sam::alignment::Record;

use crate::alignment_summary_stats::AlignmentSummaryStats;
use crate::base_distribution_stats::BaseDistributionByCycleStats;
use crate::cli::Args;
use crate::duplicate_stats::DuplicateStats;
use crate::insert_size_stats::{InsertSizeParams, InsertSizeStats};
use crate::mean_quality_by_cycle_stats::MeanQualityByCycleStats;
use crate::quality_distribution_stats::QualityScoreDistributionStats;
use crate::record_view::{Needs, RecordView};
use crate::statistic::Statistic;
use crate::stats_context::StatsContext;
use crate::yield_stats::PEYieldStats;

pub struct BamStatsCollector {
    pub stats: HashMap<TypeId, Box<dyn Statistic>>,
}

impl BamStatsCollector {
    pub fn new(args: &Args, ctx: &StatsContext) -> Self {
        let mut stats: HashMap<TypeId, Box<dyn Statistic>> = HashMap::new();

        if args.metrics.is_some() {
            stats.insert(
                TypeId::of::<DuplicateStats>(),
                Box::new(DuplicateStats::new(&args.duplicate_type_tag)),
            );
        }

        if args.yield_out.is_some() {
            stats.insert(
                TypeId::of::<PEYieldStats>(),
                Box::new(PEYieldStats::default()),
            );
        }

        if args.base_distribution.is_some() {
            stats.insert(
                TypeId::of::<BaseDistributionByCycleStats>(),
                Box::new(BaseDistributionByCycleStats::default()),
            );
        }

        if args.insert_size.is_some() {
            stats.insert(
                TypeId::of::<InsertSizeStats>(),
                Box::new(InsertSizeStats::new(
                    InsertSizeParams {
                        deviations: args.insert_size_deviations,
                        minimum_pct: f64::from(args.insert_size_min_pct),
                        include_duplicates: args.include_duplicates,
                    },
                    Arc::clone(&ctx.header),
                )),
            );
        }

        if args.alignment_summary.is_some() {
            stats.insert(
                TypeId::of::<AlignmentSummaryStats>(),
                Box::new(AlignmentSummaryStats::new(ctx, args.max_insert_size)),
            );
        }

        if args.mean_quality_by_cycle.is_some() {
            stats.insert(
                TypeId::of::<MeanQualityByCycleStats>(),
                Box::new(MeanQualityByCycleStats::default()),
            );
        }

        if args.quality_distribution.is_some() {
            stats.insert(
                TypeId::of::<QualityScoreDistributionStats>(),
                Box::new(QualityScoreDistributionStats::default()),
            );
        }

        Self { stats }
    }

    /// The record fields the statistics of this collector need decoded.
    pub fn needs(&self) -> Needs {
        self.stats
            .values()
            .fold(Needs::default(), |needs, stat| needs | stat.needs())
    }

    pub fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError> {
        for stat in self.stats.values_mut() {
            stat.add_view(view)?
        }

        Ok(())
    }

    #[cfg(test)]
    pub fn add_record(&mut self, record: &dyn Record) -> Result<(), AppError> {
        for stat in self.stats.values_mut() {
            stat.add_record(record)?
        }

        Ok(())
    }
}

impl AddAssign<&Self> for BamStatsCollector {
    fn add_assign(&mut self, rhs: &Self) {
        for (type_id, stat) in &rhs.stats {
            if let Some(self_stat) = self.stats.get_mut(type_id) {
                self_stat.add_assign_to_statistic(stat.as_ref());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::Args;
    use crate::duplicate_stats::DuplicateCounts;

    use clap::Parser;
    use std::collections::HashSet;

    #[test]
    fn test_new_no_stats() {
        let args = Args::parse_from(["bamstats", "-i", "test.bam"]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert!(collector.stats.is_empty());
    }

    #[test]
    fn test_new_with_metrics() {
        let args = Args::parse_from(["bamstats", "-i", "test.bam", "-m", "metrics.txt"]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 1);
        assert!(
            collector
                .stats
                .contains_key(&TypeId::of::<DuplicateStats>())
        );
    }

    #[test]
    fn test_new_with_yield() {
        let args = Args::parse_from(["bamstats", "-i", "test.bam", "--yield", "yield.txt"]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 1);
        assert!(collector.stats.contains_key(&TypeId::of::<PEYieldStats>()));
    }

    #[test]
    fn test_new_with_base_distribution() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "--base-distribution",
            "bd.json",
        ]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 1);
        assert!(
            collector
                .stats
                .contains_key(&TypeId::of::<BaseDistributionByCycleStats>())
        );
    }

    #[test]
    fn test_new_with_insert_size() {
        let args = Args::parse_from(["bamstats", "-i", "test.bam", "--insert-size", "is.json"]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 1);
        assert!(
            collector
                .stats
                .contains_key(&TypeId::of::<InsertSizeStats>())
        );
    }

    #[test]
    fn test_new_with_alignment_summary() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "--alignment-summary",
            "asm.json",
        ]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 1);
        assert!(
            collector
                .stats
                .contains_key(&TypeId::of::<AlignmentSummaryStats>())
        );
    }

    #[test]
    fn test_new_with_all_stats() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "--yield",
            "yield.txt",
        ]);
        let collector = BamStatsCollector::new(&args, &StatsContext::default());
        assert_eq!(collector.stats.len(), 2);
        assert!(
            collector
                .stats
                .contains_key(&TypeId::of::<DuplicateStats>())
        );
        assert!(collector.stats.contains_key(&TypeId::of::<PEYieldStats>()));
    }

    #[test]
    fn test_add_assign() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "--yield",
            "yield.txt",
        ]);
        let mut collector1 = BamStatsCollector::new(&args, &StatsContext::default());
        let mut collector2 = BamStatsCollector::new(&args, &StatsContext::default());

        let dup_stats1 = DuplicateStats::for_test(
            HashSet::from_iter(vec![*b"XT"]),
            DuplicateCounts {
                unmapped_reads: 10,
                ..Default::default()
            },
        );
        collector1
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats1));

        let dup_stats2 = DuplicateStats::for_test(
            HashSet::from_iter(vec![*b"XT"]),
            DuplicateCounts {
                unmapped_reads: 20,
                ..Default::default()
            },
        );
        collector2
            .stats
            .insert(TypeId::of::<DuplicateStats>(), Box::new(dup_stats2));

        collector1 += &collector2;

        let final_stats = collector1.stats[&TypeId::of::<DuplicateStats>()]
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(final_stats.unmapped_reads(), 30);
    }

    #[test]
    fn test_add_assign_panic() {
        let args1 = Args::parse_from(["bamstats", "-i", "test.bam", "-m", "metrics.txt"]);
        let mut collector1 = BamStatsCollector::new(&args1, &StatsContext::default());

        let args2 = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "--yield",
            "yield.txt",
        ]);
        let collector2 = BamStatsCollector::new(&args2, &StatsContext::default());

        collector1 += &collector2;
    }

    #[test]
    fn test_add_record() {
        let args = Args::parse_from([
            "bamstats",
            "-i",
            "test.bam",
            "-m",
            "metrics.txt",
            "--yield",
            "yield.txt",
        ]);
        let mut collector = BamStatsCollector::new(&args, &StatsContext::default());
        let record = noodles::sam::alignment::RecordBuf::builder()
            .set_flags(noodles::sam::alignment::record::Flags::empty())
            .build();

        collector.add_record(&record).unwrap();

        let dup_stats = collector.stats[&TypeId::of::<DuplicateStats>()]
            .as_any()
            .downcast_ref::<DuplicateStats>()
            .unwrap();
        assert_eq!(dup_stats.unpaired_reads_examined(), 1);

        let yield_stats = collector.stats[&TypeId::of::<PEYieldStats>()]
            .as_any()
            .downcast_ref::<PEYieldStats>()
            .unwrap();
        assert_eq!(yield_stats.singleton().n_reads(), 1);
        assert_eq!(yield_stats.first_end().n_reads(), 0);
        assert_eq!(yield_stats.second_end().n_reads(), 0);
        assert_eq!(yield_stats.other().n_reads(), 0);
    }
}

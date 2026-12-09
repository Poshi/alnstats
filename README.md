# alnstats

`alnstats` is a high-performance command-line tool designed to calculate yield and duplicate statistics from BAM, SAM, or CRAM alignment files. Its duplicate statistics are designed to be compatible with and resemble those produced by Picard's MarkDuplicates.

## Features

- **Yield Statistics**: Computes read counts, total bases, and clipped yield for both single-end (SE) and paired-end (PE) data.
- **Duplicate Statistics**: Provides detailed metrics on duplication rates, optical duplicates, and estimated library size.
- **Base Distribution by Cycle**: Per-cycle base composition, equivalent to Picard's CollectBaseDistributionByCycle.
- **Mean Quality by Cycle**: Mean base quality per sequencing cycle, equivalent to Picard's MeanQualityByCycle.
- **Quality Score Distribution**: Number of bases per quality score, equivalent to Picard's QualityScoreDistribution.
- **Insert Size Metrics**: Insert size distribution per pair orientation, equivalent to Picard's CollectInsertSizeMetrics.
- **Alignment Summary Metrics**: Read, alignment, mismatch, clipping and chimera metrics, equivalent to Picard's CollectAlignmentSummaryMetrics.
- **Aggregation**: Supports aggregating statistics at the Sample or Library level, based on the Read Group information in the alignment header.
- **Format Support**: Handles BAM, SAM, and CRAM files (CRAM requires a FASTA reference).
- **Performance**: Multithreaded BAM decompression and processing, and parallel CRAM decoding, with real-time progress updates including processing speed and interval duration.

## Usage

```bash
alnstats [OPTIONS] --input <INPUT>
```

### Parameters and Options

| Option | Short | Long | Description |
| :--- | :--- | :--- | :--- |
| **Input** | `-i` | `--input` | **Required**. The alignment file (BAM/SAM/CRAM) to process. |
| **FASTA** | `-f` | `--fasta` | The reference FASTA file (indexed). Required for decoding CRAM files and for the mismatch metrics of `--alignment-summary`. |
| **Metrics** | `-m` | `--metrics` | Output file path for duplicate metrics (JSON format). |
| **Yield** | `-y` | `--yield` | Output file path for aggregate yield results (JSON format). |
| **Base distribution** | | `--base-distribution` | Output file path for base distribution by cycle metrics (JSON format). |
| **Mean quality** | | `--mean-quality-by-cycle` | Output file path for the mean quality by cycle (JSON format). |
| **Quality distribution** | | `--quality-distribution` | Output file path for the quality score distribution (JSON format). |
| **Insert size** | | `--insert-size` | Output file path for insert size metrics (JSON format). |
| | | `--insert-size-deviations` | Histogram trimming for mean/SD, in MADs around the median (default: `10.0`). |
| | | `--insert-size-min-pct` | Minimum fraction of pairs needed to report an orientation (default: `0.05`). |
| | | `--include-duplicates` | Include duplicate reads in the insert size metrics. |
| **Alignment summary** | | `--alignment-summary` | Output file path for alignment summary metrics (JSON format). |
| | | `--max-insert-size` | Pairs with a larger insert size are considered chimeric (default: `100000`). |
| **Tags** | `-d` | `--duplicate-type-tag` | Tag names used for marking duplicate types (default: `dt`). Can be specified multiple times. |
| **Threads** | `-t` | `--threads` | Number of worker threads used to process BAM records and to decode CRAM containers in parallel (default: the available cores, up to 8). |
| **Aggregation** | `-a` | `--aggregation` | Level of data aggregation: `sample` or `library` (default: `library`). |
| **Verbosity** | `-v` | `--verbose` | Increase logging verbosity (can be used multiple times). |
| **Help** | `-h` | `--help` | Print help information. |
| **Version** | `-V` | `--version` | Print version information. |

## Output Files

`alnstats` generates several types of output in JSON format, depending on the options provided.

### Duplicate Metrics (`--metrics`)

This file contains statistics about duplicate reads, aggregated by the chosen level (Sample or Library).

| Field | Description |
| :--- | :--- |
| `UNPAIRED_READS_EXAMINED` | Number of mapped reads examined which belong to an unpaired read or a pair where one end is unmapped. |
| `READ_PAIRS_EXAMINED` | Number of mapped read pairs examined. |
| `SECONDARY_OR_SUPPLEMENTARY_RDS` | Number of reads marked as secondary or supplementary alignments (ignored for duplicate counting). |
| `UNMAPPED_READS` | Total number of unmapped reads encountered. |
| `UNPAIRED_READ_DUPLICATES` | Number of unpaired reads marked as duplicates. |
| `READ_PAIR_DUPLICATES` | Number of read pairs marked as duplicates. |
| `READ_PAIR_OPTICAL_DUPLICATES` | Number of read pairs marked as optical duplicates (based on the provided tags). |
| `PERCENT_DUPLICATION` | The percentage of reads that are marked as duplicates. |
| `ESTIMATED_LIBRARY_SIZE` | An estimate of the number of unique molecules in the library. |

### Yield Results (`--yield`)

This file contains yield statistics for the processed alignments.

#### Paired-End (PE) Yield

For paired-end data, metrics are provided for both `first_end` and `second_end`:

| Field | Description |
| :--- | :--- |
| `n_reads` | Total number of mapped reads. |
| `max_length` | The maximum read length observed. |
| `clipped_yield` | Total number of bases that are aligned (excluding soft/hard clips). |
| `total_yield` | Total number of bases in the reads (including clips). |

#### Single-End (SE) Yield

For single-end data, the same fields (`n_reads`, `max_length`, `clipped_yield`, `total_yield`) are provided at the root of the aggregation key.

### Base Distribution by Cycle (`--base-distribution`)

Equivalent to Picard's `CollectBaseDistributionByCycle`. For each aggregation key, a list of rows (one per cycle) is produced. Secondary and supplementary alignments are ignored. As in Picard, bases are counted as stored in the record, with the cycle order reversed for reads aligned to the negative strand. Second end cycles are numbered after the last first end cycle.

| Field | Description |
| :--- | :--- |
| `READ_END` | `1` for first end (or unpaired) reads, `2` for second end reads. |
| `CYCLE` | The sequencing cycle (1-based). |
| `PCT_A`, `PCT_C`, `PCT_G`, `PCT_T`, `PCT_N` | Percentage of each base call in that cycle. |

### Mean Quality by Cycle (`--mean-quality-by-cycle`)

Equivalent to Picard's `MeanQualityByCycle`. For each aggregation key, a list of rows (one per cycle) is produced. Secondary and supplementary alignments are ignored. As in Picard, the cycle order is reversed for reads aligned to the negative strand, second end cycles are numbered after the last first end cycle, and first end cycles whose qualities are all 0 are not reported.

| Field | Description |
| :--- | :--- |
| `CYCLE` | The sequencing cycle (1-based). |
| `MEAN_QUALITY` | Mean base quality in that cycle. |
| `MEAN_ORIGINAL_QUALITY` | Mean original base quality (`OQ` tag) in that cycle; only present when some read has an `OQ` tag. |

### Quality Score Distribution (`--quality-distribution`)

Equivalent to Picard's `QualityScoreDistribution`. For each aggregation key, a list of rows (one per observed quality score) is produced. Secondary and supplementary alignments, and no-call bases (`N`), are ignored.

| Field | Description |
| :--- | :--- |
| `QUALITY` | The base quality score. |
| `COUNT_OF_Q` | Number of bases with that quality. |
| `COUNT_OF_OQ` | Number of bases with that original quality (`OQ` tag); only present when some read has an `OQ` tag. |

### Insert Size Metrics (`--insert-size`)

Equivalent to Picard's `CollectInsertSizeMetrics`. Only the second read of each pair is used, and only when both reads are mapped, the record is primary, it is not a duplicate (unless `--include-duplicates`) and its template length is non-zero. The insert size is the absolute template length (`TLEN`).

For each aggregation key the output contains:

- `METRICS`: one entry per pair orientation (`FR`, `RF`, `TANDEM`) holding at least `--insert-size-min-pct` of the pairs.
- `HISTOGRAM`: per reported orientation, a list of `[insert_size, count]` pairs, trimmed at `median + deviations * MAD` as Picard does.

| Field | Description |
| :--- | :--- |
| `MEDIAN_INSERT_SIZE` | Median insert size. |
| `MODE_INSERT_SIZE` | Most frequent insert size. |
| `MEDIAN_ABSOLUTE_DEVIATION` | Median absolute deviation of the insert size distribution. |
| `MIN_INSERT_SIZE`, `MAX_INSERT_SIZE` | Smallest and largest insert size. |
| `MEAN_INSERT_SIZE`, `STANDARD_DEVIATION` | Mean and standard deviation, computed on the trimmed histogram. |
| `READ_PAIRS` | Number of pairs in this orientation. |
| `PAIR_ORIENTATION` | `FR`, `RF` or `TANDEM`. |
| `WIDTH_OF_X_PERCENT` | Width of the window centered on the median holding X% of the pairs (X = 10, 20, ..., 90, 95, 99). |

### Alignment Summary Metrics (`--alignment-summary`)

Equivalent to Picard's `CollectAlignmentSummaryMetrics`. For each aggregation key, a list of rows is produced, one per `CATEGORY`: `FIRST_OF_PAIR`, `SECOND_OF_PAIR` and `PAIR` for paired reads, and `UNPAIRED` for fragment reads (a category is only present when it has reads).

As in Picard (3.5), secondary and supplementary alignments are ignored. A read is considered high quality (`HQ`) when its mapping quality is at least 20.

Only `PF_HQ_MEDIAN_MISMATCHES`, `PF_MISMATCH_RATE` and `PF_HQ_ERROR_RATE` require the `--fasta` reference; without it they are `null` (Picard reports them as 0). The reference is loaded one sequence at a time, so a coordinate sorted input is recommended.

| Field | Description |
| :--- | :--- |
| `TOTAL_READS` | Total number of primary reads. |
| `PF_READS`, `PCT_PF_READS` | Reads passing the vendor quality filter, and their fraction of `TOTAL_READS`. |
| `PF_NOISE_READS` | PF reads marked as noise (`XN:i:1`). |
| `PF_READS_ALIGNED`, `PCT_PF_READS_ALIGNED` | PF reads aligned to the reference, and their fraction of `PF_READS`. |
| `PF_ALIGNED_BASES` | Aligned bases (`M`, `=`, `X`) of the PF aligned reads. |
| `PF_HQ_ALIGNED_READS`, `PF_HQ_ALIGNED_BASES` | Same as above, for high quality reads. |
| `PF_HQ_ALIGNED_Q20_BASES` | High quality aligned bases with a base quality of at least 20. |
| `PF_HQ_MEDIAN_MISMATCHES` | Median number of mismatches in high quality reads; as in Picard, the other aligned reads are included with 0 mismatches (needs `--fasta`). |
| `PF_MISMATCH_RATE` | Mismatching aligned bases / `PF_ALIGNED_BASES` (needs `--fasta`). |
| `PF_HQ_ERROR_RATE` | Mismatching HQ aligned bases / `PF_HQ_ALIGNED_BASES` (needs `--fasta`). |
| `PF_INDEL_RATE` | Insertion and deletion events / `PF_ALIGNED_BASES`. |
| `MEAN_READ_LENGTH`, `SD_READ_LENGTH`, `MEDIAN_READ_LENGTH`, `MAD_READ_LENGTH`, `MIN_READ_LENGTH`, `MAX_READ_LENGTH` | Read length distribution of the PF reads (stored bases, hard clips excluded). |
| `MEAN_ALIGNED_READ_LENGTH` | Mean aligned length (`M`, `I`, `=`, `X`) over all PF reads, unaligned reads counting as zero. |
| `READS_ALIGNED_IN_PAIRS`, `PCT_READS_ALIGNED_IN_PAIRS` | Aligned reads whose mate is also aligned. |
| `PF_READS_IMPROPER_PAIRS`, `PCT_PF_READS_IMPROPER_PAIRS` | Aligned paired reads not flagged as properly paired. |
| `BAD_CYCLES` | Cycles where at least 80% of the reads have a no-call (or, for aligned reads, a mismatch). For `PAIR`, the sum of both ends. |
| `STRAND_BALANCE` | Fraction of aligned reads on the forward strand. |
| `PCT_CHIMERAS` | Fraction of HQ pairs mapped to different chromosomes, with an insert size above `--max-insert-size`, with an orientation other than `FR`, or with a supplementary alignment (`SA` tag). |
| `PCT_ADAPTER` | Fraction of PF reads, unmapped or mapped with MAPQ 0, starting with a known Illumina adapter sequence. |
| `PCT_SOFTCLIP`, `PCT_HARDCLIP` | Soft/hard clipped bases of PF aligned reads / total bases of the PF reads (this is what Picard computes, despite its documentation mentioning `PF_ALIGNED_BASES`). |
| `AVG_POS_3PRIME_SOFTCLIP_LENGTH` | Average length of the 3' soft clip, among reads with one. |

## Requirements

- Rust 1.91.0 or newer.
- For CRAM processing, the corresponding reference FASTA file must be available.

## Installation

To build `alnstats` from source:

```bash
cargo build --release
```

The resulting binary will be located at `target/release/alnstats`.

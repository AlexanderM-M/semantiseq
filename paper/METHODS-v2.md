# Bioinformatics Advances benchmark protocol

Target: **Bioinformatics Advances, Application Note**. The main paper is scoped
to semantic file comparison and a compact pipeline-regression use case. It does
not evaluate variant-calling accuracy, clinical validity, or every optional
SemantiSeq feature. Current journal limits are four pages, a 200-word abstract,
15 references, and three figures or tables in total:
https://academic.oup.com/bioinformaticsadvances/pages/author-guidelines

## Design and ground truth

The expanded suite contains **125 distinct cases**. These are constructed tasks,
not 125 independent biological replicates. Accuracy denominators count each
sample/case/method once; runtime repeats do not increase those denominators.

* Five biological BAM samples span 2,784–7,838,500 records. Each has four
  preserving transformations (recompression, query-name sort, reverse shard
  merge, metadata-only header rewrite), five deliberately non-equivalent
  transformations (one removed record, changed MAPQ, duplicate flag, auxiliary
  tag, or position), and a BAM–CRAM conversion: **50 cases**.
* Nine final pipeline SV callsets contain 2,066–6,599 records with genotypes.
  Each has four preserving cases (BGZF compression, BCF encoding, record order,
  provenance metadata) and four non-equivalent cases (record removal, genotype,
  QUAL, new structural FILTER definition): **72 cases**.
* A deterministic subset of 100 explicit, biallelic ClinVar indels is checked
  against the local hg38 sequence. One matching upstream base is prepended to
  REF and ALT, shifting POS back by one. The padded representation must differ
  before normalization and agree after normalization. A record-removal control
  must remain different after normalization: **three cases**.

BAM perturbations modify the first eligible record and preparation fails if no
record is modified. The duplicate-flag control uses the first primary record,
which can be unmapped; its scope must be stated when interpreting comparators.
Preserving BAM commands operate on original biological records. Recompression
uses `--no-PG` to avoid confounding this case with a program-header change.

CRAM output uses **version 3.0**, `store_md=1`, and `store_nm=1` so the pinned
Picard/HTSJDK can read it and original MD/NM values are preserved. The initial
3.1 pilot exposed Picard's unsupported codec version and is not mixed with the
shared-format benchmark. Reference names and lengths match all 455 BAM contigs.
The original BAM dictionaries lack M5 checksums; matching names and lengths do
not independently prove reference sequence identity.

SV baselines are derived, pseudonymized copies. Preparation declares the
standard END INFO field when absent and writes a stable HTSlib representation
before creating both sides of each comparison. This avoids an invalid BCF
serialization caused by an undeclared END field on symbolic records. Input
SHA-256 values identify the original callsets; generated baseline checksums
identify the derived records actually measured. Original input files are never
modified. Source paths are retained only in an ignored local manifest.

ClinVar selection is deterministic file order, limited to explicit A/C/G/T
alleles of unequal length, at most 50 bases, with a matching reference and
available preceding base. Prefix mapping from numbered contigs to `chr` names
is validated against FASTA sequence. Selection counts and rejected REF matches
are recorded in `paper/work-v2/ClinVar/selection.json`. The public HG008 VCFs
were excluded from normalization because their declared reference differs from
the local hg38 sequence at some explicit-allele loci. The normalization controls
test the integration and preservation behavior, not independence from bcftools:
SemantiSeq and the record-text baseline use the same bundled bcftools engine.

## Comparator semantics

| Method | Configuration and interpretation |
|---|---|
| SemantiSeq | Strict logical-record and structural-header comparison; development build `1.1.1.dev0`, with its exact source archived. |
| SHA-256 | Byte equality baseline. Different compression, encoding, order, or header text is expected to change its verdict. |
| samtools default | `checksum -T`; primary-read content checks, selected tags and flag bits, order independent. |
| samtools all | `checksum -a -T`; **order sensitive**, with sanitization and selected tag exclusions. Useful as a conversion-check configuration, not an order-independent semantic comparator. |
| samtools configured | `checksum -T -P -C -M -c -b 0xfff -f 0 -F 0 -t '*'`; order independent, all alignments and tags, no requested sanitization. Empirical limitations remain visible. |
| Picard default | CompareSAMs defaults with `VALIDATION_STRINGENCY=SILENT` and a 24 GB heap. |
| Picard configured | Also `LENIENT_HEADER=true COMPARE_MQ=true`; retain actual observed limitations, including the selected MAPQ control. |
| bcftools record text | Decode to VCF, sort complete record lines, SHA-256 the resulting text; headers excluded. Python/pysam startup, decoding, sorting, and hashing are all timed. This is a transparent constructed baseline, not a dedicated semantic-comparison product. |

Picard comparisons with mismatching coordinate/query-name sort orders are marked
**unsupported** and omitted from agreement denominators. Unsupported cases and
execution errors are not called incorrect classifications. All actual verdicts
are retained, including disagreements caused by deliberately different tool
semantics. There is no aggregate "best accuracy" ranking. Figures report
agreement with each explicitly declared task, with supported sample counts.

Sources: https://www.htslib.org/doc/samtools-checksum.html and
https://gatk.broadinstitute.org/hc/en-us/articles/21905081889563-CompareSAMs-Picard
plus the pinned executables' help and recorded commands.

## Resource measurement

Recompression, BAM–CRAM, and VCF–BCF cases have **three repeats** per method and
sample. Other deterministic correctness cases run once. All case/method/repeat
tuples within a sample are shuffled with seed `20260907`. No SemantiSeq cache
is requested. Both input files are read for every invocation. Alignment jobs
receive eight CPUs; variant jobs receive two. Methods retain their documented
threading capabilities, so equal allocation does not imply equal CPU usage.
Reads use the shared cluster filesystem, without an enforced cold-cache policy.
Host, platform, allocation, environment, commands, and source identity are saved.

To shorten completion time, the largest sample's serial job was stopped after
49 completed rows on 7 September 2026. Every completed row was retained. The
remaining 49 comparisons were assigned once each to three jobs on separate
nodes (n29, n30, n49), each with the original eight CPUs and 32 GiB allocation.
The original seeded order is preserved within each assigned subsequence;
assignment balances predeclared method-cost estimates, not observed verdicts
or the fastest replicate. Any interrupted invocation without a completed row
is repeated in full. Frozen measurement functions, software, commands, and
repeat counts are unchanged. Concurrent shared-filesystem access and different
nodes can affect timings: this scheduling amendment limits interpretation of
pooled resource summaries and is retained in provenance. The original prefix,
assignment plan, per-worker measurements, commands, and node/job identities are
preserved under `results/v2/continuation/`. The 98-row sample is validated for
exact coverage and absence of duplicates before replacing its canonical table.

Wall time is elapsed time for the complete command. Checksum methods process
the two inputs separately: times are summed, RSS estimates take the maximum.
GNU time records kernel-reported maximum individual-process RSS, which survives
very short commands. A 10 ms psutil sampler also records the simultaneous RSS
sum of descendant processes. The reported estimate is the maximum of these two
values; both components are retained. This is **not an exact process-tree peak**:
sampling can miss short overlapping peaks, and RSS sums can double-count shared
pages. It avoids treating a missed poll as zero memory. Nonpositive kernel RSS
is a measurement error. This method differs from v1; resource values are not
pooled between benchmark versions.

Plots show individual repeats, medians, and min–max bars. Tables also give the
quartiles. Three repeats characterize observed variability, not a precise
confidence interval. The VCF inputs are small and startup costs matter; no
large-cohort VCF scalability claim follows from these measurements. Differences
in file size across BAM samples also reflect read lengths and content, not only
record count. Runtime is interpreted alongside field coverage, not as evidence
that SemantiSeq is faster than partial checksums.

## Software correction and validation

Alignment `@SQ UR` is treated as provenance. `M5` is compared case-insensitively
when present in both headers; one missing M5 does not by itself make otherwise
matching dictionaries different. Conflicting declared checksums, contig names,
lengths, other structural dictionary values, and read groups still fail.
Absence of a checksum is unknown reference identity, not evidence of equality.
Compact baselines remain conservative hashes of declared structure and can
reject checksum additions/removals. Unit tests cover the corrected pairwise
behavior and retained structural conflicts. The development version changes
cache keys so the corrected build is distinguishable from 1.1.0.

The expected full matrix has **769 planned rows**, including **10 unsupported**
Picard sorting entries. Validation checks exact keys, metadata, nonzero RSS,
derived classifications, repeat consistency, execution errors, and SemantiSeq
control failures before producing final tables and figures. Failed controls
remain in raw logs and block publication outputs pending investigation.

The pipeline example compares a preserving BAM stage followed by a VCF stage.
The passing scenario uses BCF re-encoding; the failing scenario changes a
genotype and must return exit code 1 with the variant stage identified as the
first divergence. It uses real records from separate BAM and variant sources
as a controlled software integration example, not a claim of matched samples
or an observed clinical pipeline regression.

## Publication outputs and remaining manuscript work

Figure 1 shows task-specific agreement and unsupported combinations. Figure 2
shows resource costs and variation for BAM, CRAM, and VCF/BCF. The workflow
example supplies a concrete use case in the text. Detailed configurations,
raw runs, and additional results belong in supplementary material.

Before submission: freeze successful results, write the Application Note,
document a permitted access route for biological inputs or provide a public
reproduction dataset, and archive source plus results. Pseudonymized filenames
alone do not make biological data publicly distributable. The journal requires
a data-availability statement and public data/code where ethically possible.

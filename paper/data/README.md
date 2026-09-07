# Benchmark data

The local dataset contains five real biological BAM shard collections and their
existing merged BAMs. Samples are pseudonymized as `Sample1` through `Sample5`,
ordered by merged BAM size. Source identifiers are not included in tracked
files.

`raw/` is ignored by Git. Each sample has this layout:

```text
raw/Sample1/
├── Sample1.merged.bam
├── Sample1.merged.bam.bai
└── shards/
    ├── shard-0001.bam
    └── ...
```

The benchmark creates only derived copies of these real records. It does not
use simulated reads. Record-level perturbation cases alter copies of real BAMs
to provide known-positive controls; the original inputs are never modified.

The v2 suite also uses nine final structural-variant VCFs from the local pipeline
and 100 reference-matching explicit ClinVar indels. `variants.tsv` records source
checksums and pseudonymous labels. `variant-sources.local.tsv` retains local
source paths and is ignored by Git. Derived VCF/BCF files, normalization
selection details, and BAM/CRAM files are under `../work-v2/`. The final audit
writes checksums for every distinct measured input and the reference to
`../results/v2/input-files.tsv`. See `../METHODS-v2.md` for baseline preparation,
normalization truth construction, and limits on interpreting these datasets.

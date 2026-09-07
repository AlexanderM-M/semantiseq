# Public synthetic reproduction example

This example generates 100 artificial alignment records and 20 artificial
variants on an artificial reference. It contains no biological samples and
requires no clinical-data access. It demonstrates the comparison/reporting
workflow; it does not reproduce the performance or biological coverage of the
125-case benchmark, and is not included in that benchmark's denominators.

From a checkout of the evaluated SemantiSeq development version, using Python
3.11 and pysam 0.23.0 (as in the benchmark environment):

```bash
python -m pip install -e .
python paper/scripts/public_example.py --output /tmp/semantiseq-public-example
```

The output directory must not already exist. The script makes BAM, CRAM 3.0,
VCF, and BCF inputs and runs two batch scenarios:

1. BAM-to-CRAM and VCF-to-BCF recoding: both stages pass, exit code 0.
2. The same alignment comparison plus one changed genotype: the variant stage
   fails, exit code 1, with `variants` identified as the first divergence.

Both scenarios write JSON, HTML, and JUnit reports. The script itself exits
successfully only when the expected passing and failing outcomes are observed.
The generated reference is supplied explicitly to the CRAM comparison.

For the biological benchmark, dataset inventories, pinned environments, frozen
source, preparation scripts, and completed measurement tables are provided in
`paper/`. The original BAM and SV datasets and record-level reports are not
included in the public repository. An authorized data-access route remains to
be specified by the data custodians. The synthetic example does not replace
that requirement.

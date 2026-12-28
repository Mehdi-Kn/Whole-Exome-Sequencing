# Pediatric rare disease · Diagnostic yield of exome sequencing

61 of 144 children received a molecular diagnosis. Yield was 36/70 for trio exomes and 25/74 for singleton exomes, a difference of 17.6 percentage points (95% interval 1.5 to 32.6). Families were observed in routine care, so the comparison cannot isolate the effect of test choice.

[Lai et al., Frontiers in Pediatrics, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11493614/) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Reproduce the study

From the repository root on macOS or Linux, run the following in a shell with Python 3.12 available.

```bash
cd examples/pediatric-exomes
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The verifier checks SHA-256 digests, rebuilds in a temporary directory without downloads, compares every result table with numeric tolerance and checks that PNG and SVG files render. To regenerate the working files in this directory, run `python run.py`.

## Inputs and provenance

[Data](data/) · [Input digests](inputs.json) · [Sources and usage terms](sources.json)

Table 1. Retain group totals, P/LP diagnosis counts and displayed diagnostic percentages. Phenotypes overlap. The included tables contain published aggregate values. Check the counts against the linked papers before adapting the analysis to another cohort.

## 1. What counts as a diagnosis?

Use the authors’ diagnostic classification based on pathogenic or likely pathogenic findings. A trio includes the child and both parents. Parental results can clarify whether a variant was inherited or arose in the child. An unresolved exome leaves the cause open.

Reconcile the sex, age and assay partitions separately. Each gives 61 diagnoses among 144 children. Compute Wilson 95% intervals for each proportion and Newcombe intervals for independent differences. The two-sided Fisher P value for assay type is 0.0428 before adjustment. Three contrasts were explored. Age, referral patterns and availability of parents could affect assay selection and yield. Aggregate data cannot adjust jointly for them.

![What counts as a diagnosis?](results/figures/yield.png)

[Open scalable figure](results/figures/yield.svg)

## 2. Which children are counted twice?

The global developmental delay group has 31 diagnoses among 46 children. The seizure group has 12 among 24. A child can have both features. These are conditional yields among referred children with each feature, and adding the denominators would double count some children.

**Try it.** Compare 31/46 with 7/23, the hypotonia subgroup. Inspect the intervals before ranking features. To ask whether one symptom independently predicts diagnosis would require individual symptom combinations and an analysis of referral selection.

![Which children are counted twice?](results/figures/phenotypes.png)

[Open scalable figure](results/figures/phenotypes.svg)

## Result tables

[contrasts](results/tables/contrasts.tsv) · [diagnostic yield](results/tables/diagnostic_yield.tsv)

This educational reanalysis addresses a specific question using public data. It is separate from the original authors’ full analyses and is unsuitable for clinical decisions.

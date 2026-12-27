# Exome coverage

## How much of the target reaches 20×?

Two synthetic exome summaries have the same mean depth. Each row counts target bases at one exact depth, including positions with zero observations.

![How much of the target reaches 20×?](results/figures/breadth.png)

**Read the figure.** Both profiles average 30×. The even profile covers all 1,000 bases at 20× or more. The uneven profile covers 750. High depth at some positions conceals gaps elsewhere. This toy cutoff is a teaching choice and cannot establish callability or diagnostic sensitivity.

**Try it.** Raise the threshold to 40×. Which profile now has the larger covered fraction? Explain why the answer reverses.

Run the example with base R 4.5 from the repository root. No network access is required.

```bash
cd examples/simulated-coverage
Rscript --vanilla pipeline/example.R
Rscript --vanilla tests/example.R
```

[Example data](data/) · [Result table](results/tables/breadth.tsv) · [Code](pipeline/example.R) · [Checks](tests/example.R)

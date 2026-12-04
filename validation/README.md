# Validation checks

Scripts that quantify how well XenoPanel's models describe real data, beyond the
synthetic recovery test in `tests/`. Each writes a table, a figure and a paragraph that
can be quoted in the documentation or a manuscript.

## Cross-reactivity module: does the two-arm model reproduce the mixtures?

`check_crossreactivity_fit.R` re-derives the per-mixture scaling factors exactly as the
module does, then predicts the CPM of every feature at every intermediate mixture from
the two pure arms and compares the prediction with the observed CPM. The comparison is
made on held-out features (expressed in the pure-target arm but not used to fit the
scaling factors), so it is not circular. Reported per mixture: the log-scale correlation
between predicted and observed, the median absolute log2 deviation, the fraction of
features within two-fold, and the host share of the signal set against the host share of
the input mass.

```
Rscript validation/check_crossreactivity_fit.R my_config.yaml [out_dir]
# try it without research data:
Rscript examples/make_example_data.R && Rscript validation/check_crossreactivity_fit.R config.example.yaml
```

Outputs: `crossreactivity_fit_by_mixture.csv`, `crossreactivity_fit_per_feature.csv`,
`crossreactivity_fit.png`, in `<results>/validation/` unless an output folder is given.

How to read it: correlations above 0.95 and most features within two-fold mean the
additive two-species model is adequate for that panel and the host-fraction estimates
and the exclusion mask can be trusted at the operating point. A mixture that fits
markedly worse than its neighbours usually indicates a pipetting or input-quantity
problem in that arm of the series, and the operating point should not be set there. The
host share of signal need not equal the host share of mass, because RNA yield per
nanogram and amplification efficiency differ between species, but it should rise
monotonically with it.

## Planned

A check of the decomposition module against replicate concordance (the heritable and
environmental components estimated from independent replicate pairs should agree), and
a comparison of the QC/DE module's results with a standard edgeR script on the same
counts, which should be identical up to rounding.

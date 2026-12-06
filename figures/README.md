# Figure regeneration

From the package root, run:

```sh
Rscript figures/make_figures.R .
```

The script reads the aggregate tables in `data/figure_source/` and writes PDF, SVG, TIFF, and preview PNG files to `figures/generated/`. Required R packages are listed in `metadata/environment.txt`. This figure-only command does not rerun the underlying model analyses.

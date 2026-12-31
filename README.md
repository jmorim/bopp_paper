# Analysis scripts for bopp, Bayesian optimized peak picking

This is the repository for scripts used in the accompanying preprint for
_bopp_.

## Environment setup
Create the conda environment (Linux):
```
conda env create -f environment.yml
conda activate bopp
```
Install packages from github in R with:
```
pak::pak(c('jmorim/bopp', 'jmorim/LCMStools'))
```

## Reproducing
Data for the campaigns in 'campaigns/seeds_for_paper' were generated with
`run_campaigns.R` and `bopp_demo.R`.

Figures are generated in the notebook `notebooks/figures.qmd`.

The tea analysis is written in `notebooks/tea_analysis.qmd`. Data can be
downloaded with the `download_data.qmd` notebook.
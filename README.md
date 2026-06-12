# Bulk RNA-seq LOY estimation

This repository contains two R implementations for estimating an RNA-derived Y-expression depletion signal from male bulk RNA-seq data:

- `fit_loy_empirical_bayes.R`: fast empirical Bayes estimator
- `fit_loy_mixture_pca_factor_stan.R`: hierarchical Bayesian sensitivity model

The empirical Bayes estimator is the primary method. The Stan model provides a richer probabilistic sensitivity analysis with gene-specific Y sensitivity, a reference-versus-LOY mixture prior, and control-gene PCA factors.

## Input

The scripts expect one row per sample and the following columns:

- `ID`
- Y genes: `DDX3Y`, `EIF1AY`, `KDM5D`, `RPS4Y1`, `UTY`
- autosomal controls: `IFITM2`, `FTH1`, `SRGN`, `RPLP1`, `SPI1`, `NCF2`, `RPS25`, `RPL27`, `FOSL2`, `UBL7`
- X non-PAR controls: `TMSB4X`, `SAT1`, `ALAS2`, `PLP2`, `IL2RG`
- covariates: `age`, `PC1`-`PC5`, `InfCov1`-`InfCov10`

`example_input.tsv` is a synthetic example on the log2 expression scale.

## Usage

Run the empirical Bayes estimator:

```bash
Rscript fit_loy_empirical_bayes.R --input example_input.tsv
```

Run the hierarchical Bayesian sensitivity model:

```bash
Rscript fit_loy_mixture_pca_factor_stan.R --input example_input.tsv
```

The Stan implementation requires the R package `rstan`.

If the input contains DESeq2-normalized expression values rather than log2-transformed values, add:

```bash
--expression-scale deseq2-normalized
```

## Output

Each script writes sample-level estimates with posterior summaries for the latent Y-depletion parameter and the corresponding RNA-derived LOY fraction. 

## Citation

If you use BaySeq-Y in your research, please cite:

> Lin J-R, Zhang ZD.
> *Bayesian estimation of mosaic loss of chromosome Y from bulk RNA sequencing data.*
> bioRxiv, https://doi.org/10.64898/2026.05.20.726153

## Contact

**Zhengdong D. Zhang**  
Department of Genetics  
Albert Einstein College of Medicine

For questions regarding BaySeq-Y, please contact:
zhengdong.zhang@einsteinmed.edu

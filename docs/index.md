---
layout: full
homepage: true
disable_anchors: true
description: TWAS fine-mapping for ordinal categorical traits
---
## FACT Overview
![FACT\_pipeline](Fig.1.png)
FACT is an R package for efficient statistical inference of TWAS fine-mapping for ordinal categorical traits. FACT employs a probit model to link the genetically regulated expression (GReX) of genes to ordinal categorical outcomes within a Bayesian framework, while accounting for the uncertainty in estimating the SNP effect on gene expression. FACT simultaneously models multiple genes within a genomic region, accounting for residual correlations among gene expression levels as well as linkage disequilibrium within and across gene-specific cis-SNP sets.

Installation
------------
You can install the released version of FACT from Github with the following code, for more installation details or solutions that might solve related issues (specifically MacOS system) see the [link](https://yuanzhongshang.github.io/FACT/documentation/02_installation.html).

### Dependencies 
* R version >= 4.0.0.
* R packages: Rcpp, RcppArmadillo, parallel


### 1. Install `devtools` if necessary
```r
install.packages('devtools')
```

### 2. Install `FACT`
```r
devtools::install_github('yuanzhongshang/FACT')
```
### 3. Load package
```r
library(FACT)
```

This package is supported for Windows 10, MAC and Linux. The package has been tested on the following systems:
- Windows 10
- MAC: OSX (10.14.1)
- Linux: Ubuntu (16.04.6)

### Issues
All feedback, bug reports and suggestions are warmly welcomed! Please make sure to raise issues with a detailed and reproducible example and also please provide the output of your sessionInfo() in R! 

How to cite `FACT`
-------------------
Liu, L.†, Yan, R.†, Li, R. et al. A unified fine-mapping framework for transcriptome-wide association studies of ordinal categorical traits, 2025.

How to use `FACT`
-------------------
Example Analysis with FACT: [here](https://yuanzhongshang.github.io/FACT/documentation/03_Example.html).

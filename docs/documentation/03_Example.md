---
layout: page
title: Example Analysis
description: ~
---
FACT examines one genomic region at a time, explicitly models the gene expression correlation and cis-SNP LD across different genes in the focal region and accounts for the uncertainty in the constructed GReX, and carries out TWAS fine-mapping analysis for ordinal categorical traits, with binary traits as a two-category special case. This tutorial is the example analysis with FACT. Before running the tutorial, make sure that the FACT package is successfully installed. Please see the [link](https://yuanzhongshang.github.io/FACT/documentation/02_installation.html) for the installation instructions.

We provide an example using a five-category ordinal obesity phenotype. The eQTL data are from GEUVADIS (465 individuals), and the GWAS data are from 5,000 randomly selected UK Biobank individuals. We analyze a region on chromosome 5 (122,556,905–123,798,100), which contains two genes: *CEP120* and *CSNK1G3*. The required example data can be downloaded in this [page](https://github.com/yuanzhongshang/FACT/tree/main/data). 

## Inputs
The function `FACT` is the main function for FACT method. The essential inputs are:
- X: The standardized gene expression matrix for all genes in a specific region from eQTL data.
- Y: The standardized ordinal categorical outcome vector from GWAS data.
- Zx: The standardized cis-genotype matrix for all genes in a specific region from eQTL data. The columns represent the stacked genotypes of cis-SNPs for each gene.
- Zy: The standardized cis-genotype matrix for all genes in a specific region from GWAS data. The columns represent the stacked genotypes of cis-SNPs for each gene.
- C: Covariate matrix for confounding adjustment (e.g., age, sex, genetic PCs).
- SNP_n: A vector with each element represents the number of cis-SNPs for each gene.

The optional inputs are:
- cutpoints_ini: The user-defined initial cutpoints used to categorize the latent normally distributed variable into ordinal categories. The first cutpoint is fixed at 0, and the remaining default cutpoints are determined based on the specified category proportions.
- alpha_ini: The user-defined initial vector of causal effect parameters alpha, with a default value of a length-k vector in which all elements are set to 0.1.
- gamma_ini: The user-defined initial binary indicator vector indicating whether each gene have non-zero causal effect, with a default value of a length-k vector in which all elements are set to 0.
- mu_ini: The user-defined initial intercept in the probit model, with a default value of 0.
- pi_ini: The user-defined initial value of the prior probability that a gene in the region is causal, with a default value of 1/k.
- delta_ini: The user-defined initial vector for residual correlation parameters among multiple genes, with a default value of a length-k vector in which all elements are set to 1.
- alpha_a_ini: The user-defined shape hyperparameter a for the prior distribution of alpha, with a default value of k/10 + 1.
- alpha_b_ini: The user-defined scale hyperparameter b for the prior distribution of alpha, with a default value of 0.1.
- sigma_a_ini: The user-defined shape hyperparameters a for the prior distribution of variance sigma, with a default value of SNP_n / 10 + 1.
- sigma_b_ini: The user-defined scale hyperparameters b for the prior distribution of variance sigma, with a default value of a length-k vector in which all elements are set to 0.2.
- iteration: The user-defined total number of MCMC sampling iterations, with the default to be 1000.

```r
library(FACT)

### load the example data
load("example.RDat")

### The standardized cis-genotype matrix for all genes in a specific region from eQTL data.
str(Zx)
 num [1:462, 1:344] 2.096 -0.954 0.571 0.571 0.571 ...
 - attr(*, "dimnames")=List of 2
  ..$ : chr [1:462] "HG00105_HG00105" "HG00115_HG00115" "HG00132_HG00132" "HG00145_HG00145" ...
  ..$ : chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...
 - attr(*, "scaled:center")= Named num [1:344] 0.626 0.275 0.18 0.457 0.498 ...
  ..- attr(*, "names")= chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...
 - attr(*, "scaled:scale")= Named num [1:344] 0.656 0.497 0.39 0.594 0.606 ...
  ..- attr(*, "names")= chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...

### The standardized gene expression matrix for all genes from eQTL data.
str(X)
 num [1:462, 1:2] 0.2327 0.0407 0.1224 0.8486 -1.0628 ...
 - attr(*, "dimnames")=List of 2
  ..$ : chr [1:462] "HG00105_HG00105" "HG00115_HG00115" "HG00132_HG00132" "HG00145_HG00145" ...
  ..$ : chr [1:2] "CEP120" "CSNK1G3"

### A vector with each element represents the number of cis-SNPs for each gene.
SNP_n
[1] 191 153

### The standardized cis-genotype matrix for all genes in a specific region from GWAS data. 
str(Zy)
 num [1:10000, 1:344] 0.517 0.517 0.517 0.517 2.022 ...
 - attr(*, "dimnames")=List of 2
  ..$ : chr [1:10000] "484002_484002" "294528_294528" "107040_107040" "249217_249217" ...
  ..$ : chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...
 - attr(*, "scaled:center")= Named num [1:344] 0.656 0.212 0.162 0.493 0.522 ...
  ..- attr(*, "names")= chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...
 - attr(*, "scaled:scale")= Named num [1:344] 0.665 0.432 0.385 0.603 0.622 ...
  ..- attr(*, "names")= chr [1:344] "rs2434799_T" "rs73287191_C" "rs13164755_A" "rs447648_A" ...

### The standardized ordinal categorical outcome vector from GWAS data.
str(y)
 num [1:10000] 3 3 3 2 1 2 1 3 1 1 ...
table(y)
y
   1    2    3    4    5 
3266 4252 1769  496  217 

### Covariate matrix for confounding adjustment (e.g., age, sex, genetic PCs).
str(C)
 num [1:10000, 1:11] -0.97 0.225 0.72 -1.576 0.937 ...
 - attr(*, "dimnames")=List of 2
  ..$ : chr [1:10000] "334725" "202541" "73368" "171421" ...
  ..$ : chr [1:11] "PC1" "PC2" "PC3" "PC4" ...
 - attr(*, "scaled:center")= Named num [1:11] -12.36 3.77 -1.6 1.33 -0.75 ...
  ..- attr(*, "names")= chr [1:11] "PC1" "PC2" "PC3" "PC4" ...
 - attr(*, "scaled:scale")= Named num [1:11] 1.6 1.51 1.59 2.93 6.63 ...
  ..- attr(*, "names")= chr [1:11] "PC1" "PC2" "PC3" "PC4" ...
```

## Run FACT
Please note the FACT result may vary across random seeds, R versions, and package versions. The example results were generated using FACT v1.0 with R v4.6.2 on Ubuntu 22.04.5 LTS, using the Mersenne-Twister random number generator, the Inversion normal generator, and the Rejection sampling algorithm for sampling.
```r
set.seed(19)
res <- FACT(X, y, Zx, Zy, C, SNP_n, iteration = 500)
```

## Outputs
The result is a data frame including the PIP values of each gene and 90% credible set. 
```r
res
     Gene        PIP       nPIP incredset
1    NULL 0.87142857 0.87142857         1
2  CEP120 0.11714286 0.11714286         1
3 CSNK1G3 0.01142857 0.01142857         0
```

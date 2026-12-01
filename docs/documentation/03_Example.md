---
layout: page
title: Example Analysis
description: ~
---
FACT examines one genomic region at a time, explicitly models the gene expression correlation and cis-SNP LD across different genes in the focal region and accounts for the uncertainty in the constructed GReX, and carries out TWAS fine-mapping analysis for ordinal categorical traits, with binary traits as a two-category special case. This tutorial is the example analysis with FACT. Before running the tutorial, make sure that the FACT package is successfully installed. Please see the [link](https://yuanzhongshang.github.io/FACT/documentation/02_installation.html) for the installation instructions.

We provide an example using a five-category ordinal obesity phenotype. The eQTL data are from GEUVADIS (465 individuals), and the GWAS data are from 5,000 randomly selected UK Biobank individuals. We analyze a region on chromosome 5 (122,556,905–123,798,100), which contains two genes: *CEP120* and *CSNK1G3*.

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

## Run FACT.
The package comes with the necessary data included. These data includes genotype, gene expression matrix, and the number of SNPs for each gene from eQTL data, genotype, covariate matrix, and ordinal categorical outcome from GWAS. Of note, in this step, cis-genotype matrix has been standardized to have a mean of zero and standard derivation of one. The required example data can be downloaded in this [page](https://yuanzhongshang.github.io/GIFT/documentation/03_data.html). 
```r
library(FACT)
### load the directory containing the example files
data(example)

### The standardized cis-genotype matrix for all genes in a specific region from eQTL data.

### The standardized gene expression matrix for all genes from eQTL data.

### A vector with each element represents the number of cis-SNPs for each gene.


### The standardized cis-genotype matrix for all genes in a specific region from GWAS data. 

### The standardized ordinal categorical outcome vector from GWAS data.

### Covariate matrix for confounding adjustment (e.g., age, sex, genetic PCs).

result <- GIFT_individual(X, Y, Zx, Zy, gene, pindex, maxiter=100, tol=1e-3, pleio=0, ncores=1, filter=T)

```
The result is a data frame including the PIP values of each gene and 90% credible set. 
```r
result
      gene causal_effect            p
1     CCNH    0.01393691 8.567936e-01
2    COX7C    0.02137385 8.030216e-01
3    RASA1    0.35142810 7.122607e-06
4 TMEM161B   -0.03313658 3.256314e-01
```

# FACT
FACT (Fine-mapping cAusal genes for ordinal Categorical traits in Transcriptome-wide association studies)) is a package designed for a unified TWAS fine-mapping method for ordinal categorical traits, with binary traits accommodated as a two-category special case. FACT integrates gene expression mapping studies and GWAS under joint Bayesian framework to account for the estimation uncertainty in GReX construction. Meanwhile, FACT simultaneously models the GReX of all genes residing in the focal region, accounting for residual correlations among gene expression levels and LD within and across gene-specific cis-SNP sets. 

## Installation
It is easy to install the development version of sdSuSiE package using the 'devtools' package. 

```
# install.packages("devtools")
library(devtools)
install_github("yuanzhongshang/FACT")
```

## Usage
The main function in the package is FACT, you can find the instructions by '?FACT'.
```
library(FACT)

?FACT
```

## Quick Start

See [Tutorial](https://yuanzhongshang.github.io/FACT/) for detailed examples.  

## Development
This R package is developed by Lu Liu, Ran Yan, and Zhongshang Yuan.

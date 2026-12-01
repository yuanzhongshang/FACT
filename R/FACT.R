#' @title The main function for TWAS fine-mapping analysis of ordinal categorical outcomes
#' @description FACT jointly models the genetically regulated expression (GReX) of multiple genes and relates GReX to the ordered outcome categories through a latent liability under an ordinal probit model. 
#' @param X Gene expression matrix, where each column represents the standardized specific expression from eQTL data.
#' @param y Ordinal categorical outcome vector, with categories ordered from the lowest to the highest level.
#' @param Zx Standardized cis-genotype matrix from eQTL data.
#' @param Zy Standardized cis-genotype matrix from GWAS data.
#' @param C Covariate matrix for confounding adjustment (e.g., age, sex, genetic PCs).
#' @param SNP_n A vector with each element represents the number of cis-SNPs for each gene.
#' @param cutpoints_ini Initial cutpoint vector defining the boundaries between ordinal categories on the latent liability scale. The first cutpoint is fixed at 0, and the remaining cutpoints can be specified based on the category proportions. (Optional)
#' @param alpha_ini Initial vector of causal effect parameter alpha. (Optional)
#' @param gamma_ini Initial binary indicator vector indicating whether each gene have non-zero causal effect. (Optional)
#' @param mu_ini Initial values of intercept in the probit model. (Optional)
#' @param pi_ini Initial value of the prior probability that a gene in the region is causal. (Optional)
#' @param delta_ini Initial vector for residual correlation parameters among multiple genes. (Optional)
#' @param alpha_a_ini Shape hyperparameter a for the prior distribution of alpha. (Optional)
#' @param alpha_b_ini Scale hyperparameter b for the prior distribution of alpha. (Optional)
#' @param sigma_a_ini Shape hyperparameters a for the prior distribution of variance sigma. (Optional)
#' @param sigma_b_ini Scale hyperparameters b for the prior distribution of variance sigma. (Optional)
#' @param iteration Total number of MCMC iterations. (Optional)
#' @return result A data frame including the PIP values of each gene and 90% credible set. 

FACT = function(X, y, Zx, Zy, C, SNP_n, cutpoints_ini = NULL, alpha_ini = NULL, gamma_ini = NULL, mu_ini = NULL, pi_ini = NULL, delta_ini = NULL, alpha_a_ini = NULL, alpha_b_ini = NULL, sigma_a_ini = NULL, sigma_b_ini = NULL, iteration = 1000){
  
  GN = dim(X)[2]
  
  if(is.null(alpha_ini)){
    alpha_ini = as.matrix(rep(0.1,GN))
  }
  
  if(is.null(gamma_ini)){
    gamma_ini = as.matrix(rep(0,GN))
  }
  
  if(is.null(mu_ini)){
    mu_ini = 0
  }
  
  if(is.null(pi_ini)){
    pi_ini = 1/GN
  }
  
  if(is.null(delta_ini)){
    delta_ini = rep(1,GN)
  }

  if(is.null(alpha_a_ini) & is.null(alpha_b_ini)){
    alpha_a_ini = GN / 10 + 1
	alpha_b_ini = 0.1
  }

  if(is.null(sigma_a_ini) & is.null(sigma_b_ini)){
    sigma_a_ini = SNP_n / 10 + 1
	sigma_b_ini = rep(0.2, GN)
  }

  if(is.null(cutpoints_ini)){
    cum_prop <- cumsum(prop.table(table(factor(y))))
	cutpoints <- qnorm(cum_prop[1:(length(cum_prop)-1)])
	cutpoints[1] <- 0
  }

  if(length(unique(y)==2)){
    res = FACT_Binary(X, y, Zx, Zy, C, SNP_n, alpha_ini, gamma_ini, mu_ini, pi_ini, delta_ini, alpha_a_ini, alpha_b_ini, sigma_a_ini, sigma_b_ini,iteration)
  }else{
    res = FACT_Ordinal(X, y, Zx, Zy, C, SNP_n, cutpoint_ini, alpha_ini, gamma_ini, mu_ini, pi_ini, delta_ini, alpha_a_ini, alpha_b_ini, sigma_a_ini, sigma_b_ini,iteration)
  }

  gamma_use = res[[3]][, (iteration*0.3 + 1) : iteration]

  if (GN != 1) {
    null_total = apply(gamma_use, 2, sum)
    null_prob = sum(null_total == 0) / ncol(gamma_use)
    gene_gamma = apply(gamma_use, 1, mean)
  } else {
    gene_gamma = mean(gamma_use)
    null_prob = 1 - gene_gamma
  }
  null = c(0, null_prob)

  result = data.frame(
    Gene = c("NULL", colnames(X)),
    PIP = c(null_prob, gene_gamma)
  )
  result = result[order(result$PIP, decreasing = TRUE), ]
  result$nPIP = result$PIP / sum(result$PIP)
  result$incredset = 0
  result$incredset[1:which(cumsum(result$nPIP) > 0.9)[1]] = 1

  return(result)
}

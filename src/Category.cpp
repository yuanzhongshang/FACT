#include <RcppDist.h>
// [[Rcpp::depends(RcppArmadillo, RcppDist)]]

#include <RcppArmadillo.h>
#include <R.h>
#include <Rmath.h>
#include <cmath>
#include <stdio.h>
#include <stdlib.h> 
#include <cstring>
#include <ctime>
#include <Rcpp.h>

// Enable C++11 via this plugin (Rcpp 0.10.3 or later)
// [[Rcpp::plugins(cpp11)]]

using namespace Rcpp;
using namespace arma;
using namespace std;

static double Reject_Sampling(const arma::mat& R_inverse,const arma::mat& epsilon,const int i,const int N1){
   double result = 0;
   double para_1 = as_scalar(0.5*R_inverse(i,i)*accu(epsilon.col(i)%epsilon.col(i)));
   mat Total = R_inverse*epsilon.t();
   mat epsilon_t = epsilon.t();
   rowvec extra = as_scalar(R_inverse(i,i))*epsilon_t.row(i); 
   double para_2 = 0.5*as_scalar(accu((Total.row(i)-extra)*epsilon.col(i)));
   double gamma_shape = N1/2-1;
   double delta = 1.0;
   
   for(int inter = 0;inter<1000;++inter){
	  double d = 1.0/as_scalar(randg(1,distr_param(gamma_shape,1/para_1)));
      double dd = sqrt(d);
	  vec xx = 1.0/(randg<vec>(1000,distr_param(gamma_shape,1/para_1)));
      vec xxx = sqrt(xx);
	  vec yt =  exp(-0.5*((para_1/(xxx%xxx))+(para_2)/xxx))%pow(xxx,-N1);
      vec yp = exp(-0.5*(para_1/(xxx%xxx)))%pow(xxx,-N1);
      double a = yt.max()/yp.max();
      double C = a*exp(-0.5*(para_1/(dd*dd)))*pow(dd,-N1);
      double u = C*as_scalar(randu(1));
      double reject = exp(-0.5*((para_1/(dd*dd))+(para_2)/dd))*pow(dd,-N1);
      if(u<=reject){
	       delta = d;
	       break;
      } 
	  }
   result = delta;
   return result;
}

// [[Rcpp::export]]
SEXP FACT_Ordinal(SEXP X_in, SEXP Y_in, SEXP SNP_X_in, SEXP SNP_Y_in,SEXP Covariate_in,SEXP SNP_Number,SEXP cutpoint, SEXP alpha_in, SEXP gamma_in, SEXP mu_in,SEXP pi_in, SEXP delta_in, SEXP a_alphain, SEXP b_alphain, SEXP a_sigmain, SEXP b_sigmain, SEXP GBN){
  const int Gibbs_number = Rcpp::as<int>(GBN);
  const double pi_0 = Rcpp::as<double>(pi_in);
  const double a_alpha = Rcpp::as<double>(a_alphain);
  const double b_alpha = Rcpp::as<double>(b_alphain);
  const double mu_0 = Rcpp::as<double>(mu_in);
  
  const arma::vec a_sigma = as<arma::vec>(a_sigmain);
  const arma::vec b_sigma = as<arma::vec>(b_sigmain);
  const arma::vec SNP_N = as<arma::vec>(SNP_Number);
  const arma::vec cutpoint_0 = as<arma::vec>(cutpoint);
  const arma::vec delta_0 = as<arma::vec>(delta_in);
  const arma::mat alpha_0 = as<arma::mat>(alpha_in);
  const arma::mat gamma_0 = as<arma::mat>(gamma_in);
  const arma::vec Y = as<arma::vec>(Y_in);
  const arma::mat X = as<arma::mat>(X_in);
  const arma::mat SNP_X = as<arma::mat>(SNP_X_in);
  const arma::mat SNP_Y = as<arma::mat>(SNP_Y_in);
  const arma::mat C = as<arma::mat>(Covariate_in);
  
  double K1,var_betaij,mean_betaij,beta_up_j;
  double K2,var_alphai,S2,mean_alphai,alpha_update;
  double k3,var_omega,mean_omega;
  double part_1,part_2,Probability_gamma,random_number;
  double delta_shape,delta_scale;
  double sigma_shape,sigma_scale;
  double pi_shape1,pi_shape2;
  double tau_shape,tau_scale;
  double mu_mean,mu_var;
  
  int GN = X.n_cols;
  int N1 = X.n_rows;
  int N2 = Y.n_elem;
  int NC = C.n_cols;
  int n_cutpoint = cutpoint_0.n_elem;
  int burnin = ceil(0.3*Gibbs_number);
  int P = accu(SNP_N);
  vec Category = unique(Y);  
  int NCa = Category.n_elem;
  vec P_mat_2 = cumsum(SNP_N);
  vec P_mat_1 = P_mat_2 - SNP_N;
  vec sigma_up = zeros<vec>(GN);
  vec Pi_end = zeros<vec>(Gibbs_number);
  vec beta_up = zeros<mat>(P,1);
  vec alpha_long = zeros<vec>(P);
  vec omega_c = zeros<vec>(NC);
  mat Identity1 = eye<mat>(N1,N1);
  mat Identity3 = eye<mat>(NC,NC); 
  double tau_up = 1.0/as_scalar(randg(1,distr_param(a_alpha,1.0/b_alpha)));
  double pi_up = pi_0;
  double mu_up = mu_0;
  vec delta_up = delta_0;
  vec cutpoint_up = cutpoint_0; 
  mat alpha_up = alpha_0;
  mat gamma_up = gamma_0;
  mat cutpoint_end = cutpoint_0;
  mat R = cor(X);
  mat CC = cor(C)-(N2-1)*Identity3;
  mat R_inverse = R.i();
  vec X_use = vectorise(X,0);
  mat Zx = zeros<mat>(N1*GN,P);
  mat Zx0 = zeros<mat>(P,P);
  mat Zy0 = zeros<mat>(P,P);

  for(int k=0;k<GN;++k){
	  Zx.submat(k*N1,P_mat_1(k),((k+1)*N1-1),(P_mat_2(k)-1))= SNP_X.cols(P_mat_1(k),(P_mat_2(k)-1));
	    alpha_long.subvec(P_mat_1(k),(P_mat_2(k)-1)) = alpha_0(k)*ones<vec>(SNP_N(k));
  }
  for(int i=0;i<GN;++i){
	  sigma_up(i)= 1.0/as_scalar(randg(1,distr_param(a_sigma(i),1/b_sigma(i))));
  }
  for(int i=0;i<GN;++i){
	  int p1 = P_mat_1(i);
	  int p2 = P_mat_2(i)-1;
	  mat Zy_i = SNP_Y.cols(p1,p2);
	  mat Zx_i = SNP_X.cols(p1,p2);
	  for(int ii=i;ii<GN;++ii){
		 int p11 = P_mat_1(ii);
		 int p22 = P_mat_2(ii)-1;
		 mat Zy_ii = SNP_Y.cols(p11,p22); 
		 mat Zx_ii = SNP_X.cols(p11,p22);
		 mat Zy_01 = Zy_i.t()*Zy_ii;
		 mat Zx_01 = Zx_i.t()*Zx_ii;
		 Zy0.submat(p1,p11,p2,p22) = Zy_01;
		 Zx0.submat(p1,p11,p2,p22) = Zx_01;
	  }
  }
  
  for(int G=0;G <Gibbs_number;++G){
	    cout << G << endl;
     vec d = sqrt(delta_up);
     mat D = diagmat(d);
	    mat D_inverse = D.i();
	    mat variance_indi = D_inverse*R_inverse*D_inverse; 
	    vec mu_M = mu_up*ones<vec>(N2);
	    vec M_mean = mu_M + SNP_Y*(alpha_long%beta_up) + C*omega_c;
	     vec M = zeros<vec>(N2);
  for(int m=0;m<N2;++m){
     if(Y(m)== max(Category)){
         M(m)= r_truncnorm(M_mean(m),1.0,cutpoint_up(NCa-2),1*arma::datum::inf); 
		    }else if(Y(m)== min(Category)){
		        M(m) =  M(m)= r_truncnorm(M_mean(m),1.0,-1*arma::datum::inf,0);
		    }else{
          for(int c=1;c<NCa;++c){
             if(Y(m)== Category(c)){
               M(m)= r_truncnorm(M_mean(m),1.0,cutpoint_up(c-1),cutpoint_up(c)); 
			            }
		         }
     } 
	 }
	 for(int v=1;v<n_cutpoint;++v){
     double down =  max(M.elem(find(Y==Category(v))));
		   double upper = min(M.elem(find(Y==Category(v+1))));
		   cutpoint_up(v) = as_scalar((upper-down)*randu(1)+down);
	 }
	rowvec S1_11t = zeros<rowvec>(P);
	mat S1_12t = zeros<mat>(P,P);
	mat S1_21t = zeros<mat>(N2,P);
	mat S1_22t = zeros<mat>(P,P);
	for(int i=0;i<GN;++i){
		 int p1 = P_mat_1(i);
		 int p2 = P_mat_2(i)-1;
		 mat Zy_i = SNP_Y.cols(p1,p2);
		 S1_21t.cols(p1,p2) = alpha_up(i,G)*Zy_i;
		 mat Zx_i = SNP_X.cols(p1,p2);
		 vec Zx_1 = zeros<vec>(N1);
	 	for(int ii=i;ii<GN;++ii){
			 int p11 = P_mat_1(ii);
		  int p22 = P_mat_2(ii)-1;
		 	mat Zy0_ii = Zy0.submat(p1,p11,p2,p22);
			 mat Zy_ij = alpha_up(i,G)*alpha_up(ii,G)*Zy0_ii;
			 mat Zx0_ii = Zx0.submat(p1,p11,p2,p22);
		 	mat Zx_ij = variance_indi(i,ii)*Zx0_ii;
			 Zx_1 = Zx_1 + variance_indi(i,ii)*X.col(ii);
		 	S1_12t.submat(p1,p11,p2,p22) = Zx_ij;
		 	S1_22t.submat(p1,p11,p2,p22) = Zy_ij;
		}
		S1_11t.subvec(p1,p2)=Zx_1.t()*Zx_i;
	}
	S1_12t = symmatu(S1_12t);
	S1_22t = symmatu(S1_22t);
	mat S1_23t = omega_c.t()*C.t()*S1_21t;
	S1_21t = M.t()*S1_21t;
	
	//Sampling for beta	 
	for(int i=0;i<GN;++i){
   int p1 = P_mat_1(i);
		 int p2 = P_mat_2(i)-1;
		 K1 = variance_indi(i,i)*(N1-1) + alpha_up(i,G)*alpha_up(i,G)*(N2-1) + 1/sigma_up(i);
		 var_betaij = 1/K1;
		 for(int j=p1;j<=p2;++j){
			   double S1_11 = as_scalar(S1_11t(0,j));
double S1_12 = as_scalar(accu(beta_up%S1_12t.col(j)))- beta_up(j)*variance_indi(i,i)*(N1-1);
      double S1_21 = as_scalar(S1_21t(0,j));
 double S1_22 = as_scalar(accu(beta_up%S1_22t.col(j)))-beta_up(j)*alpha_up(i,G)*alpha_up(i,G)*(N2-1);
			   double S1 = S1_11-S1_12+S1_21-S1_22;			 
      mean_betaij = S1/K1;
		    beta_up_j = as_scalar(randn(1)*sqrt(var_betaij)+mean_betaij);
		    beta_up(j) = beta_up_j;
		}
	}

mat latent_gamma = zeros<mat>(GN,1);
	mat latent_alpha = zeros<mat>(GN,1);
	mat epsilon = X_use - Zx*beta_up;
	epsilon.reshape(N1,GN);
vec adjust_M = M-C*omega_c;
	for(int i=0;i<GN;++i){
 int p1 = P_mat_1(i);
		int p2 = P_mat_2(i)-1;
		mat Zy_i = SNP_Y.cols(p1,p2);
		vec beta_gene_i = beta_up.subvec(p1,p2);
		
		//alpha
		vec K2_0 = Zy_i*beta_gene_i;
		K2 = as_scalar(accu(K2_0%K2_0)) + 1/tau_up;
	 var_alphai = 1/K2;
		vec S2_1 = adjust_M-SNP_Y*(alpha_long%beta_up) + alpha_up(i,G)*K2_0;
		S2 = as_scalar(accu(S2_1%K2_0)); 
		mean_alphai = S2/K2;

		//gamma
		part_1 = exp((0.5*mean_alphai*mean_alphai)/var_alphai + 0.5*log(var_alphai)-0.5*log(tau_up)+log(pi_up));
		part_2 = exp(log(1-pi_up));	
		Probability_gamma = part_1/(part_1 + part_2);
		random_number = as_scalar(randu(1));
		if(random_number<=Probability_gamma){
			latent_gamma(i,0)=1;
			alpha_update = as_scalar(randn(1)*sqrt(var_alphai)+mean_alphai);
			latent_alpha(i,0)= alpha_update;
		}else{
			latent_gamma(i,0)=0;
			alpha_update = 0;
			latent_alpha(i,0)=0;
		}
		
		alpha_long.subvec(p1,p2)= alpha_update*ones<vec>(SNP_N(i));
		//delta
		delta_up(i) = Reject_Sampling(R_inverse,epsilon,i,N1);
                         
	 //sigma
		int p_i = Zy_i.n_cols;
		sigma_shape = 0.5*p_i+ a_sigma(i);
		sigma_scale = 0.5*accu(beta_gene_i%beta_gene_i)+ b_sigma(i);
		sigma_up(i) = 1.0/as_scalar(randg(1,distr_param(sigma_shape,1.0/sigma_scale)));
	
	}
	vec M_epsilon = M - SNP_Y*(alpha_long%beta_up);

	//omega
	for(int d=0;d<NC;++d){
	  	double K3 = N2-1;
    vec S3_1 = M_epsilon - C*omega_c + C.col(d)*omega_c(d);
	   double S3 = as_scalar(accu(S3_1%C.col(d)));
    mean_omega = S3/K3;
    var_omega = 1/K3;
		  omega_c(d) = as_scalar(randn(1)*sqrt(var_omega)+mean_omega);
	}

	//pi
	pi_shape1 = accu(latent_gamma)+1.0;
pi_shape2 = accu(1.0-latent_gamma)+9.0;
	pi_up = r_4beta(pi_shape1,pi_shape2,0,1);
	Pi_end(G) = pi_up;
	
	//tau
    tau_shape = 0.5*accu(latent_gamma) + a_alpha;
    tau_scale = 0.5*accu(latent_gamma%(latent_alpha%latent_alpha)) + b_alpha;
    tau_up = 1.0/as_scalar(randg(1,distr_param(tau_shape,1/tau_scale)));
    
	//mu
    vec sum_new = SNP_Y*(alpha_long%beta_up)+C*omega_c;
	   vec mu_I = ones<vec>(N2);
	   mu_mean = as_scalar(accu(mu_I%(M-sum_new))/N2);
    mu_var = 1/N2;
    mu_up = as_scalar(randn(1)*sqrt(mu_var)+mu_mean);
    cout <<  mu_up << endl;   
    
	   alpha_up = join_rows(alpha_up,latent_alpha);
	   gamma_up = join_rows(gamma_up,latent_gamma);
	cutpoint_end = join_rows(cutpoint_end,cutpoint_up);
  }
  vec alpha_estimate = mean(alpha_up.cols((burnin-1),(Gibbs_number-1)),1);
  vec gamma_estimate = mean(gamma_up.cols((burnin-1),(Gibbs_number-1)),1);
  return List::create(Rcpp::Named("Alpha")=alpha_estimate,Rcpp::Named("Gamma")=gamma_estimate,Rcpp::Named("Gamma_all")=gamma_up);
}
 

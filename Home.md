# MVMRmode: Introducing an R package for plurality valid estimators for multivariable Mendelian randomisation 

## Background

This package implements a plurality valid sensitivity analysis for multivariable-MR. Please see the descriptor paper for more detail. 

## Citation 


MVMRmode: Introducing an R package for plurality valid estimators for multivariable Mendelian randomisation
Benjamin Woolf, Dipender Gill, Andrew Grant, Stephen Burgess
medRxiv 2023.01.09.23284345; doi: https://doi.org/10.1101/2023.01.09.23284345

## Installation  

#if (!require("robustbase")) install.packages("robustbase", repos = "https://cloud.r-project.org/") 

if (!require("MendelianRandomization")) install.packages("MendelianRandomization", repos = "https://cloud.r-project.org/")

#if (!require("quantreg")) install.packages("quantreg", repos = "https://cloud.r-project.org/")

install.packages("devtools")

devtools::install_github("bar-woolf/MVMRmode")

? MVMRmode:: mv_mrmode

## Usage

mv_mrmode (Bout, Bexp, SEout, SEexp, Psi=0, CIMin = NA, CIMax = NA, CIStep = 0.001, alpha = 0.05, residual="IVW",Mode="CM",weighting = "weighted",stderror = "simple",phi = 1,distribution = "normal",iterations = 10000)

## Output

Estimate: the effect estimate for each exposure (numbered in order in which they are inputted) 

CILower: the lower 95% CI of the effect estimate 

CIUpper: the upper 95% CI of the effect estimate 

StdError: The standard error of the effect estimate (where estimated) 

NvalidSNPs The number of valid SNPs according to the contamination mixture method


### Arguments

Bout: SNP-outcome associations.

\item{Bexp}{SNP-exposure associations.}

\item{SEout}{Standard error of the SNP-outcome associations}

\item{SEexp}{Standard error of the SNP-exposure associations.}

\item{Psi}{tuning parameter for the contamination mixture (CM) method (see the original method's documentation for more details)}

\item{CIMin}{The lower bound on the 95\% CI to search for when using CM}

\item{CIMax}{The upper bound of the 95\% CI to search for when using CM}

\item{CIStep}{The space between each step in CM (see the original method's documentation for more details)}

\item{alpha}{The p-value threshold}

\item{residual}{the method used to create residuals. Can be either "IVW", "Egger", or  "Robust". N.B. the method has only been validated for the defult (IVW)}

\item{Mode}{The type of plurality valid  estimator to use. Can be "CM" for contamination mixture, or "MBE" for a traditional mode based estimator. n.b. the default (CM) performed best in the validation}

\item{weighting}{For the MBE, if to use a weighed MBE or weighted.}

Stderror: For MBE, the type of standard error. Please see MendelianRandomization R package documentation for more detail}

Phi: tuning parameter for the MBE. Please see MendelianRandomization R package documentation for more detail

Distribution: distribution assumed for the MBE. Please see MendelianRandomization R package documentation for more detail

Iterations: the number of iterations to use for the SE of the MBE}


## Source code 


  mv_mrmode<-function(Bout, Bexp, SEout, SEexp, Psi=0, CIMin = NA, CIMax = NA, CIStep = 0.001, alpha = 0.05, residual="IVW",Mode="CM",weighting = "weighted",stderror = "simple",phi = 1,distribution = "normal",iterations = 10000) { 
  

  #Function to run CM using residuals for two exposure 

bvmodeR<-function(Bout, Bexp1, Bexp2, SEout, SEexp1, SEexp2,residual){

if (residual=="IVW"){

e1<- summary( lm(Bexp1~Bexp2+0,weights = 1/SEout^2))$res

o1<-  summary(lm(Bout~Bexp2+0,weights = 1/SEout^2))$res 

}else if(residual=="Egger"){

e1<- summary( lm(Bexp1~Bexp2,weights = 1/SEout^2))$res

o1<-  summary(lm(Bout~Bexp2,weights = 1/SEout^2))$res 

}else if(residual=="Robust"){

e1<- summary( robustbase::lmrob(Bexp1~Bexp2-1,weights = 1/SEout^2,k.max=500, maxit.scale = 500))$res  

o1<- summary(robustbase::lmrob(Bout~Bexp2-1,weights = 1/SEout^2,k.max=500, maxit.scale = 500))$res 

#}else if(residual=="Median"){

#e1<-as.numeric( summary( quantreg::rq(Bexp1~Bexp2-1,weights = 1/SEout^2))$residuals)

#o1<- as.numeric(  summary(quantreg::rq(Bout~Bexp2-1,weights = 1/SEout^2))$residuals)

}else {return(warnings("residual must be set to: IVW, Egger, Robust"))} #, or Median
    

if (Mode == "CM"){

out<-MendelianRandomization::mr_conmix(MendelianRandomization::mr_input(bx = e1, bxse = SEexp1, by = o1,byse = SEout/SEout), psi = Psi, CIMin = CIMin, CIMax = CIMax, CIStep = CIStep, alpha = alpha)

} else if (Mode == "MBE"){

out<-MendelianRandomization::mr_mbe(MendelianRandomization::mr_input(bx = e1, bxse = SEexp1, by = o1,byse = SEout/SEout),  weighting = weighting, stderror = stderror,  phi = phi, seed = 314159265, iterations = iterations, distribution = distribution,  alpha = alpha)

} else {return(warnings("Mode must take the value of CM or MBE"))}
    
return(out)}
  
#code for running if there is only one exposure 

if (length(Bout)==length(Bexp)){

if (Mode == "CM"){

out_t<-MendelianRandomization::mr_conmix(MendelianRandomization::mr_input(bx = Bexp, 
bxse = SEexp, by = Bout,byse = SEout), psi = Psi, CIMin = CIMin, CIMax = CIMax, CIStep = CIStep, 
alpha = alpha)

} else if (Mode == "MBE"){

out<-MendelianRandomization::mr_mbe(MendelianRandomization::mr_input(bx = Bexp, bxse = 

SEexp, by = Bout,byse = SEout),  weighting = weighting, stderror = stderror,  phi = phi, seed = 
314159265, iterations = iterations, distribution = distribution,  alpha = alpha)

} else {warnings("Mode must take the value of CM or MBE")}
    
    
    

#code for running mode function with two or more exposures  

  }else{ 

Exposure<-1:ncol(Bexp)

out_t<-data.frame(Exposure)    

for (i in 1:ncol(Bexp)){

mr1<-bvmodeR(Bout,Bexp1=Bexp[,i],Bexp2=Bexp[,-i],SEout,SEexp1=SEexp[,i],SEexp2=SEexp[,-
i],residual=residual )

out_t$Estimate[out_t$Exposure==i]<-mr1$Estimate

if (Mode == "CM"){

out_t$CILower[out_t$Exposure==i]<-min(mr1$CILower)

out_t$CIUpper[out_t$Exposure==i]<-max(mr1$CIUpper )

} else if (Mode == "MBE"){

out_t$StdError[out_t$Exposure==i]<-mr1$StdError

out_t$CILower[out_t$Exposure==i]<-mr1$CILower

out_t$CIUpper[out_t$Exposure==i]<-mr1$CIUpper

}

out_t$Pvalue[out_t$Exposure==i]<-mr1$Pvalue

if (Mode == "CM"){

out_t$NvalidSNPs[out_t$Exposure==i]<-length(mr1$Valid)

out_t$Nrange[out_t$Exposure==i]<-length(mr1$CIUpper)}}}
  
return(out_t)     }





## Contact 

If you want more information, you can email me at [benjamin.woolf@bristol.ac.uk](mailto:benjamin.woolf@bristol.ac.uk)

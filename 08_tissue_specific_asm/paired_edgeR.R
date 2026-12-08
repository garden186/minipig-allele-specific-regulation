# Published edgeR methylation GLM with a fully paired tissue-by-allele contrast.
# A = first tissue in pair name; allele=1 is ALT, 0 is REF.
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(statmod))
paired_design <- function(n) {
  stopifnot(n>=4,n<=10)
  id <- rep(seq_len(n),each=4)
  tissue <- rep(c(1,1,0,0),n)
  allele <- rep(c(1,0,1,0),n)
  z <- diag(n)[id,,drop=FALSE]
  x <- cbind(z,z*tissue,z*allele,interaction=tissue*allele)
  colnames(x) <- c(paste0('animal_',seq_len(n)),paste0('tissue_',seq_len(n)),
                   paste0('allele_',seq_len(n)),'interaction')
  design <- modelMatrixMeth(x)
  stopifnot(qr(design)$rank==ncol(design), nrow(design)-ncol(design)==n-1)
  list(x=x,design=design,coef=ncol(design))
}

fit_or <- function(y,n,canonical=TRUE) {
  stopifnot(is.matrix(y),ncol(y)==8*n,all(is.finite(y)),all(y>=0),all(y==floor(y)))
  if(canonical && nrow(y)>1) {
    # edgeR's abundance ties/locfit calculations can depend slightly on row order.
    # Canonical count-only ordering makes input shuffling and worker scheduling irrelevant.
    # The first three keys are also invariant to allele/tissue column permutations.
    yd<-y;storage.mode(yd)<-'double'
    keys<-c(list(rowSums(yd),rowSums(yd^2),rowSums(yd^3)),unname(as.data.frame(yd)))
    ix<-do.call(order,keys);rm(yd,keys)
    ans<-fit_or(y[ix,,drop=FALSE],n,canonical=FALSE)
    ans$table<-ans$table[order(ix),,drop=FALSE];ans$table$row_id<-seq_len(nrow(y));rownames(ans$table)<-NULL
    return(ans)
  }
  nr<-nrow(y); des<-paired_design(n)
  # A site with no methylated or no unmethylated observations has no allele information.
  me<-seq(1,ncol(y),2); un<-me+1
  informative <- rowSums(y[,me,drop=FALSE])>0 & rowSums(y[,un,drop=FALSE])>0
  out<-data.frame(row_id=seq_len(nr),n_paired=n,status='NO_METHYLATION_VARIATION',
      log2_OR_ratio=NA_real_,log2_OR_ratio_unshrunk=NA_real_,F=0,PValue=1,
      df_total=NA_real_,df_residual_adjusted=NA_real_,df_prior=NA_real_,
      ql_posterior=NA_real_,ql_prior=NA_real_,nb_dispersion=NA_real_,
      deviance=NA_real_,iterations=NA_integer_,zero_cells=rowSums(y==0))
  if(!any(informative)) return(list(table=out,diagnostics=list(informative=0L)))
  if(sum(informative)<20) stop('Fewer than 20 informative CpGs in the variance pool')
  yy<-y[informative,,drop=FALSE]
  # Equal Me/Un offsets within every cell; coverage fitted by nuisance columns.
  # No RNA-seq TMM or library-composition normalization is applied.
  fit<-glmQLFit(yy,des$design,lib.size=rep(1,ncol(yy)),
                legacy=FALSE,robust=TRUE,abundance.trend=TRUE,prior.count=0.125)
  test<-glmQLFTest(fit,coef=des$coef)
  tab<-test$table
  expand<-function(v) rep_len(as.numeric(v),nrow(yy))
  failed<-if(is.null(fit$failed)) rep(FALSE,nrow(yy)) else rep_len(fit$failed,nrow(yy))
  finite<-!failed & is.finite(tab$PValue)&tab$PValue>=0&tab$PValue<=1&
          is.finite(tab$F)&tab$F>=0&is.finite(tab$logFC)
  out$status[informative]<-ifelse(failed,'CONVERGENCE_FAILED_P1',ifelse(finite,'OK','NONFINITE_FIT_P1'))
  out$log2_OR_ratio[informative]<-tab$logFC
  ub<-if(is.null(fit$unshrunk.coefficients)) fit$coefficients else fit$unshrunk.coefficients
  out$log2_OR_ratio_unshrunk[informative]<-ub[,des$coef]/log(2)
  out$PValue[informative]<-ifelse(finite,tab$PValue,1)
  out$F[informative]<-tab$F
  out$df_total[informative]<-expand(test$df.total)
  out$df_residual_adjusted[informative]<-expand(fit$df.residual.adj)
  out$df_prior[informative]<-expand(fit$df.prior)
  out$ql_posterior[informative]<-expand(fit$s2.post)
  out$ql_prior[informative]<-expand(fit$s2.prior)
  out$nb_dispersion[informative]<-expand(fit$dispersion)
  out$deviance[informative]<-expand(fit$deviance)
  if(!is.null(fit$iter)) out$iterations[informative]<-expand(fit$iter)
  # Compare the interaction reconstructed from fitted means with the unshrunk coefficient.
  mu<-fit$fitted.values
  fitted_logit<-log(mu[,me,drop=FALSE])-log(mu[,un,drop=FALSE])
  ratio<-sapply(seq_len(n),function(i) {
    j<-(i-1)*4; (fitted_logit[,j+1]-fitted_logit[,j+2]-fitted_logit[,j+3]+fitted_logit[,j+4])/log(2)
  })
  list(table=out,diagnostics=list(informative=sum(informative),unusable=sum(!finite),
      raw_residual_df=n-1,model_rank=ncol(des$design),
      coefficient_reconstruction_max_error=max(abs(ratio-ub[,des$coef]/log(2)),na.rm=TRUE)))
}
# Call once after concatenating PValue from every tissue-pair and n-paired pool.
global_BH <- function(p) {
    stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
    p.adjust(p, method="BH")
}

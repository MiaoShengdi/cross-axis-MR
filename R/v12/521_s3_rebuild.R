suppressMessages({library(data.table);library(TwoSampleMR)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"
prim <- fread(file.path(root,"02_results/v12/MR_primary.csv"))
top <- prim[order(pval)][1:24]
ex <- fread(file.path(root,"00_exposure/exposure_clean.csv")); ex[,`:=`(chr.exposure=NULL,pos.exposure=NULL,rank=NULL)]
rows <- list()
for (i in 1:nrow(top)) {
  ph <- top$pheno[i]; ide <- top$id.exposure[i]
  od <- fread(file.path(root,"01_outcome_filtered",paste0(ph,".csv")))
  out <- format_data(as.data.frame(od),type="outcome",snp_col="SNP",beta_col="beta",se_col="se",
    effect_allele_col="effect_allele",other_allele_col="other_allele",eaf_col="eaf",pval_col="pval")
  dat <- harmonise_data(as.data.frame(ex),out,action=2); dat <- dat[dat$mr_keep & dat$id.exposure==ide,]
  if (nrow(dat)<2) next
  ivw <- function(d){ b<-sum(d$beta.exposure*d$beta.outcome/d$se.outcome^2)/sum(d$beta.exposure^2/d$se.outcome^2)
    se<-sqrt(1/sum(d$beta.exposure^2/d$se.outcome^2)); q<-sum((d$beta.outcome-d$beta.exposure*b)^2/d$se.outcome^2); df<-nrow(d)-1
    list(b=b,se=se,q=q,df=df) }
  full <- ivw(dat)
  rows[[length(rows)+1]] <- data.table(id.exposure=ide, exposure=top$exposure[i], pheno=ph, removed_snp="none",
    nsnp=nrow(dat), loo_b=full$b, loo_se_fe=full$se, loo_p_fe=2*pnorm(-abs(full$b/full$se)),
    loo_se_re=full$se*sqrt(max(1,full$q/full$df)), loo_p_re=2*pnorm(-abs(full$b/(full$se*sqrt(max(1,full$q/full$df))))), loo_Q=full$q)
  for (k in 1:nrow(dat)) {
    d2 <- dat[-k,]; if (nrow(d2)<2) next
    f2 <- ivw(d2); se_re <- f2$se*sqrt(max(1,f2$q/f2$df))
    rows[[length(rows)+1]] <- data.table(id.exposure=ide, exposure=top$exposure[i], pheno=ph, removed_snp=dat$SNP[k],
      nsnp=nrow(d2), loo_b=f2$b, loo_se_fe=f2$se, loo_p_fe=2*pnorm(-abs(f2$b/f2$se)), loo_se_re=se_re,
      loo_p_re=2*pnorm(-abs(f2$b/se_re)), loo_Q=f2$q)
  }
}
S3 <- rbindlist(rows)
fwrite(S3, file.path(root,"02_results/v12/Table_S3_LOO_v12.csv"))
cat("rows",nrow(S3),"pairs",uniqueN(S3[,.(id.exposure,pheno)]),"\n")
summ <- S3[removed_snp!="none", .(all05=all(loo_p_fe<0.05), all01=all(loo_p_fe<0.01)), by=.(id.exposure,pheno)]
cat("pairs keeping P<0.05 in every LOO fit:",sum(summ$all05)," of",nrow(summ),"\n")
cat("pairs keeping P<0.01 in every LOO fit:",sum(summ$all01),"\n")

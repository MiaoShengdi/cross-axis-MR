suppressMessages({library(data.table)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"
p <- fread(file.path(root,"02_results/v12/MR_primary.csv"))
p[, Z := b/se]
ph <- c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
        "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
        "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY")
w <- dcast(p, id.exposure ~ pheno, value.var="Z")
M <- as.matrix(w[, ..ph]); rownames(M) <- w$id.exposure
R <- cor(M, method="spearman")
ax <- c(rep("Gut",5),rep("Skin",6),rep("Brain",3),rep("Metab",4)); names(ax) <- ph
sp <- c("IBS","IBD","IBD","IBD","CEL","AD","PSO","PSO","URT","ACNE","ROS","MDD","ANX","MIG","NAFLD","NAFLD","T2D","T2D"); names(sp) <- ph
idx <- which(upper.tri(R), arr.ind=TRUE)
d <- data.table(r=R[idx], a=ph[idx[,1]], b=ph[idx[,2]])
d[, sa := ax[a]==ax[b]]; d[, ss := sp[a]==sp[b]]
cat(sprintf("within %.4f between %.4f D %.4f\n", d[sa==TRUE,mean(r)], d[sa==FALSE,mean(r)], d[sa==TRUE,mean(r)]-d[sa==FALSE,mean(r)]))
for (a in c("Gut","Skin","Brain","Metab")) cat(a, d[sa==TRUE & ax[a]==a, .N], round(d[sa==TRUE & ax[a]==a, mean(r)],4),
  "dedup", round(d[sa==TRUE & ax[a]==a & ss==FALSE, mean(r)],4), "\n")
cat("all-axis within", round(d[sa==TRUE,mean(r)],4), "dedup", round(d[sa==TRUE & ss==FALSE,mean(r)],4), "\n")
f1 <- lm(r ~ sa, data=d); f2 <- lm(r ~ ss, data=d); f3 <- lm(r ~ sa + ss, data=d)
for (f in list(f1,f2,f3)) { s <- summary(f); cat("\n", paste(rownames(s$coefficients), round(s$coefficients[,1],4), round(s$coefficients[,4],4), collapse=" | "), " R2", round(s$r.squared,4), "\n") }
cat("\nleave-one-pair-out (both model):\n")
for (i in 1:6) {
  dd <- d[-i]; s <- summary(lm(r ~ sa + ss, data=dd))$coefficients
  cat(sprintf("%s-%s r=%.3f axis=%.4f spec=%.4f R2=%.4f\n", d$a[i], d$b[i], d$r[i], s["saTRUE","Estimate"], s["ssTRUE","Estimate"], summary(lm(r~sa+ss,data=dd))$r.squared))
}
# D for 4 nested pair removal (drop pairs not phenotypes)
drop_pairs <- c("K11_IBD_STRICT|K11_UC_STRICT2","K11_IBD_STRICT|K11_CD_STRICT2","K11_UC_STRICT2|K11_CD_STRICT2","L12_PSORIASIS|L12_PSORI_VULG")
dd <- d[!paste(a,b,sep="|") %in% drop_pairs & !paste(b,a,sep="|") %in% drop_pairs]
cat(sprintf("\n4 pairs removed: n=%d D=%.4f\n", nrow(dd), dd[sa==TRUE,mean(r)]-dd[sa==FALSE,mean(r)]))
# 16-set: drop UC and PSORIASIS (keeping CD, PSV)
keep <- setdiff(ph, c("K11_UC_STRICT2","L12_PSORIASIS"))
dd2 <- d[a %in% keep & b %in% keep]
cat(sprintf("16-set: n=%d D=%.4f\n", length(keep), dd2[sa==TRUE,mean(r)]-dd2[sa==FALSE,mean(r)]))
# permutation P helper
set.seed(20261210); B <- 10000
permP <- function(dat, obs) { cnt <- 0
  for (i in 1:B) { av <- sample(ax); s <- av[dat$a]==av[dat$b]; if (dat[s==TRUE,mean(r)]-dat[s==FALSE,mean(r)] >= obs) cnt <- cnt+1 }
  (cnt+1)/(B+1) }
cat("P all:", permP(d, d[sa==TRUE,mean(r)]-d[sa==FALSE,mean(r)]), "\n")
cat("P 4pairs:", permP(dd, dd[sa==TRUE,mean(r)]-dd[sa==FALSE,mean(r)]), "\n")
cat("P 16set:", permP(dd2, dd2[sa==TRUE,mean(r)]-dd2[sa==FALSE,mean(r)]), "\n")
# 48 combos of 12-phenotype set
sets <- list(IBD=c("K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2"), PSO=c("L12_PSORIASIS","L12_PSORI_VULG"),
             MOOD=c("F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE"), LIVER=c("NAFLD","CIRRHOSIS_BROAD"), METAB=c("T2D","E4_OBESITY"))
fixed <- setdiff(ph, unlist(sets))
g <- expand.grid(sets[[1]],sets[[2]],sets[[3]],sets[[4]],sets[[5]], stringsAsFactors=FALSE)
res <- numeric(nrow(g))
for (i in 1:nrow(g)) { k <- c(fixed, unlist(g[i,])); dk <- d[a %in% k & b %in% k]
  res[i] <- dk[sa==TRUE,mean(r)]-dk[sa==FALSE,mean(r)] }
cat(sprintf("\n12-set 48 combos: min %.4f max %.4f median %.4f\n", min(res), max(res), median(res)))
fwrite(cbind(g, D=round(res,4)), file.path(root,"02_results/v12/Table_S5_48combos.csv"))
cat("k-means ARI at k=4 recomputed separately\n")

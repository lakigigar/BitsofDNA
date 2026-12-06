source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
b <- loadBottomly()
run <- function(cts, ph, design, label) {
  dds <- DESeq(DESeqDataSetFromMatrix(cts, ph, design), useT=TRUE, quiet=TRUE)
  r <- results(dds, alpha=0.05)
  rep <- which(mcols(dds)$replace)
  df <- mcols(dds)$tDegreesFreedom
  p_t <- 2*pt(abs(r$stat), df=df, lower.tail=FALSE)
  p_t[is.na(r$pvalue)] <- NA                       # keep Cook's / filtering NA pattern
  r2 <- r; r2$pvalue <- p_t
  pa2 <- DESeq2:::pvalueAdjustment(r2, TRUE, alpha=0.05, pAdjustMethod="BH")$padj
  data.frame(dataset=label, n=ncol(dds), df=unique(df[!is.na(df)])[1], n_refit=length(rep),
    refit_p_is_normal=isTRUE(all.equal(r$pvalue[rep], 2*pnorm(abs(r$stat[rep]), lower.tail=FALSE))),
    max_ratio_t_over_reported=max(p_t[rep]/r$pvalue[rep], na.rm=TRUE),
    refit_sig_reported=sum(r$padj[rep]<0.05, na.rm=TRUE), refit_sig_correct=sum(pa2[rep]<0.05, na.rm=TRUE),
    DE_reported=sum(r$padj<0.05, na.rm=TRUE), DE_correct=sum(pa2<0.05, na.rm=TRUE))
}
out <- run(b$cts, b$ph, ~strain, "Bottomly (10 v 11, ~strain)")
# a smaller real design: 7 v 7 subsample (minimum where replacement is active)
set.seed(7); keep <- c(sample(which(b$ph$strain=="B6"),7), sample(which(b$ph$strain=="D2"),7))
out <- rbind(out, run(b$cts[,keep], b$ph[keep,], ~strain, "Bottomly subsample (7 v 7)"))
saveRDS(out, file.path(RES,"a2.rds")); print(out)
## Simulation: 7 v 7, 10% DE genes, single-count outliers planted in 3% of genes
set.seed(8)
n <- 5000; m <- 14; g <- factor(rep(c("A","B"), each=7))
mu0 <- exp(rnorm(n, log(200), 1.5)); disp <- 0.05 + 1/mu0
lfc <- ifelse(runif(n) < 0.1, sample(c(-1,1), n, TRUE)*runif(n, 0.4, 1.2), 0)
mu <- outer(mu0, rep(1,m)) * 2^outer(lfc, as.numeric(g=="B"))
y <- matrix(rnbinom(n*m, mu=mu, size=1/disp), n, m)
o <- sample(n, 0.03*n); y[cbind(o, sample(m, length(o), TRUE))] <- y[cbind(o, sample(m, length(o), TRUE))]*20L + 100L
sim <- run(y, data.frame(g=g), ~g, "Simulation (7 v 7, outliers in 3% of genes)")
sim$z_to_t_note <- sprintf("p at |z|=3: normal %.4f vs t%d %.4f", 2*pnorm(-3), sim$df, 2*pt(-3, sim$df))
saveRDS(rbind(out, sim[, names(out)]), file.path(RES,"a2.rds")); print(sim)

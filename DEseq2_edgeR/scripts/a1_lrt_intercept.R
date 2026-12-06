source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
set.seed(101)
padjIF <- function(res, p, alpha=0.05) { res$pvalue <- p; DESeq2:::pvalueAdjustment(res, TRUE, alpha=alpha, pAdjustMethod="BH")$padj }
# LRT with the exact reduced-model (intercept-only) MLE substituted for DESeq2's shortcut
exactLRT <- function(dds) {
  nz <- !mcols(dds)$allZero
  y <- (if ("replaceCounts" %in% assayNames(dds)) assays(dds)[["replaceCounts"]] else counts(dds))[nz,]; nf <- DESeq2:::getSizeOrNormFactors(dds)[nz,]; a <- dispersions(dds)[nz]
  ll_full <- -mcols(dds)$deviance[nz]/2
  ll_red_shortcut <- ll_full - mcols(dds)$LRTStatistic[nz]/2
  ll_red_exact <- interceptMLE_ll(y, nf, a)
  stat <- rep(NA, nrow(dds)); stat[nz] <- 2*(ll_full - ll_red_exact)
  def <- rep(NA, nrow(dds)); def[nz] <- 2*(ll_red_exact - ll_red_shortcut)
  list(stat=stat, p=pchisq(pmax(stat,0), 1, lower.tail=FALSE), deficit=def)
}
out <- list()
## (a) Real data: the vignette's "simple LRT", DESeq(dds, test="LRT", reduced=~1)
real <- function(name, cts, cd, design) {
  dds <- DESeq(DESeqDataSetFromMatrix(cts, cd, design), test="LRT", reduced=~1, quiet=TRUE)
  r <- results(dds, alpha=0.05); ex <- exactLRT(dds)
  pex <- ex$p; pex[is.na(r$pvalue)] <- NA         # keep DESeq2's Cook's/zero NA pattern
  pa_b <- r$padj; pa_f <- padjIF(r, pex)
  sf <- sizeFactors(dds)
  data.frame(dataset=name, n=ncol(dds), sf_range=sprintf("%.2f--%.2f", min(sf), max(sf)),
    median_deficit=median(ex$deficit, na.rm=TRUE), p99_deficit=quantile(ex$deficit, .99, na.rm=TRUE),
    max_deficit=max(ex$deficit, na.rm=TRUE), min_deficit=min(ex$deficit, na.rm=TRUE),
    DE_buggy=sum(pa_b<0.05, na.rm=TRUE), DE_exact=sum(pa_f<0.05, na.rm=TRUE),
    only_buggy=sum(pa_b<0.05 & !(pa_f<0.05), na.rm=TRUE), only_exact=sum(!(pa_b<0.05) & pa_f<0.05, na.rm=TRUE),
    noIF_buggy=sum(p.adjust(r$pvalue,'BH')<0.05,na.rm=TRUE), noIF_exact=sum(p.adjust(pex,'BH')<0.05,na.rm=TRUE),
    thr_buggy=metadata(r)$filterThreshold, thr_exact={rr<-r; rr$pvalue<-pex; metadata(DESeq2:::pvalueAdjustment(rr,TRUE,alpha=0.05,pAdjustMethod='BH'))$filterThreshold})
}
b <- loadBottomly()
suppressMessages(library(airway)); data(airway)
out$real <- rbind(real("Bottomly (B6 vs D2, ~strain)", b$cts, b$ph, ~strain),
                  real("airway (dex, ~dex)", assay(airway), as.data.frame(colData(airway)), ~dex))
## (b) Single-cell scenario following the vignette's recommendations
sim_sc <- function(ncell=200, ngene=3000, sfsd=0.7) {
  sfc <- exp(rnorm(ncell, 0, sfsd)); sfc <- sfc/exp(mean(log(sfc)))
  mu0 <- exp(rnorm(ngene, log(0.5), 1.5)); disp <- 0.2 + 0.5/sqrt(mu0)
  y <- matrix(rnbinom(ngene*ncell, mu=outer(mu0, sfc), size=1/disp), ngene, ncell)
  y <- y[rowSums(y>0) >= 10, ]
  dds <- DESeqDataSetFromMatrix(y, data.frame(g=factor(rep(1:2, length.out=ncell))), ~g)
  sizeFactors(dds) <- sfc; dds }
out$sc <- do.call(rbind, lapply(c(0.3, 0.7, 1.0), function(sfsd) {
  dds <- DESeq(sim_sc(sfsd=sfsd), test="LRT", reduced=~1, useT=TRUE, minmu=1e-6,
               minReplicatesForReplace=Inf, quiet=TRUE)
  p0 <- mcols(dds)$LRTPvalue; ex <- exactLRT(dds)
  data.frame(sf_log_sd=sfsd, n_genes=nrow(dds), median_deficit=median(ex$deficit,na.rm=T), max_deficit=max(ex$deficit,na.rm=T),
    t01_buggy=mean(p0<0.01,na.rm=T), t01_exact=mean(ex$p<0.01,na.rm=T),
    t05_buggy=mean(p0<0.05,na.rm=T), t05_exact=mean(ex$p<0.05,na.rm=T)) }))
saveRDS(out, file.path(RES, "a1.rds")); print(out)

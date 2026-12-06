source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
origOptim <- DESeq2:::fitNbinomGLMsOptim
LOG <- new.env(); LOG$n <- 0
fixedOptim <- function(object, modelMatrix, lambda, rowsForOptim, rowStable, normalizationFactors,
                       alpha_hat, weights, useWeights, betaMatrix, betaSE, betaConv, beta_mat, mu, logLike, minmu=0.5) {
  res <- origOptim(object, modelMatrix, lambda, rowsForOptim, rowStable, normalizationFactors, alpha_hat,
                   weights, useWeights, betaMatrix, betaSE, betaConv, beta_mat, mu, logLike, minmu=minmu)
  r <- rowsForOptim; k <- counts(object)[r,,drop=FALSE]; w <- if (useWeights) weights[r,,drop=FALSE] else 1
  ll <- rowSums(w * matrix(dnbinom(k, mu=res$mu[r,,drop=FALSE], size=1/alpha_hat[r], log=TRUE), ncol=ncol(k)))
  LOG$n <- LOG$n + length(r); LOG$diff <- c(LOG$diff, ll - res$logLike[r])
  res$logLike[r] <- ll                       # same (unclamped) definition as the IRLS rows
  res }
lrt <- function(dds, fix, ...) {
  if (fix) { assignInNamespace("fitNbinomGLMsOptim", fixedOptim, "DESeq2"); on.exit(assignInNamespace("fitNbinomGLMsOptim", origOptim, "DESeq2")) }
  nbinomLRT(dds, quiet=TRUE, ...) }
compare <- function(dds, reduced, label, minmu=0.5) {
  LOG$n <- 0; LOG$diff <- NULL
  a <- lrt(dds, FALSE, reduced=reduced, minmu=minmu); b <- lrt(dds, TRUE, reduced=reduced, minmu=minmu)
  d <- mcols(a)$LRTStatistic - mcols(b)$LRTStatistic
  pa <- p.adjust(mcols(a)$LRTPvalue,"BH"); pb <- p.adjust(mcols(b)$LRTPvalue,"BH")
  data.frame(setting=label, minmu=minmu, rows_via_optim=LOG$n, genes_stat_changed=sum(abs(d)>1e-6, na.rm=TRUE),
             max_abs_stat_change=max(abs(d), na.rm=TRUE), n_genes=nrow(dds), negative_LRT_buggy=sum(mcols(a)$LRTStatistic < -1e-6, na.rm=TRUE), negative_LRT_fixed=sum(mcols(b)$LRTStatistic < -1e-6, na.rm=TRUE), min_LRT=min(mcols(a)$LRTStatistic,na.rm=TRUE),
             sig_buggy=sum(pa<0.05,na.rm=TRUE), sig_fixed=sum(pb<0.05,na.rm=TRUE))
}
b <- loadBottomly()
d1 <- estimateDispersions(estimateSizeFactors(DESeqDataSetFromMatrix(b$cts, b$ph, ~experiment+strain)), quiet=TRUE)
out <- compare(d1, ~experiment, "Bottomly ~experiment+strain vs ~experiment")
# low-count, sparse setting (single-cell-like) with 3 groups: where optim fallback is common
set.seed(9); n <- 3000; m <- 90; g <- factor(rep(1:3, each=30))
mu0 <- exp(rnorm(n, log(0.3), 1.2)); y <- matrix(rnbinom(n*m, mu=mu0, size=1/(0.5+0.5/sqrt(mu0))), n, m)
y <- y[rowSums(y>0)>=5,]
d2 <- DESeqDataSetFromMatrix(y, data.frame(g=g), ~g); sizeFactors(d2) <- exp(rnorm(m,0,0.5))
for (mm in c(0.5, 1e-6)) { d2e <- estimateDispersions(d2, quiet=TRUE, minmu=mm)
  out <- rbind(out, compare(d2e, ~1, "Sparse simulation, 3 groups x 30 (null)", minmu=mm)) }
saveRDS(out, file.path(RES,"a3.rds")); print(out)

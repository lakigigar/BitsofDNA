## GitHub issue #136: lfcShrink(type="apeglm"/"normal") refits genes whose outliers were
## replaced on the ORIGINAL counts, while dispersions and p-values come from the replaced counts.
## Run with DESeq2 1.55.3 (dev library) so that useReplaced= and the new warnings exist.
DEV <- TRUE  # needs R_LIBS_DEV (development DESeq2 1.55.3 / edgeR 5.1.0)
source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
suppressMessages(library(apeglm))
cat("DESeq2", as.character(packageVersion("DESeq2")), " apeglm", as.character(packageVersion("apeglm")), "\n")

shrink <- function(dds, coef, type, useReplaced) {
  msgs <- character(); warns <- character()
  r <- withCallingHandlers(
    lfcShrink(dds, coef=coef, type=type, useReplaced=useReplaced),
    message=function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning=function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(lfc=r$log2FoldChange, padj=r$padj,
       msg=any(grepl("replace", msgs, ignore.case=TRUE)),
       warn=any(grepl("sign", warns, ignore.case=TRUE)))
}

audit <- function(dds, coef, label, alpha=0.1) {
  mle <- results(dds, name=coef, alpha=alpha)
  rep <- which(mcols(dds)$replace %in% TRUE)
  sig <- rep[which(mle$padj[rep] < alpha)]
  rows <- list()
  for (type in c("apeglm", "normal")) for (ur in c(FALSE, TRUE)) {
    s <- shrink(dds, coef, type, ur)
    flip <- function(idx) sum(sign(s$lfc[idx]) != sign(mle$log2FoldChange[idx]) & mle$log2FoldChange[idx] != 0, na.rm=TRUE)
    grew <- sum(abs(s$lfc[rep]) > abs(mle$log2FoldChange[rep]) + 1e-8, na.rm=TRUE)
    rows[[length(rows)+1]] <- data.frame(dataset=label, type=type, useReplaced=ur,
      genes=nrow(dds), refit=length(rep), refit_sig=length(sig),
      flips_refit=flip(rep), flips_refit_sig=flip(sig), larger_than_mle=grew,
      max_abs_shrunk_refit=round(max(abs(s$lfc[rep]), na.rm=TRUE), 2),
      max_abs_mle_refit=round(max(abs(mle$log2FoldChange[rep]), na.rm=TRUE), 2),
      message=s$msg, sign_warning=s$warn)
  }
  do.call(rbind, rows)
}

## 1. The example in issue #136 (8 v 8, 60 planted outliers of 5000 counts)
set.seed(7)
dds <- makeExampleDESeqDataSet(n=2000, m=16, betaSD=1)
idx <- sample(nrow(dds), 60)
cnt <- counts(dds); cnt[cbind(idx, sample(ncol(dds), 60, replace=TRUE))] <- 5000L; counts(dds) <- cnt
dds <- DESeq(dds, quiet=TRUE)
out <- audit(dds, "condition_B_vs_A", "Issue #136 example (8 v 8)")

## 2. Simulation of a2_useT_refit.R: 7 v 7, 10% DE genes, outliers in 3% of genes
set.seed(8)
n <- 5000; m <- 14; g <- factor(rep(c("A","B"), each=7))
mu0 <- exp(rnorm(n, log(200), 1.5)); disp <- 0.05 + 1/mu0
lfc <- ifelse(runif(n) < 0.1, sample(c(-1,1), n, TRUE)*runif(n, 0.4, 1.2), 0)
mu <- outer(mu0, rep(1,m)) * 2^outer(lfc, as.numeric(g=="B"))
y <- matrix(rnbinom(n*m, mu=mu, size=1/disp), n, m)
o <- sample(n, 0.03*n); y[cbind(o, sample(m, length(o), TRUE))] <- y[cbind(o, sample(m, length(o), TRUE))]*20L + 100L
dds <- DESeq(DESeqDataSetFromMatrix(y, data.frame(g=g), ~g), quiet=TRUE)
out <- rbind(out, audit(dds, "g_B_vs_A", "Simulation (7 v 7, outliers in 3% of genes)"))

## 3. Bottomly, 10 v 11 (replacement active: >= 7 per strain)
b <- loadBottomly()
dds <- DESeq(DESeqDataSetFromMatrix(b$cts, b$ph, ~strain), quiet=TRUE)
out <- rbind(out, audit(dds, "strain_D2_vs_B6", "Bottomly (10 v 11, ~strain)"))

saveRDS(out, file.path(RES, "a8.rds"))
write.csv(out, file.path(RES, "a8_lfcshrink_replaced.csv"), row.names=FALSE)
print(out, row.names=FALSE)

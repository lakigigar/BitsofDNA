## Sensitivity of the real-data null (Section 3.7/3.8, Table 11) to sequencing batch.
## Same 20 random 3 v 3 splits of the 10 C57BL/6J mice as a6_local_trend.R (set.seed(12)).
## For each split: design ~g (as in a6) and ~batch+g (where estimable), for
##   DESeq2 Wald (parametric and local trend; defaults, and with independent filtering and Cook's cutoff off)
##   edgeR QL F-test.
## A split is "batch-confounded" when some batch occurs in only one of the two groups.
source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
cat("DESeq2", as.character(packageVersion("DESeq2")), " edgeR", as.character(packageVersion("edgeR")), "\n")
b <- loadBottomly(); ph <- b$ph
B6 <- which(ph$strain=="B6")
set.seed(12)
splits <- replicate(20, sample(B6, 6), simplify=FALSE)

one <- function(i) {
  idx <- splits[[i]]
  cts <- b$cts[, idx]; cts <- cts[rowSums(cts) >= 10, ]
  g <- factor(rep(c("x","y"), each=3)); batch <- droplevels(ph$experiment[idx])
  cd <- data.frame(g=g, batch=batch)
  confounded <- any(rowSums(table(batch, g) > 0) == 1)
  out <- list()
  for (des in c("~g", "~batch+g")) {
    X <- model.matrix(as.formula(des), cd)
    if (qr(X)$rank < ncol(X) || nrow(X) - ncol(X) < 1) next
    for (ft in c("parametric", "local")) {
      dds <- DESeqDataSetFromMatrix(cts, cd, as.formula(des))
      dds <- suppressMessages(DESeq(dds, fitType=ft, quiet=TRUE))
      for (filt in c(TRUE, FALSE)) {
        r <- results(dds, name="g_y_vs_x", alpha=0.1,
                     independentFiltering=filt, cooksCutoff=if (filt) TRUE else FALSE)
        out[[length(out)+1]] <- data.frame(method=paste0("DESeq2_", ft, if (filt) "" else "_nofilter"),
          design=des, DE=sum(r$padj < 0.1, na.rm=TRUE), p01=mean(r$pvalue < 0.01, na.rm=TRUE))
      }
    }
    y <- normLibSizes(DGEList(cts)); fit <- glmQLFit(y, X)
    p <- glmQLFTest(fit, coef="gy")$table$PValue
    out[[length(out)+1]] <- data.frame(method="edgeR_QL", design=des,
      DE=sum(p.adjust(p, "BH") < 0.1), p01=mean(p < 0.01))
  }
  cbind(split=i, batches=paste0(paste(batch[1:3], collapse=""), "|", paste(batch[4:6], collapse="")),
        confounded=confounded, resid_df_batch=6 - ncol(model.matrix(~batch+g, cd)), do.call(rbind, out))
}
res <- do.call(rbind, lapply(seq_along(splits), one))
saveRDS(res, file.path(RES, "a9_null_batch.rds"))
write.csv(res, file.path(RES, "a9_null_batch.csv"), row.names=FALSE)

summ <- function(d) aggregate(DE ~ method + design, d, function(x) c(mean=mean(x), median=median(x), any=sum(x > 0), n=length(x)))
cat("\nAll splits, design ~g\n"); print(summ(subset(res, design=="~g")))
both <- unique(res$split[res$design=="~batch+g"])
cat("\nSplits where ~batch+g is estimable:", length(both), "\n")
print(summ(subset(res, split %in% both)))
cat("\nConfounded splits:", unique(res$split[res$confounded]), "\n")
print(subset(res, split %in% c(4, 12))[, c("split","batches","method","design","DE")])

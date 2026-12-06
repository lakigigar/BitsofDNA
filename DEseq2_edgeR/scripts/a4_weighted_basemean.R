source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
origBM <- DESeq2:::getBaseMeansAndVariances
fixedBM <- function(object) {   # weighted mean / variance with sum(w) denominators
  cts <- counts(object, normalized=TRUE)
  w <- if ("weights" %in% assayNames(object)) assays(object)[["weights"]] else matrix(1, nrow(cts), ncol(cts))
  sw <- rowSums(w); bm <- rowSums(w*cts)/sw; bv <- rowSums(w*(cts-bm)^2)/(sw - rowSums(w^2)/sw)
  df <- DataFrame(baseMean=unname(bm), baseVar=unname(bv), allZero=unname(rowSums(counts(object))==0))
  mcols(df) <- DataFrame(type=rep("intermediate",3), description=c("mean of normalized counts for all samples","variance of normalized counts for all samples","all counts for a gene are zero"))
  if (all(c("baseMean","baseVar","allZero") %in% names(mcols(object)))) mcols(object)[c("baseMean","baseVar","allZero")] <- df else mcols(object) <- cbind(mcols(object), df)
  object }
b <- loadBottomly()
fitw <- function(w, fix) {
  if (fix) { assignInNamespace("getBaseMeansAndVariances", fixedBM, "DESeq2"); on.exit(assignInNamespace("getBaseMeansAndVariances", origBM, "DESeq2")) }
  dds <- DESeqDataSetFromMatrix(b$cts, b$ph, ~experiment+strain)
  if (!is.null(w)) assays(dds, withDimnames=FALSE)[["weights"]] <- w
  dds <- DESeq(dds, quiet=TRUE); r <- results(dds, alpha=0.05)
  list(dds=dds, r=r) }
W1 <- NULL
W05 <- matrix(0.5, nrow(b$cts), ncol(b$cts))
Wone <- matrix(1, nrow(b$cts), ncol(b$cts)); Wone[, 1] <- 0.1   # down-weight one suspect sample
cases <- list(list("no weights", W1), list("all weights = 0.5", W05), list("sample 1 weight = 0.1", Wone))
ref <- fitw(NULL, FALSE)
out <- do.call(rbind, lapply(cases, function(cc) do.call(rbind, lapply(c(FALSE, TRUE), function(fx) {
  f <- fitw(cc[[2]], fx); r <- f$r
  data.frame(weights=cc[[1]], version=if (fx) "fixed" else "current",
    median_baseMean_ratio=median(r$baseMean/ref$r$baseMean, na.rm=TRUE),
    median_dispFit_ratio=median(mcols(f$dds)$dispFit/mcols(ref$dds)$dispFit, na.rm=TRUE),
    filterThreshold=unname(metadata(r)$filterThreshold), DE=sum(r$padj<0.05, na.rm=TRUE),
    DE_vs_noweights_diff=sum(xor(r$padj<0.05, ref$r$padj<0.05), na.rm=TRUE)) }))))
saveRDS(out, file.path(RES,"a4.rds")); print(out, digits=4)

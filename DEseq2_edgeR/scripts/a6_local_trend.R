source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
b <- loadBottomly(); ph <- b$ph
B6 <- which(ph$strain=="B6")
set.seed(12)
one_split <- function(idx) {
  cts <- b$cts[, idx]; cts <- cts[rowSums(cts) >= 10, ]
  g <- factor(rep(c("x","y"), each=3))
  dds <- estimateSizeFactors(DESeqDataSetFromMatrix(cts, data.frame(g=g), ~g))
  dds <- estimateDispersionsGeneEst(dds, quiet=TRUE)
  res <- list()
  for (ft in c("parametric","local")) {
    d <- suppressMessages(estimateDispersionsFit(dds, fitType=ft, quiet=TRUE))
    usedFT <- attr(dispersionFunction(d), "fitType")
    d <- estimateDispersionsMAP(d, quiet=TRUE)
    for (uT in c(FALSE, TRUE)) {
      r <- results(nbinomWaldTest(d, useT=uT, quiet=TRUE), alpha=0.1)
      res[[paste(ft, if (uT) "useT" else "z", sep="_")]] <- c(p01=mean(r$pvalue<0.01, na.rm=TRUE), p001=mean(r$pvalue<0.001, na.rm=TRUE),
        DE=sum(r$padj<0.1, na.rm=TRUE), trend=median(mcols(d)$dispFit), fallback=as.numeric(usedFT!=ft)) } }
  y <- DGEList(cts, group=g); y <- normLibSizes(y); fit <- glmQLFit(y, model.matrix(~g))
  p <- glmQLFTest(fit)$table$PValue
  res$edgeR_QL <- c(p01=mean(p<0.01), p001=mean(p<0.001), DE=sum(p.adjust(p,"BH")<0.1), trend=NA, fallback=NA)
  do.call(rbind, lapply(names(res), function(n) data.frame(method=n, t(res[[n]]))))
}
splits <- replicate(20, sample(B6, 6), simplify=FALSE)
null <- do.call(rbind, lapply(seq_along(splits), function(i) cbind(rep=i, one_split(splits[[i]]))))
saveRDS(null, file.path(RES,"a6_null.rds"))
print(aggregate(cbind(p01,p001,DE,trend,fallback) ~ method, data=null, FUN=mean, na.action=na.pass))
## Real (non-null) comparison: B6 vs D2, 3 v 3 from experiment 4 (same batch)
s <- which(ph$experiment=="4"); s <- c(s[ph$strain[s]=="B6"][1:3], s[ph$strain[s]=="D2"][1:3])
cts <- b$cts[, s]; cts <- cts[rowSums(cts)>=10,]
real <- sapply(c("parametric","local"), function(ft) { d <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cts, ph[s,], ~strain), fitType=ft, quiet=TRUE))
  c(DE=sum(results(d, alpha=0.1)$padj<0.1, na.rm=TRUE), trend=median(mcols(d)$dispFit), fallback=attr(dispersionFunction(d),"fitType")!=ft) })
saveRDS(real, file.path(RES,"a6_real.rds")); print(real)

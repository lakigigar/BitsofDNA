source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
suppressMessages(library(airway)); data(airway)
set.seed(11)
madsq_logchisq <- function(k) mad(log(rchisq(4e6, k)/k))^2      # what MAD^2 measures under pure sampling noise
one <- function(label, cts, cd, design) {
  dds <- estimateDispersionsFit(estimateDispersionsGeneEst(estimateSizeFactors(DESeqDataSetFromMatrix(cts, cd, design)), quiet=TRUE), quiet=TRUE)
  mm <- model.matrix(design, as.data.frame(colData(dds))); k <- nrow(mm) - ncol(mm)
  v <- attr(dispersionFunction(dds), "varLogDispEsts")
  cur <- DESeq2:::estimateDispersionsPriorVar(dds)
  cor <- max(v - madsq_logchisq(k), 0.25)
  fit <- function(pv) { d <- nbinomWaldTest(estimateDispersionsMAP(dds, dispPriorVar=pv, quiet=TRUE), quiet=TRUE); results(d, alpha=0.05) }
  r0 <- fit(cur); r1 <- fit(cor)
  data.frame(dataset=label, resid_df=k, MAD2_resid=v, trigamma=trigamma(k/2), MAD2_null=madsq_logchisq(k),
             priorVar_current=cur, priorVar_corrected=cor, DE_current=sum(r0$padj<0.05,na.rm=T), DE_corrected=sum(r1$padj<0.05,na.rm=T),
             differ=sum(xor(r0$padj<0.05, r1$padj<0.05), na.rm=TRUE))
}
b <- loadBottomly(); ph <- b$ph
s3 <- c(which(ph$strain=="B6")[1:3], which(ph$strain=="D2")[1:3])
out <- rbind(one("airway (~dex), 4 v 4", assay(airway), as.data.frame(colData(airway)), ~dex),
             one("Bottomly 3 v 3 (~strain)", b$cts[,s3], ph[s3,], ~strain),
             one("Bottomly (~experiment+strain)", b$cts, ph, ~experiment+strain))
saveRDS(out, file.path(RES,"a5.rds")); print(out, digits=3)

DEV <- TRUE  # needs R_LIBS_DEV (development DESeq2 1.55.3 / edgeR 5.1.0)
source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R")); suppressMessages({library(edgeR)})
cat("edgeR", as.character(packageVersion("edgeR")), " DESeq2", as.character(packageVersion("DESeq2")), "\n")
b <- loadBottomly(); ph <- b$ph
y <- normLibSizes(DGEList(b$cts, group=ph$strain)); y <- y[filterByExpr(y, group=ph$strain),,keep.lib.sizes=FALSE]
d <- model.matrix(~experiment+strain, ph)
## E1 directly on 5.1.3
y1 <- estimateDisp(y, d)
r_implicit <- glmQLFTest(glmQLFit(y1)); r_explicit <- glmQLFTest(glmQLFit(y1, d))
cat("E1: design stored:", !is.null(y1$design), " DE implicit:", sum(p.adjust(r_implicit$table$PValue,"BH")<.05),
    " DE explicit:", sum(p.adjust(r_explicit$table$PValue,"BH")<.05), " coef tested implicit:", colnames(glmQLFit(y1)$design)[2], "\n")
## E2
print(try(estimateDisp(matrix(0L,0,4), design=cbind(1,c(0,0,1,1)))))
## E3
f0 <- glmQLFit(y, d); f1 <- suppressWarnings(glmQLFit(y, d, top.proportion=0.5)); f2 <- glmQLFit(y, d, keep.unit.mat=TRUE)
cat("E3: top.proportion ignored:", identical(f0$dispersion, f1$dispersion), " unit matrices:", !is.null(f2$leverage), "\n")
## DESeq2 dev: rerun spot checks of the main findings
suppressMessages(library(DESeq2))
dds <- DESeqDataSetFromMatrix(b$cts, ph, ~experiment+strain)
dds <- suppressMessages(DESeq(dds, test="LRT", reduced=~experiment))
cat("DESeq2 B3: negative LRT stats:", sum(mcols(dds)$LRTStatistic < 0, na.rm=TRUE), "\n")
dds1 <- suppressMessages(DESeq(DESeqDataSetFromMatrix(b$cts, ph, ~strain), test="LRT", reduced=~1))
cat("DESeq2 B1: DE", sum(results(dds1)$padj<.05, na.rm=TRUE), "\n")
## E5 with 5.1.3's decideTests
env <- new.env(parent=asNamespace("edgeR")); src <- Sys.getenv("EDGER_SRC"); if (!nzchar(src)) stop("set EDGER_SRC to a checkout of the edgeR 5.1.3 source")
sys.source(file.path(src, "R", "decidetestsDGE.R"), env)
f <- glmQLFit(y, d); r <- glmQLFTest(f); dt <- env$decideTests.DGELRT(r, lfc=1)
unshr <- f$unshrunk.coefficients[,"strainD2"]/log(2); sig <- p.adjust(r$table$PValue,"BH")<.05
cat("E5: sig", sum(sig), " dt lfc1", sum(dt!=0), " unshrunk>=1", sum(sig&abs(unshr)>=1), " glmTreat", sum(p.adjust(glmTreat(f,lfc=1)$table$PValue,"BH")<.05), "\n")

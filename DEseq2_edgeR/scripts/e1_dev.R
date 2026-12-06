DEV <- TRUE  # needs R_LIBS_DEV (development DESeq2 1.55.3 / edgeR 5.1.0)
source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R")); suppressMessages(library(edgeR))
b <- loadBottomly(); ph <- b$ph
y <- normLibSizes(DGEList(b$cts, group=ph$strain)); y <- y[filterByExpr(y, group=ph$strain),,keep.lib.sizes=FALSE]
d <- model.matrix(~experiment+strain, ph); y1 <- estimateDisp(y, d)
s_imp <- p.adjust(glmQLFTest(glmQLFit(y1))$table$PValue,"BH")<.05
s_exp <- p.adjust(glmQLFTest(glmQLFit(y1, d))$table$PValue,"BH")<.05
out <- c(version=as.character(packageVersion("edgeR")), explicit=sum(s_exp), implicit=sum(s_imp), only_explicit=sum(s_exp&!s_imp), only_implicit=sum(s_imp&!s_exp))
saveRDS(out, file.path(RES,"e1_dev.rds")); print(out)
## per-gene p-values for the figure (edgeR 5.1.0)
write.csv(data.frame(p_explicit = glmQLFTest(glmQLFit(y1, d))$table$PValue,
                     p_implicit = glmQLFTest(glmQLFit(y1))$table$PValue,
                     sig_explicit = s_exp, sig_implicit = s_imp),
          file.path(RES, "fig_edger_design.csv"), row.names = FALSE)

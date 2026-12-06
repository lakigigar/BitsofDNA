source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
b <- loadBottomly(); ph <- b$ph
y <- normLibSizes(DGEList(b$cts, group=ph$strain)); y <- y[filterByExpr(y, group=ph$strain),,keep.lib.sizes=FALSE]
d <- model.matrix(~experiment+strain, ph)
y4 <- estimateDisp(y, d)           # edgeR 4.6.3: y4$design is the user's design
y5 <- y4; y5$design <- NULL         # edgeR 5.x: design is never stored
r4 <- glmQLFTest(glmQLFit(y4)); r5 <- glmQLFTest(glmQLFit(y5))
s4 <- p.adjust(r4$table$PValue,"BH")<0.05; s5 <- p.adjust(r5$table$PValue,"BH")<0.05
out <- data.frame(stored_design_4.6.3=paste(colnames(y4$design),collapse=","), model_used_5.x=paste(colnames(glmQLFit(y5)$design),collapse=","),
  DE_4.6.3=sum(s4), DE_5.x=sum(s5), only_4.6.3=sum(s4&!s5), only_5.x=sum(s5&!s4))
saveRDS(out, file.path(RES,"e1.rds")); print(out)

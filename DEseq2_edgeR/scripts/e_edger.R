source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
b <- loadBottomly(); ph <- b$ph
out <- list()
## E1: estimateDisp.DGEList never stores the default design -- does anything downstream change?
y <- normLibSizes(DGEList(b$cts, group=ph$strain)); y <- y[filterByExpr(y),,keep.lib.sizes=FALSE]
y1 <- estimateDisp(y)                       # no design given
out$E1 <- data.frame(design_stored=!is.null(y1$design),
  identical_QL_results=isTRUE(all.equal(glmQLFTest(glmQLFit(y1))$table, glmQLFTest(glmQLFit(y1, design=model.matrix(~ph$strain)))$table, check.attributes=FALSE)))
## E3: what a user who sets top.proportion loses (edgeR 4.6.3 still honours it)
d <- model.matrix(~experiment+strain, ph)
s3 <- c(which(ph$strain=="B6")[1:3], which(ph$strain=="D2")[1:3])
y3 <- normLibSizes(DGEList(b$cts[,s3], group=ph$strain[s3])); y3 <- y3[filterByExpr(y3),,keep.lib.sizes=FALSE]
d3 <- model.matrix(~strain, ph[s3,])
tp <- function(yy, dd, prop) { f <- if (is.null(prop)) glmQLFit(yy, dd) else glmQLFit(yy, dd, top.proportion=prop)
  r <- glmQLFTest(f); c(top.proportion=if (is.null(prop)) f$top.proportion else prop, common.disp=mean(f$dispersion), DE=sum(p.adjust(r$table$PValue,"BH")<0.05)) }
out$E3 <- rbind(cbind(data="Bottomly ~experiment+strain", as.data.frame(t(sapply(list(NULL,0.5,1), function(p) tp(y, d, p))))),
                cbind(data="Bottomly 3 v 3", as.data.frame(t(sapply(list(NULL,0.5,1), function(p) tp(y3, d3, p))))))
## E3b: when could dropping dispCoxReid's subset=10000 / min.row.sum=5 matter?
topprop <- function(G, df) pmin(0.02 + 0.98*(20/(G*sqrt(df)))^(1/3), 1)
out$E3b <- data.frame(genes=c(2e4, 6e4, 1e5, 5e5), ntop_df4=ceiling(topprop(c(2e4,6e4,1e5,5e5),4)*c(2e4,6e4,1e5,5e5)),
                      subset_would_trigger=ceiling(topprop(c(2e4,6e4,1e5,5e5),4)*c(2e4,6e4,1e5,5e5)) >= 2e4)
## E7: decideTests(lfc=) thresholds the prior.count-shrunk logFC, not the tested (unshrunk) one
f <- glmQLFit(y, d); r <- glmQLFTest(f)
dt <- decideTests(r, lfc=1)
unshr <- f$unshrunk.coefficients[,"strainD2"]/log(2)
sig <- p.adjust(r$table$PValue,"BH") < 0.05
out$E7 <- data.frame(sig=sum(sig), dt_lfc1=sum(dt!=0), with_unshrunk_lfc=sum(sig & abs(unshr)>=1),
                     dropped_by_shrinkage=sum(sig & abs(unshr)>=1 & abs(r$table$logFC)<1),
                     max_abs_unshrunk_among_dropped=max(abs(unshr[sig & abs(unshr)>=1 & abs(r$table$logFC)<1]), 0),
                     glmTreat_lfc1=sum(p.adjust(glmTreat(f, lfc=1)$table$PValue,"BH")<0.05))
saveRDS(out, file.path(RES,"edger.rds")); print(out)

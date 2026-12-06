source(file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "common.R"))
set.seed(13)
## (i) MAD^2 of log chi-square vs trigamma (bug 5)
mt <- do.call(rbind, lapply(c(4,5,6,8,10,20,50), function(k) { x <- log(rchisq(4e6,k)/k)
  data.frame(df=k, trigamma=trigamma(k/2), MAD2=mad(x)^2, ratio=mad(x)^2/trigamma(k/2)) }))
## (ii) trend estimate vs truth under constant dispersion (bug 6)
tr <- do.call(rbind, lapply(c(6,8,12,20), function(m) do.call(rbind, lapply(1:3, function(rep) {
  n <- 5000; true <- 0.1; mu0 <- exp(runif(n, log(50), log(5000)))
  cts <- matrix(rnbinom(n*m, mu=mu0, size=1/true), n, m)
  dds <- DESeqDataSetFromMatrix(cts, data.frame(g=factor(rep(1:2, each=m/2))), ~g); sizeFactors(dds) <- rep(1,m)
  dds <- estimateDispersionsGeneEst(dds, quiet=TRUE)
  f <- function(ft) { d <- suppressMessages(estimateDispersionsFit(dds, fitType=ft, quiet=TRUE)); c(median(mcols(d)$dispFit), attr(dispersionFunction(d),"fitType")!=ft) }
  p <- f("parametric"); l <- f("local"); mn <- f("mean")
  data.frame(m=m, df=m-2, rep=rep, parametric=p[1], parametric_fellback=p[2], local=l[1], mean=mn[1],
             expected_local=true*exp(digamma((m-2)/2) - log((m-2)/2))) }))))
## (iii) null calibration, 3 v 3, constant dispersion 0.1 (bugs 6 and Wald-normal)
n <- 8000; m <- 6; mu0 <- exp(runif(n, log(50), log(5000)))
cts <- matrix(rnbinom(n*m, mu=mu0, size=1/0.1), n, m); grp <- factor(rep(1:2, each=3))
cal <- do.call(rbind, lapply(list(c("parametric",FALSE), c("local",FALSE), c("parametric",TRUE), c("local",TRUE)), function(a) {
  dds <- DESeqDataSetFromMatrix(cts, data.frame(g=grp), ~g); sizeFactors(dds) <- rep(1,m)
  dds <- DESeq(dds, fitType=a[1], useT=as.logical(a[2]), quiet=TRUE); p <- results(dds, cooksCutoff=FALSE, independentFiltering=FALSE)$pvalue
  data.frame(method=paste0("DESeq2 ", a[1], if (as.logical(a[2])) " + useT" else ""), final_disp=median(dispersions(dds)), p01=mean(p<0.01), p001=mean(p<0.001)) }))
y <- DGEList(cts, group=grp); p <- glmQLFTest(glmQLFit(y, model.matrix(~grp)))$table$PValue
cal <- rbind(cal, data.frame(method="edgeR QL", final_disp=NA, p01=mean(p<0.01), p001=mean(p<0.001)))
saveRDS(list(mad=mt, trend=tr, cal=cal), file.path(RES,"a7.rds"))
print(mt, digits=3); print(aggregate(cbind(parametric, parametric_fellback, local, mean, expected_local) ~ df, tr, mean), digits=3); print(cal, digits=3)
## figure: trend / truth vs df
pdf(file.path(FIG,"trend_bias.pdf"), width=5.5, height=4)
ag <- aggregate(cbind(parametric, local, mean, expected_local) ~ df, tr, mean)
plot(ag$df, ag$local/0.1, type="b", pch=19, col="firebrick", ylim=c(0.7,1.05), xlab="residual degrees of freedom",
     ylab="median fitted trend / true dispersion", main="DESeq2 dispersion trend under constant dispersion")
lines(ag$df, ag$parametric/0.1, type="b", pch=17, col="steelblue"); lines(ag$df, ag$mean/0.1, type="b", pch=15, col="darkgreen")
lines(ag$df, ag$expected_local/0.1, lty=2, col="firebrick"); abline(h=1, col="grey40")
legend("bottomright", c("fitType='local'","fitType='parametric' (as returned)","fitType='mean'", expression(exp(E~log~chi[k]^2/k))),
       col=c("firebrick","steelblue","darkgreen","firebrick"), pch=c(19,17,15,NA), lty=c(1,1,1,2), bty="n", cex=0.8)
dev.off()

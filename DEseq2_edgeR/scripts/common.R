if (exists("DEV") && isTRUE(DEV)) .libPaths(c(Sys.getenv("R_LIBS_DEV"), .libPaths()))
suppressMessages({library(DESeq2); library(edgeR)})
## Scripts can be run from any directory (Rscript path/to/scripts/a1_lrt_intercept.R); paths are resolved
## relative to the scripts directory.
## Data: run ./fetch_data.sh once (Bottomly et al. counts from ReCount); airway and apeglm come from Bioconductor.
SCRIPTS <- local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(normalizePath(f[1])) else getwd()})
REPORT <- normalizePath(file.path(SCRIPTS, ".."))
DATA <- Sys.getenv("BOTTOMLY_DIR", file.path(REPORT, "data", "bottomly"))
RES  <- file.path(REPORT, "results")
FIG  <- file.path(REPORT, "figures")
if (!file.exists(file.path(DATA, "counts.txt"))) stop("Bottomly data not found in ", DATA, "; run ./fetch_data.sh")
## Scripts that need the development versions (DESeq2 1.55.3, edgeR 5.1.0) set DEV <- TRUE before sourcing this file;
## install those versions into a separate library and set R_LIBS_DEV to its path.
## Record R and package versions for each script in results/<script>_versions.txt on exit.
.Last <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
  if (!length(f)) return(invisible())
  pk <- c("DESeq2", "edgeR", "limma", "apeglm", "airway")
  v <- vapply(pk, function(p) if (p %in% loadedNamespaces()) as.character(packageVersion(p)) else NA_character_, "")
  writeLines(c(R.version.string, paste(pk[!is.na(v)], v[!is.na(v)])),
             file.path(RES, paste0(sub("\\.R$", "", basename(f)), "_versions.txt")))
}
loadBottomly <- function() {
  cts <- as.matrix(read.delim(file.path(DATA,"counts.txt"), row.names=1))
  ph  <- read.table(file.path(DATA,"pheno.txt"), header=TRUE, stringsAsFactors=FALSE)
  ph$strain <- factor(ifelse(ph$strain=="C57BL/6J","B6","D2"))
  ph$experiment <- factor(ph$experiment.number)
  rownames(ph) <- ph$sample.id
  cts <- cts[, ph$sample.id]; storage.mode(cts) <- "integer"
  list(cts=cts[rowSums(cts) > 0, ], ph=ph)
}
# Exact MLE log-likelihood of the intercept-only NB model with offsets (log size factor)
interceptMLE_ll <- function(y, nf, disp) {
  sapply(seq_len(nrow(y)), function(i) {
    f <- function(b) sum(dnbinom(y[i,], mu=nf[i,]*exp(b), size=1/disp[i], log=TRUE))
    lm <- log(sum(y[i,])/sum(nf[i,]) + 1e-8)
    optimize(f, c(lm-10, lm+10), maximum=TRUE, tol=1e-10)$objective })
}
# Patched copy of fitNbinomGLMs WITHOUT the intercept-only shortcut (bug 1 fix)
patchedFit <- local({
  f <- DESeq2:::fitNbinomGLMs
  b <- deparse(body(f)); i <- grep("justIntercept & all\\(lambda <= 1e-06\\)", b)
  stopifnot(length(i)==1); b[i] <- sub("justIntercept & all\\(lambda <= 1e-06\\)", "FALSE", b[i])
  body(f) <- parse(text=paste(b, collapse="\n"))[[1]]; f })
with_fix1 <- function(expr) {
  orig <- DESeq2:::fitNbinomGLMs
  assignInNamespace("fitNbinomGLMs", patchedFit, "DESeq2")
  on.exit(assignInNamespace("fitNbinomGLMs", orig, "DESeq2"))
  expr
}

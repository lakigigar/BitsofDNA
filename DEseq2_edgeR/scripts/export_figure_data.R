# Export the saved results used by the figures to CSV (figures are drawn in Python).
RES <- file.path(local({f <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)); if (length(f)) dirname(f[1]) else "."}), "..", "results")
a1 <- readRDS(file.path(RES, "a1.rds"))
write.csv(a1$sc, file.path(RES, "fig_lrt_typeI.csv"), row.names = FALSE)
a7 <- readRDS(file.path(RES, "a7.rds"))
write.csv(a7$trend, file.path(RES, "fig_trend_bias.csv"), row.names = FALSE)
write.csv(a7$cal, file.path(RES, "fig_null_calibration.csv"), row.names = FALSE)
write.csv(readRDS(file.path(RES, "a6_null.rds")), file.path(RES, "fig_null_splits.csv"), row.names = FALSE)

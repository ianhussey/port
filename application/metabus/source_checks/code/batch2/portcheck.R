suppressMessages(library(port))
a <- commandArgs(TRUE)
R <- as.matrix(read.csv(a[1], header=FALSE)); d <- as.integer(a[2])
r <- check_corr_psd(R, decimals=d)
e <- tryCatch(excusable_delta(R), error=function(e) NA)
es <- if (is.list(e)) e[[1]] else e
cat(r$verdict, r$tier, signif(r$margin,4), signif(as.numeric(es)/(0.5*10^-d),4), "\n")

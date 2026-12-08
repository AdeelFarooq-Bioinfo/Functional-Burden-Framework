args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
cols <- c("R_shannon","V_shannon","S_shannon")
x <- as.matrix(d[,cols]); stopifnot(all(is.finite(x)))
mu <- colMeans(x); sd <- sqrt(colMeans(sweep(x,2,mu)^2)); stopifnot(all(sd > 0))
d$FBS <- rowSums(sweep(sweep(x,2,mu),2,sd,"/"))
save_table(data.frame(feature=cols,mean=mu,sd=sd),"fbs_scaling.csv")
save_table(d,"burden.csv")

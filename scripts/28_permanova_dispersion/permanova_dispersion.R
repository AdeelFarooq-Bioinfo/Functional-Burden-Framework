args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
stopifnot(requireNamespace("vegan",quietly=TRUE)); set.seed(42)
cols<-c("R_total","R_richness","R_shannon","R_density_per_Mb","V_total","V_richness","V_shannon","V_density_per_Mb","S_total","S_richness","S_shannon","S_density_per_Mb","log_Length","N50","Contigs","FI"); x<-scale(d[,cols]); stopifnot(all(is.finite(x))); group<-factor(d$isolation_source); dis<-dist(x); fit<-vegan::adonis2(dis~group,permutations=9999); save_table(data.frame(term=rownames(fit),fit),"permanova.csv"); bd<-vegan::betadisper(dis,group); perm<-vegan::permutest(bd,permutations=9999); save_table(data.frame(term=rownames(perm$tab),perm$tab),"dispersion.csv")

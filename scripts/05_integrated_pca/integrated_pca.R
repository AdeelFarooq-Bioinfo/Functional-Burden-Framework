args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
cols <- c("R_total","R_richness","R_shannon","R_density_per_Mb","V_total","V_richness","V_shannon","V_density_per_Mb","S_total","S_richness","S_shannon","S_density_per_Mb","log_Length","N50","Contigs","FI")
x <- as.matrix(d[,cols]); stopifnot(all(is.finite(x)), all(apply(x,2,sd)>0))
p <- prcomp(x, center=TRUE, scale.=TRUE)
coords <- d[,setdiff(names(d),grep("^PC[0-9]+$",names(d),value=TRUE))]
coords <- cbind(coords, as.data.frame(p$x))
save_table(coords,"pca_coordinates.csv")
save_table(data.frame(feature=rownames(p$rotation),p$rotation),"pca_loadings.csv")
save_table(data.frame(PC=colnames(p$x),variance_explained=p$sdev^2/sum(p$sdev^2)),"pca_variance.csv")

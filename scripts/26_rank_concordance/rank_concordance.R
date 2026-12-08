args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
save_plot <- function(name, draw, width=7, height=5) {
  pdf(file.path(out, paste0(name, ".pdf")), width=width, height=height)
  draw(); dev.off()
  png(file.path(out, paste0(name, ".png")), width=width, height=height, units="in", res=600)
  draw(); dev.off()
}
m<-xtabs(mean_abs_shap~feature+species,d); stopifnot(!anyDuplicated(d[,c("feature","species")]),all(table(d$feature)==ncol(m))); rho<-cor(m,method="spearman"); save_table(data.frame(species=rownames(rho),rho,check.names=FALSE),"spearman.csv"); save_plot("rank_concordance",function(){par(mar=c(9,9,2,1)); image(seq_len(ncol(rho)),seq_len(nrow(rho)),rho,zlim=c(-1,1),col=hcl.colors(100,"Blue-Red 3"),axes=FALSE,xlab="",ylab=""); axis(1,seq_len(ncol(rho)),colnames(rho),las=2,cex.axis=.7); axis(2,seq_len(nrow(rho)),rownames(rho),las=2,cex.axis=.7); for(i in seq_len(ncol(rho))) for(j in seq_len(nrow(rho))) text(i,j,round(rho[i,j],2))})

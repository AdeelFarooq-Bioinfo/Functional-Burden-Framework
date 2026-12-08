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
cols <- c("R_total","R_richness","R_shannon","R_density_per_Mb","V_total","V_richness","V_shannon","V_density_per_Mb","S_total","S_richness","S_shannon","S_density_per_Mb","log_Length","N50","Contigs","FI")
x<-as.matrix(d[,cols]); stopifnot(all(is.finite(x)),all(apply(x,2,sd)>0)); z<-scale(x); a<-aggregate(z,list(component=d$component),mean); save_table(a,"component_fingerprints.csv")
save_plot("fingerprints",function(){par(mar=c(10,5,2,1)); m<-as.matrix(a[,-1]); image(seq_len(ncol(m)),seq_len(nrow(m)),t(m),axes=FALSE,col=hcl.colors(100,"Blue-Red 3"),xlab="",ylab="Component"); axis(1,seq_len(ncol(m)),colnames(m),las=2,cex.axis=.65); axis(2,seq_len(nrow(m)),a$component,las=2)},10,6)

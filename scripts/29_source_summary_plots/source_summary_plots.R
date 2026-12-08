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
cols<-c("FBS","R_density_per_Mb","V_density_per_Mb","S_density_per_Mb","FI"); a<-aggregate(d[,cols],list(source=d$isolation_source),median); save_table(a,"source_medians.csv"); save_plot("FBS_by_source",function(){par(mar=c(10,4,2,1)); boxplot(FBS~isolation_source,d,las=2,outline=FALSE,col="grey85",ylab="FBS")},10,6); m<-scale(as.matrix(a[,cols[2:4]])); save_table(data.frame(source=a$source,m),"density_zscores.csv")

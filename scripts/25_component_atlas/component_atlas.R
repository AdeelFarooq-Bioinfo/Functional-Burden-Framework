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
a<-as.data.frame(table(d$component,d$isolation_source,d$species)); names(a)<-c("component","source","species","n"); save_table(a,"component_composition.csv"); sizes<-as.data.frame(table(d$component)); names(sizes)<-c("component","n"); sizes$proportion<-sizes$n/sum(sizes$n); save_table(sizes,"component_sizes.csv"); save_plot("component_sizes",function() barplot(sizes$n,names.arg=sizes$component,xlab="GMM component",ylab="Genomes")); pal<-setNames(hcl.colors(nrow(sizes),"Dark 3"),sizes$component); save_plot("component_map",function(){plot(d$PC1,d$PC2,pch=16,cex=.5,col=pal[as.character(d$component)],xlab="PC1",ylab="PC2"); legend("topright",legend=names(pal),col=pal,pch=16,cex=.7)})

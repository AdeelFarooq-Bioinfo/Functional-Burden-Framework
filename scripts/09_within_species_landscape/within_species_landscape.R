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
s <- factor(d$isolation_source); colors <- setNames(hcl.colors(nlevels(s),"Dark 3"),levels(s)); pal <- hcl.colors(100,"Viridis")
lim <- range(d$FBS); bins <- pmax(1,pmin(100,1+floor(99*(d$FBS-lim[1])/max(diff(lim),1e-12))))
for(sp in unique(d$species)) {
 i <- d$species==sp; tag <- gsub("[^A-Za-z0-9]+","_",sp)
 save_plot(paste0(tag,"_source"),function(){plot(d$PC1[i],d$PC2[i],xlim=range(d$PC1),ylim=range(d$PC2),col=colors[s[i]],pch=16,cex=.5,xlab="PC1",ylab="PC2"); legend("topright",legend=names(colors),col=colors,pch=16,cex=.65)})
 save_plot(paste0(tag,"_FBS"),function(){plot(d$PC1[i],d$PC2[i],xlim=range(d$PC1),ylim=range(d$PC2),col=pal[bins[i]],pch=16,cex=.5,xlab="PC1",ylab="PC2")})
}

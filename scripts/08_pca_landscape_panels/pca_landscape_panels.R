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
cols <- c("FBS","R_richness","V_richness","S_richness")
pal <- hcl.colors(100,"Viridis")
for (v in cols) {
 z <- d[[v]]; lim <- range(z); bins <- if(diff(lim)==0) rep(50,length(z)) else pmax(1,pmin(100,1+floor(99*(z-lim[1])/diff(lim))))
 save_plot(paste0("PCA_",v), function() {layout(matrix(c(1,2),1),widths=c(5,1)); par(mar=c(4,4,2,1)); plot(d$PC1,d$PC2,pch=16,cex=.45,col=pal[bins],xlab="PC1",ylab="PC2"); par(mar=c(4,1,2,3)); image(1,seq(lim[1],if(diff(lim)==0) lim[1]+1 else lim[2],length.out=100),matrix(1:100,1),col=pal,axes=FALSE,xlab="",ylab=""); axis(4); mtext(v,4,line=2)})
}
s <- factor(d$isolation_source); colors <- setNames(hcl.colors(nlevels(s),"Dark 3"),levels(s))
save_plot("PCA_source",function(){plot(d$PC1,d$PC2,pch=16,cex=.45,col=colors[s],xlab="PC1",ylab="PC2"); legend("topright",legend=names(colors),col=colors,pch=16,cex=.65)})

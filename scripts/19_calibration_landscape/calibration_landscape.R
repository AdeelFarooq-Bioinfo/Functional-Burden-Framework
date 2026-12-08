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
p<-d$oof_prob; breaks<-unique(quantile(p,seq(0,1,.1))); stopifnot(length(breaks)>1)
d$bin<-cut(p,breaks,include.lowest=TRUE); a<-aggregate(cbind(oof_prob,label_clinical)~bin,d,mean); a$n<-as.integer(table(d$bin)[as.character(a$bin)]); save_table(a,"calibration.csv")
save_table(aggregate(cbind(oof_prob,label_clinical)~isolation_source,d,mean),"source_probabilities.csv")
save_plot("calibration",function(){plot(a$oof_prob,a$label_clinical,type="b",xlim=c(0,1),ylim=c(0,1),xlab="Mean predicted probability",ylab="Observed clinical fraction"); abline(0,1,lty=2)})
pal<-hcl.colors(101,"Viridis"); save_plot("probability_landscape",function() plot(d$PC1,d$PC2,pch=16,cex=.5,col=pal[1+floor(p*100)],xlab="PC1",ylab="PC2"))

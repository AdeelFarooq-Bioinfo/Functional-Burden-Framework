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
roc <- function(y,p) {o <- order(p,decreasing=TRUE); y<-y[o]; p<-p[o]; i<-c(which(diff(p)!=0),length(p)); data.frame(FPR=c(0,cumsum(1-y)[i]/sum(1-y)),TPR=c(0,cumsum(y)[i]/sum(y)))}
y<-d$label_clinical; p<-d$oof_prob; stopifnot(all(y %in% c(0,1)),length(unique(y))==2,all(p>=0 & p<=1))
r<-roc(y,p); save_table(r,"pooled_ROC.csv")
folds<-lapply(split(d,d$fold),function(g) roc(g$label_clinical,g$oof_prob)); grid<-seq(0,1,length.out=201); tpr<-sapply(folds,function(a) approx(a$FPR,a$TPR,xout=grid,ties=max,rule=2)$y); avg<-data.frame(FPR=grid,TPR=rowMeans(tpr)); save_table(avg,"mean_ROC.csv")
save_plot("ROC",function(){plot(r,type="l",xlim=c(0,1),ylim=c(0,1)); lines(avg,col="blue"); abline(0,1,lty=2)})
o<-order(p,decreasing=TRUE); i<-c(which(diff(p[o])!=0),length(p)); tp<-cumsum(y[o])[i]; pr<-data.frame(recall=c(0,tp/sum(y)),precision=c(1,tp/i)); save_table(pr,"pooled_PR.csv"); save_plot("PR",function(){plot(pr,type="l",ylim=c(0,1)); abline(h=mean(y),lty=2)})

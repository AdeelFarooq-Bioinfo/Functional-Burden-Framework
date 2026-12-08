args <- commandArgs(trailingOnly=TRUE)
d <- read.csv(if(length(args)>0) args[1] else "example.csv")
out <- if(length(args)>1) args[2] else "results"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(c("model","AUROC","AP","F1") %in% names(d)))
a <- aggregate(cbind(AUROC,AP,F1)~model,d,mean)
write.csv(a,file.path(out,"model_summary.csv"),row.names=FALSE)
draw <- function() {par(mar=c(8,4,2,1)); barplot(t(as.matrix(a[,-1])),beside=TRUE,names.arg=a$model,las=2,ylim=c(0,1),col=c("#328d88","#6488bd","#dca44d"),ylab="Score",legend.text=names(a)[-1],args.legend=list(x="topright",cex=.8))}
pdf(file.path(out,"performance.pdf"),width=8,height=6); draw(); dev.off()
png(file.path(out,"performance.png"),width=8,height=6,units="in",res=600); draw(); dev.off()

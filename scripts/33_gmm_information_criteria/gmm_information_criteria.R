args <- commandArgs(trailingOnly=TRUE)
d <- read.csv(if(length(args)>0) args[1] else "example.csv")
out <- if(length(args)>1) args[2] else "results"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- d[order(d$K),]; stopifnot(all(c("K","AIC","BIC") %in% names(d)))
draw <- function() {matplot(d$K,d[,c("AIC","BIC")],type="b",pch=c(16,17),lty=1,col=c("#328d88","#6488bd"),xlab="Components (K)",ylab="Information criterion"); legend("topright",c("AIC","BIC"),col=c("#328d88","#6488bd"),pch=c(16,17),lty=1,bty="n")}
pdf(file.path(out,"gmm_information_criteria.pdf"),width=6.5,height=4.2); draw(); dev.off()
png(file.path(out,"gmm_information_criteria.png"),width=6.5,height=4.2,units="in",res=600); draw(); dev.off()

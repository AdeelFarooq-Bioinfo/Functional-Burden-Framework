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
save_plot("FBS_distribution", function() {hist(d$FBS, breaks=50, col="#328d88", main="", xlab="Functional Burden Score (FBS)"); abline(v=mean(d$FBS),lty=2,lwd=2)})
save_plot("FBS_vs_FI", function() plot(d$FI,d$FBS,pch=16,cex=.35,col=adjustcolor("#328d88",.25),xlab="Fragmentation index (contigs/Mb)",ylab="FBS"))

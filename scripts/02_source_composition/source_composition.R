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
t <- as.data.frame(table(d$isolation_source, d$species))
names(t) <- c("source", "species", "n")
save_table(t, "source_species_counts.csv")
m <- xtabs(n ~ species + source, t)
save_plot("source_composition", function() {par(mar=c(10,4,2,1)); barplot(prop.table(m,2), col=c("#328d88","#dca44d","#6488bd"), las=2, ylab="Proportion", legend.text=rownames(m), args.legend=list(x="topright",cex=.65))}, 10,6)

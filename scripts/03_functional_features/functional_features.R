args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
modules <- list(R=c("Beta-lactam","Tetracycline","Aminoglycoside","Sulfonamide","Phenicol","ARG_others"),V=c("vf_iron_acquisition","vf_adhesion","vf_invasion_intracellular","vf_toxins","vf_capsule_lps","vf_others"),S=c("Metal_detox","Heat_shock","Oxidative_stress","Acid_stress","Osmotic_stress","Stress_others"))
if (length(args) >= 3) {mapping <- read.csv(args[3]); stopifnot(all(c("domain","category") %in% names(mapping)), !anyDuplicated(mapping$category), setequal(unique(mapping$domain), c("R","V","S"))); modules <- split(mapping$category,mapping$domain)}
stopifnot(!anyDuplicated(d$genome_id), all(d$Length_bp > 0))
for (m in names(modules)) {
  x <- as.matrix(d[, modules[[m]], drop=FALSE]); stopifnot(all(is.finite(x)), all(x >= 0), all(x == floor(x)))
  total <- rowSums(x); p <- x / pmax(total,1); p[p == 0] <- 1
  d[[paste0(m,"_total")]] <- total
  d[[paste0(m,"_richness")]] <- rowSums(x > 0)
  d[[paste0(m,"_shannon")]] <- -rowSums(p * log(p))
  d[[paste0(m,"_density_per_Mb")]] <- total / (d$Length_bp / 1e6)
  d[[paste0(m,"_richness_per_Mb")]] <- rowSums(x > 0) / (d$Length_bp / 1e6)
}
d$FI <- d$Contigs / (d$Length_bp / 1e6)
d$log_Length <- log(d$Length_bp)
save_table(d,"features.csv")

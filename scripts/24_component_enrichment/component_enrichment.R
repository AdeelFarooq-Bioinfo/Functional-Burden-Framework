args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
t<-table(d$component,d$isolation_source); fit<-chisq.test(t,correct=FALSE); r<-as.data.frame(as.table(fit$stdres)); names(r)<-c("component","source","standardized_residual"); r$p_raw<-2*pnorm(-abs(r$standardized_residual)); r$p_bonferroni<-p.adjust(r$p_raw,"bonferroni"); save_table(r,"component_source_enrichment.csv"); save_table(data.frame(chi_square=unname(fit$statistic),df=unname(fit$parameter),p=fit$p.value),"global_chisquare.csv"); save_table(as.data.frame(t),"contingency.csv")

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1) args[1] else "example.csv"
out <- if (length(args) >= 2) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, check.names = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
stopifnot(requireNamespace("rcompanion",quietly=TRUE),requireNamespace("FSA",quietly=TRUE))
d$isolation_source<-factor(d$isolation_source); fit<-kruskal.test(FBS~isolation_source,d); save_table(data.frame(H=unname(fit$statistic),df=unname(fit$parameter),p=fit$p.value),"kruskal.csv"); save_table(FSA::dunnTest(FBS~isolation_source,data=d,method="bh")$res,"dunn.csv")
lev<-levels(d$isolation_source); pairs<-combn(lev,2,simplify=FALSE); rows<-lapply(pairs,function(p){sub<-droplevels(d[d$isolation_source %in% p,]); sub$isolation_source<-factor(sub$isolation_source,levels=p); v<-rcompanion::cliffDelta(FBS~isolation_source,data=sub); data.frame(group1=p[1],group2=p[2],as.data.frame(v))}); save_table(do.call(rbind,rows),"cliff_delta.csv")

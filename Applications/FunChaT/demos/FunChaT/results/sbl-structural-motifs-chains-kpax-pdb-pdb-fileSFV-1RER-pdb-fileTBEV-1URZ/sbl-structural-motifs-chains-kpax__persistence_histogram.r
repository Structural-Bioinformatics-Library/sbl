pdf("./sbl-structural-motifs-chains-kpax__persistence_histogram.pdf")
d = read.table("./sbl-structural-motifs-chains-kpax__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

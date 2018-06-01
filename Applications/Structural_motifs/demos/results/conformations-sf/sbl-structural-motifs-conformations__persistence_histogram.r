pdf("results/conformations-sf/sbl-structural-motifs-conformations__persistence_histogram.pdf")
d = read.table("results/conformations-sf/sbl-structural-motifs-conformations__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

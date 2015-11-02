pdf("results/sbl-transition-graph-builder-from-sampled-energy-landscape-euclid__persistence_histogram.pdf")
d = read.table("results/sbl-transition-graph-builder-from-sampled-energy-landscape-euclid__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

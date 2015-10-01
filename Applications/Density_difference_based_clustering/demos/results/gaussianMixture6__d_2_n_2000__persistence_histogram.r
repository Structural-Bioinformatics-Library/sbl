pdf("results/gaussianMixture6__d_2_n_2000__persistence_histogram.pdf")
d = read.table("results/gaussianMixture6__d_2_n_2000__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

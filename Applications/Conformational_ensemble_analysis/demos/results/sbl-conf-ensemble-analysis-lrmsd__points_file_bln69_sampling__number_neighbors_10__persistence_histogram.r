pdf("results/sbl-conf-ensemble-analysis-lrmsd__points_file_bln69_sampling__number_neighbors_10__persistence_histogram.pdf")
d = read.table("results/sbl-conf-ensemble-analysis-lrmsd__points_file_bln69_sampling__number_neighbors_10__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

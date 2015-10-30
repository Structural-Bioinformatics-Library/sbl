pdf("results/sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd__points_file_bln69_sampling__f_bln69_sampling_energies__number_neighbors_20__persistence_histogram.pdf")
d = read.table("results/sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd__points_file_bln69_sampling__f_bln69_sampling_energies__number_neighbors_20__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

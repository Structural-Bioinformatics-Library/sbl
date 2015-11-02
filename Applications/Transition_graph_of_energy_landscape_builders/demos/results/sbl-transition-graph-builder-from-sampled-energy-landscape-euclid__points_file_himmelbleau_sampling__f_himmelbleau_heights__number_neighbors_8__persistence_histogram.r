pdf("results/sbl-transition-graph-builder-from-sampled-energy-landscape-euclid__points_file_himmelbleau_sampling__f_himmelbleau_heights__number_neighbors_8__persistence_histogram.pdf")
d = read.table("results/sbl-transition-graph-builder-from-sampled-energy-landscape-euclid__points_file_himmelbleau_sampling__f_himmelbleau_heights__number_neighbors_8__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

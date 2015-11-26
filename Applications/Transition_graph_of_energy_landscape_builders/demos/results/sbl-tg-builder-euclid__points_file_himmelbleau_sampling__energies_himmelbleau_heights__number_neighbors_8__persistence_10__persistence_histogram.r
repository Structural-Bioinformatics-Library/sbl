pdf("results/sbl-tg-builder-euclid__points_file_himmelbleau_sampling__energies_himmelbleau_heights__number_neighbors_8__persistence_10__persistence_histogram.pdf")
d = read.table("results/sbl-tg-builder-euclid__points_file_himmelbleau_sampling__energies_himmelbleau_heights__number_neighbors_8__persistence_10__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

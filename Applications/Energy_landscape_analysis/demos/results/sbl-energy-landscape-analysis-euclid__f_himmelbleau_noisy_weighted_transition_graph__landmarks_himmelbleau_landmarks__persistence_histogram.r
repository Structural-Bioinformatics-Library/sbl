pdf("results/sbl-energy-landscape-analysis-euclid__f_himmelbleau_noisy_weighted_transition_graph__landmarks_himmelbleau_landmarks__persistence_histogram.pdf")
d = read.table("results/sbl-energy-landscape-analysis-euclid__f_himmelbleau_noisy_weighted_transition_graph__landmarks_himmelbleau_landmarks__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

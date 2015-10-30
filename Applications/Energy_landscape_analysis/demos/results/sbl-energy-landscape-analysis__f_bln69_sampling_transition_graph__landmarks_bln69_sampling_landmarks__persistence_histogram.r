pdf("results/sbl-energy-landscape-analysis__f_bln69_sampling_transition_graph__landmarks_bln69_sampling_landmarks__persistence_histogram.pdf")
d = read.table("results/sbl-energy-landscape-analysis__f_bln69_sampling_transition_graph__landmarks_bln69_sampling_landmarks__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

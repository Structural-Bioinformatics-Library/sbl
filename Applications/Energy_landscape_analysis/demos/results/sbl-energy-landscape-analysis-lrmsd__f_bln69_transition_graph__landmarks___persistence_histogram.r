pdf("results/sbl-energy-landscape-analysis-lrmsd__f_bln69_transition_graph__landmarks___persistence_histogram.pdf")
d = read.table("results/sbl-energy-landscape-analysis-lrmsd__f_bln69_transition_graph__landmarks___persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

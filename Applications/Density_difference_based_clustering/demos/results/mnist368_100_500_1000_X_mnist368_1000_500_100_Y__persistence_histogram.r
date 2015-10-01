pdf("results/mnist368_100_500_1000_X_mnist368_1000_500_100_Y__persistence_histogram.pdf")
d = read.table("results/mnist368_100_500_1000_X_mnist368_1000_500_100_Y__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

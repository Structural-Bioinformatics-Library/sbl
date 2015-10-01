pdf("results/mnist368__persistence_histogram.pdf")
d = read.table("results/mnist368__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

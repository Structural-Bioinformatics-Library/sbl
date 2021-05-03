pdf("results/sbl-ela-lrmsd__bln69__persistence_histogram.pdf")
d = read.table("results/sbl-ela-lrmsd__bln69__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

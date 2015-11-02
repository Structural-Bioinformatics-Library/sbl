pdf("results/sbl-tg-builder-lrmsd_bln69_sampling__persistence_histogram.pdf")
d = read.table("results/sbl-tg-builder-lrmsd_bln69_sampling__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

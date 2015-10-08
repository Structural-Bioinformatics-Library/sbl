pdf("results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__persistence_histogram.pdf")
d = read.table("results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__persistence_histogram.txt",col.name=c("col1"))
hist(d$col1, main = "Persistences Histogram", xlab = "Persistence")

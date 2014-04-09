# Output from Alix's soft
# The files contain the gains when switching from a model of order k to a model of order k + l
# run with: R --vanilla < ../R/stats_for_sequence_models.R > /dev/null


# get the <n.best> highest gains
n.best.preferred <- 5
n.best <- n.best.preferred

sink("Rstats.txt") # all ouptuts go to this file


# Code length stats
############################################################################################
cat("Code length stats:", sep="\n")
cat("#############################", sep="\n")

# get files
flist = list.files(pattern="Code_length_data_[0-9]*.txt$")
# keep data from all files
cl.all.data <- data.frame()

for (fname in flist){
    cat(fname, sep="\n")
    d <- read.table(fname, colClasses=c("character", "numeric", "integer")); # get data
    cl.all.data <- rbind(cl.all.data, d) # append to all data

    pdf(paste(fname, "pdf", sep=".")) # new file name
    hist(d$V2, probability=T, main=paste(fname), xlab="Code length"); # plot
    tryCatch({
        lines(density(d$V2), col="red")
    }, error=function(e){print(e)})		     
    dummy <- dev.off() # end writing to file

    n <- length(d$V2)
    if (n < n.best){
       n.best <- n
    } else {
        n.best <- n.best.preferred	
    }
    cat(paste(n.best, "Lowest code lengths:"), sep="\n")
    print(d[with(d, order(V2))[1:n.best], ]) # <n.best> lowest code lengths
    cat("\n")
    n.best <- n.best.preferred
}

# Stats for all the data
cat("Code_length_data_all", sep="\n")
n <- length(cl.all.data$V2)
if (n < n.best){
   n.best <- n
} else {
   n.best <- n.best.preferred	
}
cat(paste(n.best, "Lowest code lengths:"), sep="\n")
print(cl.all.data[with(cl.all.data, order(V2))[1:n.best], ]) # <n.best> lowest code lengths
cat("\n")
n.best <- n.best.preferred

pdf("Code_length_data_all.pdf") # new file name
hist(cl.all.data$V2, probability=T, main="Code_length_data_all", xlab="Code length")
lines(density(cl.all.data$V2), col="blue")
dummy <- dev.off()


# correlations:
m <- max(cl.all.data$V3)
clmin <- numeric(m+1) # min code length for each order
clnp <- numeric(m+1) # ninth percentile length for each order 
clavg <- numeric(m+1) # average code length for each order 
order <- numeric(m+1)
for (i in 0:m){
    clmin[i+1] <- min(cl.all.data[cl.all.data$V3 == i, 2])
    clnp[i+1] <- quantile(cl.all.data[cl.all.data$V3 == i, 2], 0.9)
    clavg[i+1] <- mean(cl.all.data[cl.all.data$V3 == i, 2])	
    order[i+1] <- i
}
pdf("Code_length_data_all_scatter.pdf")
plot(order, clmin, pch=20, xlab="Order", ylab="Minimum code length")
plot(order, clnp, pch=20, xlab="Order", ylab="9th percentile code length")
plot(order, clavg, pch=20, xlab="Order", ylab="Average code length")
plot(cl.all.data$V3, cl.all.data$V2, pch='.', xlab="Order", ylab="Code length")
dummy <- dev.off()

cat("Correlations:", sep="\n")
cat("order vs maximum code length (spearman + pearson)", sep="\n")
cat(cor(order, clmin, method="spearman"), sep="\n")
cat(cor(order, clmin, method="pearson"), sep="\n")
cat("order vs 9th percentile code length (spearman + pearson)", sep="\n")
cat(cor(order, clnp, method="spearman"), sep="\n")
cat(cor(order, clnp, method="pearson"), sep="\n")
cat("order vs average code length (spearman + pearson)", sep="\n")
cat(cor(order, clavg, method="spearman"), sep="\n")
cat(cor(order, clavg, method="pearson"), sep="\n")
cat("order vs code length (spearman + pearson)", sep="\n")
cat(cor(cl.all.data$V3, cl.all.data$V2, method="spearman"), sep="\n")
cat(cor(cl.all.data$V3, cl.all.data$V2, method="pearson"), sep="\n")

cat("\n")
rm(d, n, cl.all.data, dummy, m, clmin, clavg, order)




# Gain stats
############################################################################################
cat("Gain stats:", sep="\n")
cat("#############################", sep="\n")

# get files
flist = list.files(pattern="Gain_data_[0-9]*.txt$")
# keep data from all files
g.all.data <- data.frame()

for (fname in flist){
    cat(fname, sep="\n")
    d <- read.table(fname, colClasses=c("character", "numeric", "integer", "integer")); # get data
    g.all.data <- rbind(g.all.data, d) # append to all data

    pdf(paste(fname, "pdf", sep=".")) # new file name
    hist(d$V2, probability=T, main=paste(fname), xlab="Gain"); # plot
     tryCatch({
        lines(density(d$V2), col="red")	
    }, error=function(e){print(e)})
    hist(d[d$V3 == 1, 2], probability=T, main=paste(fname, "neighbours only"), xlab="Gain"); # plot
    tryCatch({
        lines(density(d[d$V3 == 1, 2]), col="red")
    }, error=function(e){print(e)})
    dummy <- dev.off() # end writing to file

    n <- length(d$V2)
    if (n < n.best){
       n.best <- n
    } else {
        n.best <- n.best.preferred	
    }
    cat(paste(n.best, "Highest gains:"), sep="\n")
    print(d[with(d, order(V2))[n:(n - n.best + 1)], ]) # <n.best> highest gains
    cat("\n")
    n.best <- n.best.preferred
}
# Stats for all the data
cat("Gain_data_all", sep="\n")
n <- length(g.all.data$V2)
if (n < n.best){
   n.best <- n
} else {
   n.best <- n.best.preferred	
}
cat(paste(n.best, "Highest gains:"), sep="\n")
print(g.all.data[with(g.all.data, order(V2))[n:(n - n.best + 1)], ]) # <n.best> highest gains
cat("\n")
n.best <- n.best.preferred

pdf("Gain_data_all.pdf") # new file name
hist(g.all.data$V2, probability=T,  main="Gain_data_all", xlab="Gain")
lines(density(g.all.data$V2), col="blue")
hist(g.all.data[g.all.data$V3 == 1, 2], probability=T, main="Gain_data_all neighbours only", xlab="Gain")
lines(density(g.all.data[g.all.data$V3 == 1, 2]), col="blue")
dummy <- dev.off()


# correlations:
m <- max(g.all.data$V4)
gmax <- numeric(m+1) # max gain for each order
gnp <- numeric(m+1) # 9th percentile gain for each order 
gavg <- numeric(m+1) # average gain for each order 
order <- numeric(m+1)
for (i in 0:m){
    gmax[i+1] <- max(g.all.data[g.all.data$V4 == i, 2])
    gnp[i+1] <- quantile(g.all.data[g.all.data$V4 == i, 2], 0.9)
    gavg[i+1] <- mean(g.all.data[g.all.data$V4 == i, 2])
    order[i+1] <- i
}
pdf("Gain_data_all_scatter.pdf")
plot(order, gmax, pch=20, xlab="Order of starting model", ylab="Maximum gain")
plot(order, gnp, pch=20, xlab="Order of starting model", ylab="9th percentile gain")
plot(order, gavg, pch=20, xlab="Order of starting model", ylab="Average gain")
plot(g.all.data$V4, g.all.data$V2, pch='.', xlab="Order of starting model", ylab="Gain")
dummy <- dev.off()

cat("Correlations:", sep="\n")
cat("order vs maximum gain (spearman + pearson)", sep="\n")
cat(cor(order, gmax, method="spearman"), sep="\n")
cat(cor(order, gmax, method="pearson"), sep="\n")
cat("order vs 9th percentile gain (spearman + pearson)", sep="\n")
cat(cor(order, gnp, method="spearman"), sep="\n")
cat(cor(order, gnp, method="pearson"), sep="\n")
cat("order vs average gain (spearman + pearson)", sep="\n")
cat(cor(order, gavg, method="spearman"), sep="\n")
cat(cor(order, gavg, method="pearson"), sep="\n")
cat("order vs gain (spearman + pearson)", sep="\n")
cat(cor(g.all.data$V4, g.all.data$V2, method="spearman"), sep="\n")
cat(cor(g.all.data$V4, g.all.data$V2, method="pearson"), sep="\n")




if(FALSE){ # commented out
m <- max(g.all.data)
gmax <- numeric(m+1) # max gain for each order
gavg <- numeric(m+1) # average gain for each order 
order <- numeric(m+1)
for (i in 0:m){
    gmax[i+1] <- max(d[d$V3 == i, 2])
    gavg[i+1] <- mean(d[d$V3 == i, 2])
    order[i+1] <- i
}

pdf("Gain_data_total_scatter.pdf")
plot(order, gmax, pch=20, xlab="Order of starting model", ylab="Maximum gain")
plot(order, gavg, pch=20, xlab="Order of starting model", ylab="Average gain")
plot(d$V3, d$V2, pch='.', xlab="Order of starting model", ylab="Gain")
dummy <- dev.off()

cat("Correlations:", sep="\n")
cat("order vs maximum gain (spearman + pearson)", sep="\n")
cat(cor(order, gmax, method="spearman"), sep="\n")
cat(cor(order, gmax, method="pearson"), sep="\n")
cat("order vs average gain (spearman + pearson)", sep="\n")
cat(cor(order, gavg, method="spearman"), sep="\n")
cat(cor(order, gavg, method="pearson"), sep="\n")
cat("order vs gain (spearman + pearson)", sep="\n")
cat(cor(d$V3, d$V2, method="spearman"), sep="\n")
cat(cor(d$V3, d$V2, method="pearson"), sep="\n")

cl.all.data <- do.call("rbind", lapply( list.files(pattern="Code_length_data_[0-9]*.txt$"),  read.table, colClasses=c("character", "numeric")))

g.all.data <- do.call("rbind", lapply( list.files(pattern="Gain_data_[0-9]*.txt$"),  read.table, colClasses=c("character", "numeric")))

}
sink()




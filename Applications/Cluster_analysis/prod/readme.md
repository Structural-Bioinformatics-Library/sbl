
# prepare one dataset
sbl-cluster-dataset-prepare.py --dataset iris

# run kmeans with 10 repeats
sbl-cluster-engines.py -f datasets/iris-4D.txt --kspec 3 10 10 -R 10 --mode run

# inspect the results
sbl-cluster-engines.py -d datasets/results-iris-4D--repeats10 --mode stats

# pick one clustering
datasets/results-iris-4D--repeats10/iris-4D-k4-rep7__clusters.txt

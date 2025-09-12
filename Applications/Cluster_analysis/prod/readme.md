


branch: exp/ksubspace
package: sbl/Applications/Cluster_analysis
directory: prod

# prepare one dataset
sbl-cluster-dataset-prepare.py --dataset iris

# run kmeans with 10 repeats
sbl-cluster-engines.py -f datasets/iris-4D.txt --kspec 3 10 10 -R 10 --mode run

# inspect the results
sbl-cluster-engines.py -d datasets/results-iris-4D--repeats10 --mode stats

# pick one clustering
datasets/results-iris-4D--repeats10/iris-4D-k4-rep7__clusters.txt

# analyze the entire point cloud

cd Applications/Cluster_analysis/prod
$SBL_DIR/Applications/Cluster_analysis/scripts/sbl-cluster-analysis.py -f datasets/iris-4D.txt --no-par
nb: pdb.set_trace()

cd datasets/results--var0dot9-mu0dot3-eta0dot9
pdflatex report

# analyze one cluster

* grab a label in iris-4D-k4-rep7__clusters.txt
* collect the corresponding coordinates in the corresponding txt file

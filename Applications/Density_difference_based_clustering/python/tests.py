

from SBL import SBL_pytools as sblpyt

# step 1
#i################################################################################
sbl-ddbc-step-1-discrepancy.py -f data/ellipse_w_2_h_10_n_1000__X.dat  -g data/ellipse_w_2_h_10_n_1000__Y.dat  --theta0 0.5  --kofn-power  0.66 -B 1 --directory resultsn



\li ../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.pointd: points text file : a list of discrepancy, one per point.
\li ../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.vertices: text file : classification of points ???
\li ../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.heightDiv: weights text file : a list of discrepancy, one per point.


# Opt step
#i################################################################################
sbl-ddbc-disc-based-colored-embedding.py -f resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y

sbl-ddbc-disc-based-colored-embedding.py -f tmp-results-step1/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y


../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.2Dpoints: points text file : a list of 2D points from the input points.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__pops.png: populations image :  2D representation of the populations.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__discrepancy.png: dDiscrepancy image : 2D representation of the discrepancy of the points.


# step 2
#i################################################################################
sbl-ddbc-step-2-clustering.py -p resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.pointd -w resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.heightDiv -n 6 -P --rho 0.1 --deltamax 0.1 -d resultsn -o ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y -v


../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__persistence_diagram.pdf : persistence Diagram as PDF file : image of the persistence diagram.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__disconnectivity_forest.eps : disconnectivity Forest as EPS file : image of the disconnectivity forest.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__sublevelsets_connected_components.xml: clusters as XML file : clusters of points.


../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__nng.xml :  NNG as XML file : nearest Neighbors Graph.


# step 3: adding up the discrepancies on a per sample basis in a cluster
#i################################################################################
sbl-ddbc-step-3-cluster-plots.py -f resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.vertices -c resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__sublevelsets_connected_components.xml -p resultsn/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y.2Dpoints -v


../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__clusters_deltamax-0.1.png:  Clustering image </a></td> <td> 2D representation of the clusters.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__barplot.png"> Barplots image: barplot representation of the clustering.
../demos/results/ellipse_w_2_h_10_n_1000__X_ellipse_w_2_h_10_n_1000__Y__discrepancy_cumulative_distribution.png: discrepancy Cumulative Distribution image : curve representing the discrepancy cumulative distribution function.

 ls *step3*png

from SESC_clustering import SESC_clustering
from SESC import SESC
import numpy as np

"""
For each cluster ie set of points, computes a sequence of BIC values as a function of the dimension.
"""

class BIC_analysis:
    def __init__(self,clustering):
        self.clustering = clustering

    def BIC_analysis(self):
        bic_list = []

        for i in range(len(self.clustering.get_clusters())):
            start, end = self.clustering._get_interval(i)
            bic_list_single_cluster = []
            print(f"dimensions : {self.clustering.get_dim()}")
            olddim = self.clustering._clusters[i].get_dim()

            for newdim in range(1, self.clustering._data.shape[1]+1):
                # test cluster with newdim
                center_ = self.clustering._clusters[i].get_center()
                if olddim >= newdim:
                    dir_ = self.clustering._clusters[i].get_dir()[:newdim]
                else:
                    ident = np.identity(self.clustering._data.shape[1])
                    dir_ = [ident[k,:] for k in range(newdim)]

                sqradius_ = self.clustering._clusters[i].get_sqradius()
                mu_ = self.clustering._clusters[i].get_mu()
                eta_ = self.clustering._clusters[i].get_eta()
                epsilon_ = self.clustering._clusters[i].get_epsilon()
                testCluster = SESC(center_, dir_, sqradius_, self.clustering._mode, mu_, eta_, epsilon_)
                # fit
                istart, istop = self.clustering._get_interval(i)
                if istart >= istop - 1:
                    raise(ValueError("There are empty or single point clusters. Unable to fit."))
                testCluster.fit(self.clustering._data, istart, istop)
                # BIC
                bic_list_single_cluster.append(testCluster.BIC(self.clustering._data, istart, istop))

            bic_list.append(bic_list_single_cluster)
        return bic_list

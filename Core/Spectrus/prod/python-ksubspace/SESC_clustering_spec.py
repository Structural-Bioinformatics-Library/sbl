import os
import re
import pdb
import sklearn.datasets
import sys
import numpy as np

# Clustering specification
#i################################################################################
class SESC_clustering_spec:
    def __init__(self, options):
        if options.ifname:
            self.set_dataset(options.ifname)

        if not options.k_values:
            sys.exit("Provide values of k")
        else:
            self.m_kvalues = options.k_values
            self.m_k = None

        if not options.opt_mode:
            sys.exit("Provide optimization mode")
        else:
            self.m_opt_mode = options.opt_mode

        if options.plot_indices:
            self.m_plot_indices = self.options.plot_indices
        else:
            self.m_plot_indices = [0, 1, 2]

       # repeat index: not set by default
        self.m_r = 0

    def set_dataset(self, ifname):
        self.m_ifname = ifname

        path = os.path.split(self.m_ifname)[0]
        fname = os.path.split(self.m_ifname)[1]
        # make sure directory exists
        self.m_ofname = fname.rsplit( ".", 1 )[ 0 ]
        self.m_odname = "result-%s" %  re.sub("\.w{3}", "", self.m_ofname)
        self.m_odname = re.sub("\.", "dot", self.m_odname) # in case num values such as 0.2 present

        if not os.path.exists(self.m_odname):
            os.makedirs(self.m_odname) # recursive creation

        self.load_data()


    def set_k(self, k):
        self.m_k = k

    def set_repeat_index(self, r):
        self.m_r = r

    def load_data(self):
        # load data
        if not os.path.isfile(self.m_ifname) and not self.m_ifname in {"iris", "diabetes", "digits", "linnerud", "wine", "breast_cancer"}:
            sys.exit("Input file does not exist")
        # if not self.m_kvalues:
        #     sys.exit("Provide the list of values ok k")

        if os.path.exists(self.m_ifname):
            self.m_data = np.loadtxt(self.m_ifname)

       # (n,d)=(20,3)
        elif self.m_ifname == "linnerud":
            self.m_data = sklearn.datasets.load_linnerud()["data"]
        # (n,d)=(150,4)
        elif self.m_ifname == "iris":
            self.m_data = sklearn.datasets.load_iris()["data"]
        # (n,d)=(442,10)
        elif self.m_ifname == "diabetes":
            self.m_data = sklearn.datasets.load_diabetes()["data"]
      # (n,d)=(178,13)
        elif self.m_ifname == "wine":
            self.m_data = sklearn.datasets.load_wine()["data"]
        # (n,d)=(569,30)
        elif self.m_ifname == "breast_cancer":
            self.m_data = sklearn.datasets.load_breast_cancer()["data"]
        # (n,d)=(1797,64)
        elif self.m_ifname == "digits":
            self.m_data = sklearn.datasets.load_digits()["data"]
        else:
            sys.exit("Provide a valid data set")
        (nn,dd) = np.shape(self.m_data)
        print( ("Dataset shape: %sx%s:" % (nn,dd)) )

    def get_ofname_prefix(self):
       return "%s-mode%s-k%s--repeat%s" % (self.m_ofname, self.m_opt_mode, self.m_k, self.m_r)

    def get_odfname_prefix(self):
        return self.m_odname + "/" + self.get_ofname_prefix()

    def get_odfname_individual_cluster_BIC(self, i):
        return "%s-clusterid%d-bic.png" % (self.get_odfname_prefix(), i)

    def get_odfname_individual_cluster_pca_plot(self, i):
        return "%s-clusterid%d-pca-plot.png" % (self.get_odfname_prefix(), i)

    def get_odname(self):
        return self.m_odname

import numpy as np
import pdb
import matplotlib.pyplot as plt
import sys
from collections import defaultdict


"""
class PD_stats: persistence diagram stats
class Persistence_diagram_mini: minimalistic PD
"""
#i################################################################################

class PD_stats:
    s_stats_header = "cp_fraction,mean_pers, pers_entropy\n"
    def __init__(self, cp_fraction, mean_pers, pers_entropy):
        self.m_fpcp = cp_fraction
        self.m_persE = mean_pers
        self.m_persH = pers_entropy

    def pretty_print(self):
        line = "%.4f,%.4f,%.4f" % (self.m_fpcp, self.m_persE, self.m_persH)
        return line

    def get_three_values(self):
        return [self.m_fpcp, self.m_persE, self.m_persH]
    def get_three_values_str(self):
        return [str(round(self.m_fpcp, 4)), str(round(self.m_persE,4)), str(round(self.m_persH,4))]

class Persistence_diagram_mini:
    def __init__(self, uf_size):
        self.m_uf_size = uf_size # num of nodes in UF
        self.m_points = []
        self.m_stats = None

    def append(self, b, d):
        self.m_points.append( (b,d) )

    def get_points(self):
        return self.m_points

    def entropy(self, ofpath=None, verbose=None):
        values = np.array([p[1]-p[0] for p in self.m_points])
        rounded = np.round(values).astype(int)
        unique_values, counts = np.unique(rounded, return_counts=True)
        proba = counts / counts.sum()

        nuv = unique_values.shape[0] # num unique values
        num_cp = np.sum(counts)
        num_cp_pos = np.sum(counts[1:])
        assert(num_cp+1 == self.m_uf_size) # global minimum missing

        E = 0
        H = 0
        for i in range(0, nuv):
            E += unique_values[i] * proba[i]
            H += -proba[i] * np.log( proba[i] )
        H /= np.log(100) # normalized entropy ... since at most 100 values

        self.m_stats = PD_stats(num_cp_pos/self.m_uf_size, E, H)
        if 0: # verbose:
            print("Hsum fraction_pcp E persH/ln(100):", num_cp_pos/self.m_uf_size, E, H)

        # histogram
        if ofpath is not None:
            plt.bar(unique_values, counts, width=0.8, edgecolor='black', alpha=0.7)
            plt.xlabel('Values')
            plt.ylabel('Counts')
            plt.title('Persistence / frequencies')
            plt.savefig(ofpath)
            print("Dumped ",ofpath)
            plt.close()

        return self.m_stats


    #def plot_PD(self, PD, title, filetag):
    @staticmethod
    def plot_PD(PD, title, ofpath, dump=True, view=False):
        xx = PD[:,0]; yy = PD[:,1]
        pp = yy-xx # persistence: death - birth
        pers_max = max(pp) / 2.

        def large_values_p(x):
            return x>pers_max

        red  = np.where(large_values_p(pp))[0]
        blue =  np.setdiff1d(np.arange(len(xx)), red)

        plt.scatter(xx,yy)
        # to plot points with a large  persistence  value
        # plt.scatter(xx[red], yy[red],color='red')
        plt.title(title)

        #ofname = "%s-UFpd--%s.png" % (self.m_pdb_fname, filetag)
        #ofpath = "%s/%s" % (self.m_odir, ofname)

        #if self.m_imode.m_dump_per_model:
        if dump:
            plt.savefig(ofpath)
            print("Dumped ",ofpath)
        #if self.m_imode.m_view:
        if view:
            plt.show()
        plt.close()
        # self.m_figs_infos.append( (ofname, title) )


"""
Class Union_find_data_structure using  indices in 0..n-1.
Each item can be associated by a 'birth' value, which is used to define the persistence of CCs.
"""
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{Union_find, SBL::Union_find::Union_find_DS ,
##  Long: Union-find data structure
##  Short: Union-find data structure
##
## }
#i################################################################################


class Union_find_DS:
    def __init__(self, n):
        self.m_n = n
        self.m_exists = [0]*n

        # Initialize n elements where each element is its own parent -- slot i points onto i
        self.m_parent = list(range(n))

        # Rank is used to keep track of tree depth for balancing: ranks set to 0
        self.m_rank = [0] * n

        # activated when birth/death dates are passed
        self.m_with_PD = False
        self.m_birth_dates = [0]*n

        self.m_PD = Persistence_diagram_mini(self.m_n)
        self.m_merged_size = []

    def get_capacity(self):
        return self.m_n
    def get_size(self):
        return sum(self.m_exists)

    def get_PD(self):
        return self.m_PD

    def get_merged_sizes(self):
        return self.m_merged_size
    def make_set(self, x, birth=None):
        if not (x>=0 and x<self.m_n):
            print("Exiting since ", x, self.m_n)
            assert(x>=0 and x<self.m_n)
        self.m_exists[x] = 1

        if birth is not None:
            self.m_with_PD = True
            self.m_birth_dates[x] = birth

    def get_birthdate(self, x):
        assert(x>=0 and x<self.m_n)
        return self.m_birth_dates[x]

    def exists(self, x):
        assert(x>=0 and x<self.m_n)
        return self.m_exists[x]

    def is_leader(self, x):
        assert(x>=0 and x<self.m_n)
        assert(self.m_exists[x])

        return self.m_parent[x] == x

    def find(self, x):
        """Find the root of the set that contains element x."""

        assert(x>=0 and x<self.m_n)
        assert(self.m_exists[x])

        if self.m_parent[x] != x:
            # Path compression: make x directly point to the root
            self.m_parent[x] = self.find(self.m_parent[x])
        return self.m_parent[x]

    def union(self, x, y, current_date=None):
        """Union the sets that contain x and y."""

        assert(x>=0 and x<self.m_n)
        assert(y>=0 and y<self.m_n)
        assert(self.m_exists[x])
        assert(self.m_exists[y])

        rootX = self.find(x)
        rootY = self.find(y)

        # same cc already
        if rootX == rootY:
            return

        # maintain persistence diagram PD
        # we need to find the lowest point in the cc of each points
        if current_date is not None:
            assert(self.m_with_PD)
            cc_x = self.get_cc_of(x); size_x=len(cc_x); cc_x_birth = self.get_cc_global_min(cc_x)
            cc_y = self.get_cc_of(y); size_y=len(cc_y); cc_y_birth = self.get_cc_global_min(cc_y)
            # the component dying is the one that was created most recently
            if cc_x_birth > cc_y_birth:
                self.m_PD.append( cc_x_birth, current_date )
                self.m_merged_size.append(size_x)
            else:
                self.m_PD.append( cc_y_birth, current_date )
                self.m_merged_size.append(size_y)

        # Union by rank: attach the smaller tree under the larger tree
        if self.m_rank[rootX] > self.m_rank[rootY]:
            self.m_parent[rootY] = rootX
        elif self.m_rank[rootX] < self.m_rank[rootY]:
            self.m_parent[rootX] = rootY
        else:
            # If ranks are equal, move rootY under rootX and increment rank of rootX
            self.m_parent[rootY] = rootX
            self.m_rank[rootX] += 1

    def connected(self, x, y):
        """Check if two elements are in the same set."""

        assert(x>=0 and x<self.m_n)
        assert(y>=0 and y<self.m_n)
        assert(self.m_exists[x])
        assert(self.m_exists[y])

        return self.find(x) == self.find(y)

    def leaders(self):
        leads = []
        for i in range(0, self.m_n):
            if self.m_exists[i]:
                self.find(i)
                if self.is_leader(i):
                    leads.append(i)
        return leads

    def num_ccs(self):
        return len(self.leaders())

    def get_cc_of(self, x):
        my_cc = [x]
        my_leader =  self.find(x)

        for i in range(0, self.m_n):
            if i != x:
                if self.exists(i):
                    if self.find(i) == my_leader:
                        my_cc.append(i)
        return my_cc

    def get_cc_global_min(self, cc):
        assert(self.m_with_PD)
        bdates = []
        for i in cc:
            assert(self.exists(i))
            bdates.append(self.m_birth_dates[i])
        return min(bdates)

    # was: get_ccs()
    def identify_ccs(self):
        ccs = defaultdict(list)
        leaders = self.leaders() # the list of nodes pointing to themselves
        for l  in leaders:
            ccs[l] = []

        # for existing nodes: find the leader
        for i in range(0, self.m_n):
            if self.exists(i):
                my_leader = self.find(i)
                ccs[my_leader].append(i)

        N = 0
        for p in list(ccs.items()):
            N += len(p[1])
        print("Total numbr of items in CCs is ",N)
        return ccs

    def identify_my_ccs(self, index):
        my_cc = self.find(index)
        cc = [my_cc]

        for i in range(0, self.m_n):
            if self.exists(i):
                my_leader = self.find(i)
                if my_leader == my_cc:
                    cc.append(i)
        return cc

"""
class Union_find_wrapper.
The function run_UF() processes the pairs, that is the (index, associated value).
The indices are the ids of the nodes of the graph processed.
The value, if not None is the birth date of that node and thus the persistence diagram.
"""
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{Union_find, SBL::Union_find::Union_find_wrapper ,
##  Long: wrapper for the Union-find data structure
##  Short: warpper for the Union-find data structure
##
## }
#i################################################################################


class Union_find_wrapper:
    def __init__(self, N, with_pvalue_per_cc=False):
        self.m_N = N
        self.m_uf_ds = Union_find_DS(self.m_N)

        self.m_num_ccs_seq = []
        self.m_cdf = None

        self.m_with_pvalue_per_cc = with_pvalue_per_cc
        self.m_index_pval = [] # list of pairs (index triggering merce of cc

    def get_max_num_ccs(self):
        return max(self.m_num_ccs_seq)

    def get_PD(self):
        return self.m_uf_ds.get_PD()

    def get_cdf(self):
        assert(self.m_cdf is not None)
        return self.m_cdf

    def get_num_ccs_seq(self):
        assert(len(self.m_num_ccs_seq) > 0)
        return self.m_num_ccs_seq

    def handle_pvalue_calculation_for_dying_cc(self, index, indices, values):
        # point will merge 2 ccs: record the one that will die
        cc_left = self.m_uf_ds.get_cc_of(index-1)
        birth_left = self.m_uf_ds.get_cc_global_min(cc_left)

        cc_right = self.m_uf_ds.get_cc_of(index+1)
        birth_right = self.m_uf_ds.get_cc_global_min(cc_right)

        # the most recent one dies
        dying_cc = set(cc_left if birth_left > birth_right else cc_right)
        dying_num  = len(dying_cc)

        if len(dying_cc)<10:
            return -1

        # we collect the indices in the cc
        indices_upto = []
        values_upto = []

        for i in range( indices.index(index) ):
            idx = indices[i]; val = values[i]
            if idx in dying_cc:
                indices_upto.append(idx)
                values_upto.append(val)
        assert(len(indices_upto) == len(dying_cc))
        min_idx = min(indices_upto); max_idx = max(indices_upto)
        assert(max_idx - min_idx+1 == len(indices_upto)) # since we have a connected sequence
        indices_upto = [idx-min_idx for idx in indices_upto]

        loc_uf_for_pval = Union_find_wrapper(dying_num)
        loc_uf_for_pval.run_UF( list(zip(indices_upto, values_upto)) )
        Ck_seq = loc_uf_for_pval.get_num_ccs_seq()
        print(Ck_seq)
        pval = AF_null_model.get_MC_pvalue_from_seq(Ck_seq, B=2000)
        print("pvalue is", pval, f"{pval:.2e}", " for #residues ",len(self.m_pLDDT_pairs_reindexed))

    # batch mode: we only record the num of cc upon processing all pairs
    def run_UF(self, indices_or_pairsIndexValue, batch_mode=False):

        # prepare the data
        indices = [-1]*len(indices_or_pairsIndexValue)
        values  = [None]*len(indices_or_pairsIndexValue)

        for i in range(len(indices_or_pairsIndexValue)):
            p = indices_or_pairsIndexValue[i]
            if len(p)==2:
                indices[i] = p[0]
                values[i]  = p[1]
            elif len(p)==1:
                indices[i] = p
                values[i] = None
            else:
                assert("I expect a value or a pair. Exiting")

        # process pairs
        for index,value in zip(indices,values):

            if self.m_with_pvalue_per_cc:
                if index>0 and self.m_uf_ds.exists(index-1) and index<self.m_N-1 and self.m_uf_ds.exists(index+1):
                    self.handle_pvalue_calculation_for_dying_cc(index, indices, values)

            self.m_uf_ds.make_set(index, value) # without PD : uf.make_set(index)

            # possibly connect to the left
            if index>0:
                if self.m_uf_ds.exists(index-1):
                    self.m_uf_ds.union(index, index-1, value)

            # possibly connect to the right
            if index<self.m_N-1:
                if self.m_uf_ds.exists(index+1):
                    self.m_uf_ds.union(index, index+1, value)

            # record every number of cc
            if batch_mode is False:
                self.m_num_ccs_seq.append(  self.m_uf_ds.num_ccs() )

        # record the num of cc upon finishing to process the batch
        if batch_mode is True:
            self.m_num_ccs_seq.append(  self.m_uf_ds.num_ccs() )


        # arity plot
        self.m_cdf = [i/self.m_N for i in range(0,self.m_N)] # we have introduced aa one at a time

    def plot_PD(self, ofpath, title, save, view):
        PD_pts = np.array(self.m_uf_ds.get_PD().get_points())
        Persistence_diagram_mini.plot_PD(PD_pts, title, ofpath, save, view)

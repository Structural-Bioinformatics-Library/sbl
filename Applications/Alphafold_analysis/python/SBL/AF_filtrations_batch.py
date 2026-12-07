import copy
import subprocess
import multiprocessing

from SBL.AF_filtrations import *

#i################################################################################
# Arity analysis for an entire directory
#i################################################################################

#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_parallel,
##  Long: class implementing the arity based operations for a directory in parallel mode
##  Short: class implementing the arity based operations for a directory in parallel mode
## }
#i################################################################################



class AF_filtrations_directory_static:
    @staticmethod
    def filtrations(params_run):
        afd = AF_filtrations_directory(params_run)
        afd.run_directory()

    @staticmethod
    def EMD_clustering(params_run, filtered_structures):
        afd = AF_filtrations_directory(params_run)
        afd.run_EMD_clustering(filtered_structures)

    @staticmethod
    def sample_arity_map(params_run):
        afd = AF_filtrations_directory(params_run)
        afd.run_sample_arity_map()



#i################################################################################
##\sbl_add_package_main_class{PDB_utilities, SBL::AF_filtrations::AF_filtrations_directory,
##  Long: class implementing the arity based operations for all files in a directory
##  Short: class implementing the arity based operations for all files in a directory
## }
#i################################################################################
class AF_filtrations_one_file:
    # Create one instance of AF_filtrations_analysis, and return the result
    @staticmethod
    def filtrations_one_file__pool(params_run):

        params_run.m_radii = [10]
        params_run.m_quantiles = [0.25, 0.75]
        params_run.m_B_factor_range=None
        params_run.m_pvalue_alpha=params_run.m_pvalue_alpha
        params_run.m_dump_per_model=None
        #params_run.set_params(radii, quantiles, B_factor_range, pval_alpha, dump_per_model)
        rf = AF_filtrations_analysis(params_run)
        try:
            return rf.run()
        except Exception as e:
            # name the offending file: tracebacks from pool workers do not tell which input failed
            raise RuntimeError(f"Failed on {params_run.get_ifpath()}: {type(e).__name__}: {e}") from e


class AF_filtrations_directory:
    def __init__(self, params_run):
        self.m_pr_one = params_run
        # short cuts
        self.m_options = params_run.m_options
        self.m_idpath = params_run.m_idpath


    # Main // function
    # #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    def _run(self, pdbs):
        # we need to specify the correct ifpath for each run
        # params_run_list = [copy.copy(self.m_pr_one) for p in pdbs] # does not work: constructor must be called
        params_run_list = []
        for i in range(0, len(pdbs)):
            ioi_tuple = self.m_pr_one.get_IOI_tuple_ifpath(pdbs[i])
            params_run_list.append( Params_run_AF(ioi_tuple, self.m_pr_one.m_options) )
        #self.m_pr_one = params_run_list[0]


        self.m_results = []
        if self.m_options.m_noparflag:
            for p in params_run_list:
                result = AF_filtrations_one_file.filtrations_one_file__pool(p)
                if result == False:
                    continue
                self.m_results.append(result)
        else:
            # Create a multiprocessing Pool but save 2 processors
            total_cpus = multiprocessing.cpu_count()
            pool = multiprocessing.Pool(total_cpus-2)
            with tqdm(total=len(pdbs)) as pbar:
                # Apply tasks to the pool with a callback to update the progress bar
                for result in pool.imap_unordered(AF_filtrations_one_file.filtrations_one_file__pool, params_run_list):
                    pbar.update(1)  # Update the progress bar as each task completes, skipped ones included
                    if result == False:
                        continue
                    self.m_results.append(result)
                    #print(sys.getsizeof(result))

    # def run_directory(self)
    # #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    def run_directory(self):
        print("Starting // calculation for ",self.m_idpath)

        # untar / gunzip if necessary and gather PDB files
        AF_toolbox.prepare_directory(self.m_idpath)
        pdbs = glob.glob(os.path.join(self.m_idpath, "*.pdb"))

        self._run(pdbs)

        self.dump_results_into_csv()
        self.process_results_arity()
        self.process_results_entropies()
        # self.process_results_UFcc_locmax()

    def dump_results_into_csv(self):
        ## output file: pLDDT entropy
        #ofpath = "%s/%s-afstats.csv"  % (self.m_odir, self.m_dname)
        ofpath = self.m_pr_one.get_ofpath("afstats.csv")

        fp = open(ofpath, "w")
        fp.write(self.m_results[0].pretty_print_header())
        for res in self.m_results:
            fp.write(res.pretty_print_values())
        fp.close()
        print("Dumped ",ofpath)

    def process_results_entropies(self):
        # entropies for all models in the directory
        # skip models with NaN stats (UF skipped, e.g. n > 2000): KDE does not accept NaN
        entropies = np.array([res.m_PDstats_pLDDT for res in self.m_results
                              if not np.any(np.isnan(res.m_PDstats_pLDDT.get_three_values()))])
        dat_cpf = np.array([round(e.m_fpcp,2) for e in entropies])
        dat_mpe  = np.array([round(e.m_persE,2) for e in entropies])
        dat_ent = np.array([round(e.m_persH,2) for e in entropies])

        dat_cpf_ent = np.array( [[round(e.m_fpcp,2), round(e.m_persH,2)] for e in entropies    ])
        dat_cpf_mpe = np.array( [[round(e.m_fpcp,2), round(e.m_persE,2)] for e in entropies    ])
        dat_mpe_ent = np.array( [[round(e.m_persE, 2), round(e.m_persH,2)] for e in entropies    ])

        # print("cp", dat_cpf); print("mp", dat_mp); print("en", dat_ent)
        #ofname = "%s-afstats-fcp-x-H-hmap.png" % self.m_dname
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        ofpath = self.m_pr_one.get_ofpath("afstats-fcp-x-H-hmap.png")

        SBL_plots.density_estimate_2D_heatmap(dat_cpf_ent, 0.05, "Fraction of positive critical points", "Persistence norm. entropy", "", ofpath, True, False, True)

        #ofname = "%s-afstats-cpf-x-mp-hmap.png" % self.m_dname
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        ofpath = self.m_pr_one.get_ofpath("afstats-cpf-x-mp-hmap.png")

        SBL_plots.density_estimate_2D_heatmap(dat_cpf_mpe, 0.05, "Fraction of positive critical points", "Mean. persistence", "", ofpath, True, False, True)

        #ofname = "%s-afstats-mp-x-ent-hmap.png" % self.m_dname
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        ofpath = self.m_pr_one.get_ofpath("afstats-mp-x-ent-hmap.png")
        SBL_plots.density_estimate_2D_heatmap(dat_mpe_ent, 0.05, "Mean persistence", "Persistence norm. entropy", "", ofpath, True, False, True)



    def process_results_arity(self):

        # check: all experiments with the same radius
        radii = list(set([res.m_radius for res in self.m_results]))
        assert(len(radii)==1)
        radius = radii[0]

        ## plots
        figs_infos = []
        # [ [(0.25, 6), (0.5, 7), (0.75, 8)],          [(0.25, 7), (0.5, 8), (0.75, 11)], ...]
        sigs = [res.m_arity_triple_list for res in self.m_results]
        xx = []; yy = []
        # nb: we use here the 1st and last entries in the list
        for triples in sigs:
            xx.append(triples[0].get_arity()); assert(triples[0].get_quantile() == 0.25)
            yy.append(triples[-1].get_arity()); assert(triples[-1].get_quantile() == 0.75)

        plt.scatter(xx,yy)
        # line y=x
        plt.plot([0, max(xx)], [0, max(xx)], color='red', linestyle='--', label="y = x")

        plt.xlabel("arity for CDF>=0.25")
        plt.ylabel("arity for CDF>=0.75")
        title = "%s: arity of Calphas for the 0.25 and 0.75 percentiles" % self.m_pr_one.get_odbasename()
        plt.legend()
        plt.title(title)
        #ofname = "%s-arity-r%d-scatter.png" % (self.m_dname, int(radius))
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        ofpath = self.m_pr_one.get_ofpath( ("arity-r%d-scatter.png" % int(radius)) )

        plt.savefig(ofpath)
        print("Dumped ",ofpath)
        #figs_infos.append( (os.path.basename(ofpath), "Arity signatures") )
        figs_infos.append( (ofpath, "Arity signatures") )
        plt.close()
        # plt.show()

        points = np.column_stack((xx,yy))

        # KDE
        #ofname = "%s-arity-hmul-r%d.png" % (self.m_dname, int(radius))
        #ofpath = "%s/%s" % (self.m_odir,ofname)
        ofpath = self.m_pr_one.get_ofpath( ("arity-hmul-r%d.png" % int(radius)) )
        SBL_plots.histogram_2D_multiplicities(points, "arity at q=0.25", "arity at q=0.75", "", ofpath, True, False)
        #figs_infos.append( (os.path.basename(ofpath), "Arity signatures: histogram") )
        figs_infos.append( (ofpath, "Arity signatures: histogram") )

        # print(figs_infos)
        caption = "Arity analysis for %s" % self.m_pr_one.get_odbasename()
        tex_label = "fig:arity-analysis-%s" % self.m_pr_one.get_odbasename()

        tex = SBL_pytools_latex.figs_in_tabular(caption, tex_label, figs_infos, 2, self.m_pr_one.m_inclfig, True)
        #tex_fpath = "%s/%s-arity-analysis-r%d.tex" % (self.m_odir,self.m_dname, int(radius))
        tex_fpath = self.m_pr_one.get_ofpath("arity-analysis") + ("-r%d.tex" % int(radius))

        fp = open(tex_fpath, "w")
        fp.write(tex); fp.close()
        print("Dumped ",tex_fpath)


    # def run_EMD_clustering()
    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    # NB: used on sbl-alphafold-dbquery
    def run_EMD_clustering(self, filtered_structures):
        pdbs = []
        # process only structures in the file passed as argument
        if filtered_structures is not None:
            with open(filtered_structures, "r") as f:
                for line in f:
                    matches = re.findall(r'\S+\.pdb', line)
                    for m in matches:
                        fpath = "%s/%s" % (self.m_idpath, m)
                        assert( os.path.exists(fpath) )
                        pdbs.append( fpath )
        # process all structures from the directory
        else:
            # print("Starting // calculation for selection of size", len(selection_set))
            pdbs = glob.glob(os.path.join(self.m_idpath, "*.pdb"))

        self._run(pdbs)

        # https://pythonot.github.io/auto_examples/plot_OT_1D.html#sphx-glr-auto-examples-plot-ot-1d-py
        # compue pairwise distances and dendogram
        N = len(self.m_results)

        # fnames = [chr(65+i) for i in range(0,N)]
        #fnames = [re.sub("-model_v4", "", res.m_pdb_fname) for res in self.m_results]
        fnames = [res.m_pdb_fname for res in self.m_results]

        matrix_dists = np.zeros( (N,N) )
        five_tuples = []
        for i in range(0, N-1):
            for j in range(i+1, N):
                # nb: use res_i.m_Ca_histo_count to un-normalized counts
                res_i = self.m_results[i]; Xi = res_i.m_unique_arities; Yi = res_i.m_Ca_histo # normalized histo of Ca counts for i
                res_j = self.m_results[j]; Xj = res_j.m_unique_arities; Yj = res_j.m_Ca_histo # normalized histo of Ca counts for j

                max_arity = int(max(Xi.max(), Xj.max())) + 1  # +1 to include the largest index

                # The 2 histograms must have the same num of bins
                Yi_prime = np.zeros(max_arity)
                Yj_prime = np.zeros(max_arity)
                # Assign values to Y1prime and Y2prime at the specified indices
                Yi_prime[Xi] = Yi
                Yj_prime[Xj] = Yj

                #g0 = ot.emd_1d(bins, bins, np_i, np_j)
                five_tuples.append( (max_arity, i,j, Yi_prime, Yj_prime) )


        # parallel calculation
        pool = multiprocessing.Pool()  # Create a multiprocessing Pool
        results = pool.map(emd, five_tuples)  # Use starmap for functions with multiple arguments
        pool.close()  # Close the pool
        pool.join()

        dists_emd = {}
        for r in results:
            i,j,d=r
            matrix_dists[i, j] = d
            matrix_dists[j, i] = d
            f_i = self.m_results[i].get_fname(); f_i = re.sub(r"\.pdb", "", f_i)
            f_j = self.m_results[j].get_fname(); f_j = re.sub(r"\.pdb", "", f_j)
            dists_emd[ (min(f_i,f_j), max(f_i,f_j)) ] = d

        # print(matrix_dists)
        clust_method = "ward"

        with_labels=False; view=False
        sel_tag = "clustering"
        Dendograms.dendrogram_and_clusters(fnames, "OT distance", matrix_dists, clust_method, self.m_odir, sel_tag, with_labels, view)

        # ofpath = "%s/distances-emd.txt" % self.m_idpath
        ofpath = self.m_pr_one.get_ofpath( "distances-emd.txt" )
        fp = open(ofpath, "w")
        for k,v in dists_emd.items():
            fp.write( ("%s %s %.3f\n" % (k[0], k[1], v)) )
        fp.close()
        print("Dumped ",ofpath)

    # run_sample_arity_map()
    #ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
    def run_sample_arity_map(self, nmax=5):
        # print("Starting // calculation for selection of size", len(selection_set))
        pdbs = glob.glob(os.path.join(self.m_idpath, "*.pdb"))

        pdbs_sel = pdbs
        print("Sizes: ", len(pdbs), len(pdbs_sel))
        self._run(pdbs_sel)
        print("Results", len(self.m_results))

        selection = defaultdict(list)
        for r in self.m_results:
            (ar_min, ar_max) = r.get_extreme_arities()
            if len(selection[ (ar_min, ar_max) ]) < nmax:
                selection[ (ar_min, ar_max) ].append(r.get_fname())

        ofpath = "%s/arity-based-selection.txt" % self.m_idpath

        fp = open(ofpath, "w")
        num_cells=0; num_structs=0
        for k,v in selection.items():
            # print(k, len(v))
            num_cells += 1; num_structs += len(v)
            fp.write( ("%s %s"  % (k[0], k[1])) )
            for f in v:
                fp.write(" " + f+".pdb")
            fp.write("\n")
        print("Num cells and num structs:", num_cells, num_structs, (1.0*num_cells)/num_structs, (1.0*num_structs)/len(pdbs))
        fp.close()
        print("Dumped ", ofpath)


#i################################################################################
# Parralel version on all files of a directory
#i################################################################################

#i################################################################################
# Simple statistics: protein size per genome
#i################################################################################
class AA_count:
        @staticmethod
        def protein_size_per_genome(dpath):
            bn = os.path.basename(dpath)

            # files = glob.glob('/user/fcazals/home/mols-archives/AFDB/tests/*.pdb')
            files = glob.glob( dpath + "/*.pdb" )
            command = ["ack", "--no-color", "^TER"] + files

            ofpath = "/tmp/%s-result.txt" % bn # '/tmp/result.txt'
            with open(ofpath, 'w') as output_file:
                subprocess.run(command, stdout=output_file, stderr=output_file)#subprocess.PIPE)
                #result = subprocess.run(command, capture_output=True, text=True,  shell=True)
                #print("STDOUT:", result.stdout)
                #print("STDERR:", result.stderr)
                print("Command executed. Output written to ",ofpath)

            num_re = re.compile(r"\s+[A-Z]\s*(\d+)$")
            lines = open(ofpath, "r")
            values = []
            for line in lines:
                rem = num_re.search(line.rstrip())
                if rem:
                    values.append(int(rem.group(1)))

            unique, counts = np.unique(values, return_counts=True)
            plt.hist(values, bins=100)
            title = "%s: protein sizes" % bn
            plt.title(title)
            ofpath = "/tmp/%s-aacount.png" % bn
            plt.savefig(ofpath)
            print("Dumped ",ofpath)

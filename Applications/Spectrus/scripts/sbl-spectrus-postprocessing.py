import os
import sys
import glob
import subprocess

class Postprocessing:
    # nb: keys not set have value None
    def __init__(self, options):
        self.options = options # options map
        if self.options["results_dir"] is None:
            sys.exit("Provide path to SPECTRUS results directory")

        if not os.path.exists(self.options["results_dir"]):
            sys.exit("Path to SPECTRUS results directory does not exist: {0}".format(self.options["results_dir"]))


    def _find_peaks_in_list(self, l):
        if len(l) < 2:
            sys.exit("The list provided contains less than 2 elements: no peak can be found")

        peaks = []
        left, right = None, None
        for i in range(len(l)):
            left = i-1 if i-1 >= 0 else None
            right = i+1 if i+1 < len(l) else None
            if (left is None and i > right) or (right is None and i > left) or (i > right and i > left):
                peaks.append(i)
        return peaks


    def retrieve_peaks_from_results_dir(self):
        best_scores_fn = self.options["results_dir"] + "/scores_best.csv"

        if not os.path.exists(best_scores_fn):
            sys.exit("Best scores CSV file not found: {0}".format(best_scores_fn))

        with open(best_scores_fn) as f:
            k_score_list = []
            for line in f.readlines()[1:]:
                fields = line.split(",")
                k = int(fields[0])
                score = float(fields[3])
                k_list.append(k)
                score_list.append(score)

        k_peaks = [k_list[y] for y in _find_peaks_in_list([x[0] for x in score_list])]


    def launch_dfamily(self, k1, k2):
        lines =  os.popen('which sbl-spectrus.exe').readlines()
        if len(lines)!=1:
            sys.exit("Problem in retrieving the executable sbl-spectrus.exe. Make sure it is in your PATH")
        subprocess.run("")

        

    # create a list of tuple [(a/b/c/toto.pdb, toto, chain_id),...]
    def get_pdbPath_pdbId_chain_list(self):
        pdb_chain_re = re.compile("^([/a-zA-Z0-9_-]+.pdb)\s+(\w)")


        if self.options["pdb_fpath"] != None and os.path.exists(self.options["pdb_fpath"]):
            pdb_id = re.sub(".pdb", "", os.path.basename(self.options["pdb_fpath"]))
            self.pdb_list.append( (self.options["pdb_fpath"], pdb_id, self.options["chain"]) )
        #1URZ.pdb A
        #1RER.pdb A
        #...
        elif self.options["structures_fpath"] != None and os.path.exists(self.options["structures_fpath"]):
            dirname = os.path.dirname(self.options["structures_fpath"])
            if dirname == "":
                dirname = "."

            lines = open(self.options["structures_fpath"]).readlines()
            for line in lines:
                rem =  pdb_chain_re.search(line.rstrip())
                if rem:
                    if "/" in rem[1]:
                        pdb_fpath  = rem[1]
                    else:
                        pdb_fpath  = dirname+"/"+rem[1]

                    pdb_id = re.sub(".pdb", "", os.path.basename(pdb_fpath))
                    self.pdb_list.append( (pdb_fpath, pdb_id, rem[2]) )
        print("pdb-list here:", self.pdb_list)


    def run(self):

        run = Spectrus_run(self.options)
        # odirn = run.get_odir_name() # filename
        odirp = run.get_odir_path()   # directory

        if not path.exists(odirp):
            os.system("mkdir -p" + odirp)

        with open(path.join(odirp,"error_lo1g_runs.txt"),"w") as error_f:
            command = run.get_command()
            print(run.dump_command_line())

            # results already computed => stats only => no execution of sbl-spectrus.exe
            if self.options["run_mode"] != "stats":
                p = subprocess.Popen(command,stderr = error_f)
                p_status = p.wait()

            # stats
            if self.options["run_mode"] != "run":
                print("\n")
                print("#i################################################################################")
                print("+++ Spectrus-run.py analysis...")
                print("#i################################################################################")
                # best clustering
                k_values = run.get_best_k() # todo: local max
                best_clusterings = run.get_clusterings_for_k_values(k_values)
                print("K values for local maxima:", k_values)
                print("\nBest clusterings are:", best_clusterings)

                # QUALITY PLOT
                qp = run.save_quality_score_plot()
                print("\n=== Quality plot dumped:\n\t okular " + qp)
                if self.options["view_qp"]:
                    cmd = "okular " + qp
                    os.system (cmd)

                # COMMAND to run sbl-rmsd-flexible-proteins-kpax.exe
                # ['results/test/results_test_DM_10_1_5/cluster_10_1RER_A.txt\n', 'results/test/results_test_DM_10_1_5/cluster_10_1SVB_A.txt\n',...]
                # [(a/b/c/toto.pdb, toto, chain_id),...]
                cmd_align = "sbl-rmsd-flexible-proteins-kpax.exe "
                self.get_pdbPath_pdbId_chain_list()
                for (pdb_fp, pdb_id, chain) in self.pdb_list:
                    pdb_chain = "%s_%s" % (re.sub(".pdb", "", pdb_id), chain)
                    cmd = "ls %s/spectrus-clustering-%s-*k*.txt" % (odirp, pdb_id)
                    my_clusters = os.popen(cmd).readlines()
                    visu = Spectrus_VMD_DFAM(odirp, pdb_fp, pdb_id, chain, my_clusters, k_values)
                    cmd_align += visu.get_combined_rmsd_args()
                print("--- Spectrus-run.py analysis done\n")
                print("\n=== (rmsdcomb) Command to run the combined RMSD calculation:\n", cmd_align)

                # COMMAND to run sbl-cmp-clust-dfam.exe
                print("\n=== (dfam) Command to run DFAM on pairs of consecutive local maxima")
                dfam_files = visu.get_dfam_files()
                for i in range(0, len(dfam_files)-1):
                    cmd =  "sbl-cmp-clust-dfam.exe -f %s -f %s" % (dfam_files[i], dfam_files[i+1])
                    cmd += " --diameter-constraint 2 --num-iterations 100" #  -d results-2"
                    print(cmd)
class 

        lines =  os.popen('which sbl-spectrus.exe').readlines()
        if len(lines)!=1:
            sys.exit("Problem in retrieving the executable sbl-spectrus.exe. Make sure it is in your PATH")


#i################################################################################

parser = argparse.ArgumentParser(description='My parser')

parser.add_argument("-r", "--results-dir", dest="results_dir", help="Path to results directory")

options = parser.parse_args()
options_map = vars(options)
proj = Project(options_map)

proj.run()

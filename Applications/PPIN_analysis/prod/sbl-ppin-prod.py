#!/usr/bin/env python3

# Using, example: running the first step on a remote machine
# ./sbl-ppin-prod.py -D prod -r -1

from optparse import OptionParser

from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_st_statistics import *

from scipy import stats

#rvalues = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]
rvalues = [0.3]
class Project:

    def __init__(self, options):
        self.options = options
        self.all_steps = True

        # small dataset
        self.ifn_graph = "data/MINT-ppin-human-july-2019.in"
        self.ifn_src = "data/proteins-sources-example-5-entries.in"
        self.ifn_tar = "data/proteins-targets-apoptosis-103-entries.in"

        # production dataset
        if self.options.dataset == "prod":
            self.ifn_graph = "data/MINT-ppin-human-july-2019.in"
            self.ifn_src = "data/proteins-sources-ucancer-top-320-entries.in"
            self.ifn_tar = "data/proteins-targets-apoptosis-103-entries.in"

        # MINT-ppin-human-july-2019_proteins-sources-example-5-entries_proteins-targets-apoptosis-103-entries_r0.30
        self.restart_rate_re = re.compile("\.*\_r([\d\.]+)")

    # run the usual 3 steps
    def compute(self):
        for r in rvalues:
            cmd = "nohup ../python/sbl-ppin-st-interpolation.py -g %s -s %s -t %s -r %s -o %s -v" % (self.ifn_graph, self.ifn_src, self.ifn_tar, r, self.options.odir)

            if self.options.step1: cmd += " -1" ; self.all_steps = False
            if self.options.step2: cmd += " -2"; self.all_steps = False
            if self.options.step3: cmd += " -3"; self.all_steps = False
            if self.all_steps: cmd += " -1 -2 -3"

            print(cmd)
            if not self.options.dry:
                os.system(cmd)

    # https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.kendalltau.html
    def test_tau(self):
        x1 = [12, 2, 1, 12, 2]
        x2 = [1, 4, 7, 1, 0]
        tau, p_value = stats.kendalltau(x1, x2)
        print(tau,p_value)

    def stats(self):

        directories = os.popen( ("ls %s" % self.options.odir) )
        files = os.popen( ("find %s -name hit-scores-all-sorted.txt" % self.options.odir) )

        # Load all files hit-scores-all-sorted.txt: we shall compare 2 consecutives such files
        # Each file is stored into a list of triples (s, t, proba_st)
        triples_all = []
        r_values  = []
        for ifn in files:
            #print(ifn)
            rem = self.restart_rate_re.search(ifn)
            if rem:
                r_val = float(rem.group(1))
                r_values.append( r_val )

            # list of triples: option 1
            triples_tmp = open(ifn.rstrip()).readlines()
            triples = [x.rstrip() for x in triples_tmp]
            # list of triples: option 2
            #src, tar, val = np.loadtxt(ifn.rstrip(),  delimiter='\t', unpack=True)
            #triples = [ (src[i], tar[i], val[i]) for i in range(0,len(src))]
            #print(triples)

            triples_all.append( (r_val, triples) )

        triples_sorted = sorted(triples_all, key = lambda x: x[0])
        r_sorted = [x[0] for x in triples_sorted]
        print("Triples and triples sorted:", r_values, r_sorted);


        print("Values of r used:",r_values)
        if not len(triples_all)>1:
            return ""

        str = "Kendall tau value analysis for consecutive values of the restart param:\n\n\\noindent\ "
        for i in range(1, len(triples_sorted)):
            rA = triples_sorted[i][0]  ; A = triples_sorted[i][1]
            rB = triples_sorted[i-1][0]; B = triples_sorted[i-1][1]
            tau, p_value = stats.kendalltau(A, B)
            str += "i-th comparison: r(i-1):%.3f to r(i):%.3f  tau:%.2f pval:%.2f\\\\\n" % (rB, rA, tau, p_value)
        return str


    def picts(self):
        directories = os.popen( ("ls %s" % self.options.odir) )

        str = ""
        for dir  in directories:

            odir = "%s/%s" % (self.options.odir, dir.strip())
            str += "\\begin{small}\\begin{verbatim}%s\\end{verbatim}\\end{small}\n" % odir
            str += "\\begin{tabular}{cc}\n"
            str += "\\includegraphics[width=7cm]{%s/hit-vectors-cumulated.png} &\n \\includegraphics[width=7cm]{%s/hit-scores-all-sorted.png}\\\\\n"  % (odir,odir)
            str += "(hit-vectors-cumulated) & (hit-scores-all-sorted)\\\\\n"
            str += "\\includegraphics[width=7cm]{%s/hit-probability-vectors.png} &\n \\includegraphics[width=7cm]{%s/hit-score-vectors.png}\\\\\n" % (odir,odir)
            str += "(hit-probability-vectors) & (hit-score-vectors)\n"
            str += "\\end{tabular}\n\n"
            str += "\\clearpage\n\n"
        return str

    def tex(self):
        ofn_tex = "report.tex"
        ofn_pdf = "report.pdf"
        ofp = open(ofn_tex, "w")

        str = "\\documentclass{article}\n\\usepackage{graphicx}\n\\usepackage{fullpage}\n\n\n\\begin{document}\n"

        str += self.stats()
        str += "\\clearpage\n\n"
        str += self.picts()

        str += "\\end{document}\n"
        ofp.write(str)
        ofp.close()

        cmd = "pdflatex -quiet %s" % ofn_tex
        os.system(cmd)
        cmd = "okular %s" % ofn_pdf
        os.system(cmd)

    def run(self):
        if self.options.run:
            self.compute()

        elif self.options.tex:
            self.tex()

        elif self.options.test:
            self.test_tau()

        else:
            print("No options: iddle !")
#options
#i################################################################################
parser = OptionParser()

parser.add_option("-o", "--odir", dest="odir", default="prod", help="Output directory for step one")

parser.add_option("-D", "--dataset", dest="dataset", default="test5", help="Dataset, options are: test5 (default), prod")

parser.add_option("-r", "--run",  action="store_true", dest="run", default=False,  help="Run")
parser.add_option("-t", "--test", action="store_true", dest="test", default=False,  help="Test")
parser.add_option("-T", "--tex", action="store_true", dest="tex", default=False,  help="Tex")

parser.add_option("-d", "--dry", action="store_true", dest="dry", default=False, help="Dry")

parser.add_option("-1", "--step-one", action="store_true", dest="step1", default=False, help="Perform step 1: Generate the Markov chains")
parser.add_option("-2", "--step-two", action="store_true", dest="step2", default=False, help="Perform step 2: Generate the hitting vectors")
parser.add_option("-3", "--step-three", action="store_true", dest="step3", default=False, help="Perform step 3: Parse and plot the results")

(options, args) = parser.parse_args()

# pass the options to the main class
#proj = PPIN_st_statistics(options)
proj = Project(options)
proj.run()

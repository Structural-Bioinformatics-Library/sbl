#!/usr/bin/env python3

from optparse import OptionParser

from SBL import SBL_PPIN_st_statistics
# from SBL_PPIN_st_statistics import SBL_PPIN_st_statistics sblppinstats
from SBL_PPIN_st_statistics import *

from scipy import stats

rvalues = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5]
#rvalues = [0.5]
class Project:

    def __init__(self, options):
        self.options = options

    # run the usual 3 steps
    def compute(self):
        odir = "prod"
        for r in rvalues:
            cmd = "../python/sbl-ppin-st-interpolation.py -g data/MINT-ppin-human-july-2019.in -s data/proteins-sources-example-5-entries.in -t data/proteins-targets-apoptosis-103-entries.in -r %s -o %s -1 -2 -3 -v" % (r,odir)
            print(cmd)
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
        for ifn in files:
            print(ifn)
            #logscale = False; show = False
            #proj = SBL_PPIN_st_statistics(iodir, iodir, logscale, show)

            triples_tmp = open(ifn.rstrip()).readlines()
            triples = [x.rstrip() for x in triples_tmp]
            #A = triples
            #B[0], B[1] = B[1], B[0]
            triples_all.append(triples)
            # option 2
            #src, tar, val = np.loadtxt(ifn.rstrip(),  delimiter='\t', unpack=True)
            #triples = [ (src[i], tar[i], val[i]) for i in range(0,len(src))]
            #print(triples)

        if not len(triples_all)>1:
            return ""

        str = "Kendall tau value analysis for consecutive values of the restart param:\n\n\\noindent\ "
        for i in range(1, len(triples_all)):
            A = triples_all[i]
            B = triples_all[i-1]
            tau, p_value = stats.kendalltau(A, B)
            print("i-th comparison:\n\n", i, len(A), len(B), tau, p_value)
            str += "i-th comparison: i:%d len(A):%d lend(B):%d tau:%.2f pval:%.2f\\\\\n" % (i, len(A), len(B), tau, p_value)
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

        cmd = "pdflatex %s" % ofn_tex
        os.system(cmd)
        cmd = "okular %s" % ofn_pdf
        os.system(cmd)

    def run(self):
        if self.options.run:
            self.compute()
        if self.options.stats:
            self.stats()
        if self.options.test:
            self.test_tau()
        if self.options.tex:
            self.tex()


#options
#i################################################################################
parser = OptionParser()

parser.add_option("-o", "--odir", dest="odir", metavar="FILE", default="prod", help="Output directory for step one")

parser.add_option("-r", "--run",  action="store_true", dest="run", default=False,  help="Run")
parser.add_option("-s", "--stats", action="store_true", dest="stats", default=False,  help="Stats")
parser.add_option("-t", "--test", action="store_true", dest="test", default=False,  help="Test")
parser.add_option("-T", "--tex", action="store_true", dest="tex", default=False,  help="Tex")



(options, args) = parser.parse_args()

# pass the options to the main class
#proj = PPIN_st_statistics(options)
proj = Project(options)
proj.run()

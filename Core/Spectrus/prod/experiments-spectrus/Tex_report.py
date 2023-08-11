import re
import os
import sys
import pdb

class Tex_report:
    def __init__(self, odname, ofname_prefix=None, tex_with_header=True):
        self.m_odname = odname
        if ofname_prefix == None :
            self.m_odfname = "%s/report-%s.tex" % (odname, odname)
        else :
            self.m_odfname = "%s/report-%s.tex" % (odname, ofname_prefix)
        self.m_tex_with_header = tex_with_header

        if self.m_tex_with_header:
            self.preamble()
        else:
            self.m_str = ""

    def new_section(self,section_name):
        self.m_str += " \\section{%s}\n\n" % section_name

    def new_subsection(self,section_name):
        self.m_str += " \\subsection{%s}\n\n" % section_name

    def process_tex_for_num_clusters_k(self, gen_plots, clusters_pca, clusters_bic, k):

        self.m_str += "\\subsection{\\textcolor{red}{Results for k=%s}}\n" % k
        self.dump_one_file(gen_plots[0])
        for i in range(0, len(clusters_pca)):
            label = "k%s" % k
            self.dump_two_files(clusters_pca[i],  clusters_bic[i], label)
        self.m_str += "\\FloatBarrier\n"



    def preamble(self):
        self.m_str = "\\documentclass{article}\n"
        self.m_str += "\\usepackage{boxedminipage}\n"
        self.m_str += "\\usepackage{graphicx}\n"
        self.m_str += "\\usepackage{float}\n"
        self.m_str += "\\usepackage{rotating}\n"
        self.m_str += "\\usepackage{xcolor}\n"
        self.m_str += "\\usepackage{placeins}\n"
        self.m_str += "\\usepackage{booktabs}\n"
        self.m_str += "\\title{SESC: automatic report}\\author{}\\date{}\n"
        self.m_str += "\\begin{document}\n"
        self.m_str += "\\maketitle\n\n"

    def append_dataframe(self,df, caption = None):
        self.m_str += df.style.to_latex(position = "H", caption = caption,hrules = False).replace("_","\\_")

    def append_image(self,fpath,caption = None,label = None):
        self.m_str += "\n\\begin{figure}[H]\n"
        self.m_str += "\\includegraphics[width=.5\\textwidth]{%s}\\\\\n" % fpath
        if caption != None :
            self.m_str += "\\caption{{\\bf %s}} \n" % caption
        if label != None :
            self.m_str += "\\label{fig:%s}\n" % label
        self.m_str += "\\end{figure}\n\n"
    
    def append_image_row(self, image_paths,descriptions = None, caption = None,label = None):
        self.m_str += "\n\\begin{figure}[H]\n"
        self.m_str += "\\begin{tabular}{%s}\n" %s ("c"*len(image_paths))
        self.m_str += " & ".join("\\includegraphics[width=%s\\textwidth]{%s}" % (1/len(image_paths), image_path) for image_path in image_paths)
        self.m_str += "\\\\\n"
        if descriptions != None :
            self.m_str += " & ".join(desc for desc in descriptions)
            self.m_str += "\\\\\n"
        self.m_str += "\\end{tabular}\n"
        if caption != None :
            self.m_str += "\\caption{{\\bf %s}} \n" % caption
        if label != None :
            self.m_str += "\\label{fig:%s}\n" % label
        self.m_str += "\\end{figure}\n\n"


    def include_4_boxplots_for_repeats(self):
        self.m_str += " \\section{Global boxplots}\n\n"
        self.m_str += " \\section{Global boxplots}\n\n"

        self.m_str += "\n\\begin{figure}[htb]\n"
        self.m_str += "\\begin{tabular}{cc}\n"
        self.m_str += "\\includegraphics[width=.5\\textwidth]{rss_distribution.png} & \\includegraphics[width=.5\\textwidth]{rss_boxplot.png}\\\\\n"
        self.m_str += "\\includegraphics[width=.5\\textwidth]{bic_boxplot.png} & \\includegraphics[width=.5\\textwidth]{boxplot_combined.png}\n"
        self.m_str += "\\end{tabular}\n"
        self.m_str += "\\caption{{\\bf Boxplots}} \n"
        self.m_str += "\\label{fig:global-boxplots}\n"
        self.m_str += "\\end{figure}\n\n"

    def include_pca_and_cluster_geom_plots_for_repeats(self):
        # files of interest come in tandem: pca plot, then cluster geometry plot
        # iris-modebfgs-k6--repeat0-pca.png iris-modebfgs-k6--repeat0-cluster-geom.png
        # cmd = "ls %s/*repeat?-pca*png" % self.m_odname
        cmd = "ls %s/*repeat?-points-and-clusters.png" % self.m_odname

        pc_plots = os.popen(cmd).readlines()

        # find out the value of k and repeat index
        re_k = re.compile("\-k(\d+)--repeat(\d+)\-")
        kr_to_pc_plot = dict()
        k_values = set(); r_values = set()

        # todo: remove \n in filenames
        for plot_fn in pc_plots:
            plot_fn = plot_fn.rstrip()
            #sys.exit(plot_fn)
            rem = re_k.search(plot_fn)
            if rem:
                k = int(rem.group(1)); r = int(rem.group(2))
                k_values.add( k )
                r_values.add( r )
                kr_to_pc_plot[ (k,r) ] = plot_fn
        print(k_values, r_values)

        self.m_str += "\\section{\\textcolor{blue}{PCA and cluster geom summary}}\n\n"
        for k in sorted(list(k_values)):
            self.m_str += "\\subsection{\\textcolor{red}{k=%s}}\n" % k
            for r in sorted(list(r_values)):
                if (k,r) in kr_to_pc_plot:
                    plot_pc        = kr_to_pc_plot[ (k,r) ]
                    label = "k%s-r%s" % (k, r)
                    self.dump_one_file(plot_pc, label)
                else:
                    print("Key error in dictionary")
            self.m_str += "\\FloatBarrier\n"

    def dump_one_file(self, dfname_one, fig_label=""):
        fname_one = os.path.split(dfname_one.rstrip())[1]

        self.m_str += "\\begin{figure}[htb]\n"
        self.m_str += "\\begin{center}\n"
        self.m_str += "\\begin{tabular}{c}\n"
        self.m_str += "\\includegraphics[width=.5\\linewidth]{%s}" % fname_one
        self.m_str += "\\end{tabular}\n"
        self.m_str += "\\end{center}\n"
        self.m_str += "\\caption{{\\bf %s}}\n" % dfname_one
        self.m_str += "\\label{fig:%s}\n" % fig_label
        self.m_str += "\\end{figure}\n\n"

    def dump_two_files(self, dfname_one, dfname_two, fig_label=""):
        fname_one = os.path.split(dfname_one.rstrip())[1]
        fname_two = os.path.split(dfname_two.rstrip())[1]

        self.m_str += "\\begin{figure}[htb]\n"
        self.m_str += "\\begin{center}\n"
        self.m_str += "\\begin{tabular}{cc}\n"
        self.m_str += "\\includegraphics[width=.5\\linewidth]{%s} &" % fname_one
        self.m_str += "\\includegraphics[width=.5\\linewidth]{%s}\n" % fname_two
        self.m_str += "\\end{tabular}\n"
        self.m_str += "\\end{center}\n"
        self.m_str += "\\caption{{\\bf %s}}\n" % (dfname_one + " " + dfname_two)
        self.m_str += "\\label{fig:%s}\n" % fig_label
        self.m_str += "\\end{figure}\n\n"

    def include_per_repeat_reports(self, odir):
        cmd = "ls %s/report-*.tex" % odir
        tex_files = os.popen(cmd).readlines()

        for f in tex_files:
            self.m_str += "\\section{\\textcolor{blue}{%s}}\n" % f.rstrip()
            # since we dump the report in the directory itself
            self.m_str += "\input{%s}\n" % os.path.split(f.rstrip())[1]

    def finalize(self):
        if self.m_tex_with_header:
            self.m_str += "\\end{document}\n"

        fp = open(self.m_odfname, "w")
        fp.write(self.m_str)
        fp.close()

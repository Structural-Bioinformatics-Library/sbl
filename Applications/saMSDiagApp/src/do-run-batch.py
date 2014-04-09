#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
from optparse import OptionParser
import pdb

from batch_specifier import Batch_specifier

#import rpy2.robjects as robjects
## Accessing environment variable
#i################################################################################

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#i################################################################################
class Engine:

    def __init__(self, options):
        self.prog_options = options
        
        self.specifier = Batch_specifier(options.spec_file)

        
        #ii################################################################################

    def get_file_names(self, prefix, output_dir, extension): 
        file_names = [] 
        dir_list = os.listdir(output_dir)
        for filename in dir_list:
            rem_file = re.search(r'%s.*%s$' % (prefix, extension), filename)
            if rem_file:
                file_names.append("%s/%s" % (output_dir, filename))

        return file_names


    #ii################################################################################


    def plot_histogram(self, file_name): 
        res_file = open(file_name)
        min_dist = 0.;
        max_dist = 0.;
        for line in res_file:
            if min_dist == 0 or min_dist > float(line):
                min_dist = float(line)
            if max_dist == 0 or max_dist < float(line):
                max_dist = float(line)
        res_file.close()
        output_file_name = re.search(r'(.*)\.ndists', file_name).group(1) + ".eps"
        
        cmd = "\n gnuplot -p -e \"filename=\'%s\'; min=%.2f; max=%.2f\" %s/ABS-applications/saMSDiag/src/plot-histogram.gnuplot > %s" % (file_name, min_dist, max_dist, getenv_or_die("ABSSSA_DIR"), output_file_name)
        os.system(cmd)


    def generate_pdf(self, file_name):
        output_file_name = re.search(r'(.*)\.eps', file_name).group(1) + ".pdf"
        os.system("ps2pdf -dEPSCrop %s %s" % (file_name, output_file_name))

    def generate_tex(self, batch_id, output_dir, output_prefix, file_names):
        latex_file = open("%s/%s.tex" % (output_dir, self.specifier.get_name_of_batch(batch_id)), 'a')
        latex_file.write("\\begin{figure}\n\n")
        for file_name in file_names:
            input_file_name = file_name
            rem_filename = re.search(r'.*/(.*%s.*\.pdf)' % output_prefix, file_name)
            if rem_filename:
                input_file_name = rem_filename.group(1)
            latex_file.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n\n" % input_file_name)
        latex_file.write("\\caption{%s}\n\n" % re.sub('_', '-', output_prefix))
        latex_file.write("\\end{figure}\n\n")
        latex_file.write("\\newpage\n\n")
        latex_file.close()

        latex_file = open("%s/figures.tex" % output_dir, 'a')
        latex_file.write("\\begin{figure}\n")
        for file_name in file_names:
            input_file_name = file_name
            rem_filename = re.search(r'.*/(.*%s.*\.pdf)' % output_prefix, file_name)
            if rem_filename:
                input_file_name = rem_filename.group(1)
            latex_file.write("\\begin{center}\\includegraphics[height=6cm]{%s}\\end{center}\n" % input_file_name)
        latex_file.write("\\caption{%s}\n" % re.sub('_', '-', output_prefix))
        latex_file.write("\\end{figure}\n")
        latex_file.write("\\newpage\n")
        latex_file.close()




#ii################################################################################

   # process a list of input files
    def run(self):

	output_dir = self.specifier.get_parameter_of_job(0, 0, 0)[1]

	if self.prog_options.mode == "tex":
        	latex_file = open("%s/figures.tex" % output_dir, 'w')
                latex_file.write("\\documentclass{article}\n")
                latex_file.write("\\usepackage{graphicx}\n")
                latex_file.write("\\usepackage{float}\n")
                latex_file.write("\\usepackage{rotating}\n")
                latex_file.write("\\usepackage{xspace}\n")

                latex_file.write("\\usepackage{soul}\n")
                latex_file.write("\\usepackage[utf8]{inputenc}\n")
                latex_file.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
                latex_file.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
                latex_file.write("\\usepackage{manfnt}\n")
                latex_file.write("\\usepackage{wasysym}\n")

                latex_file.write("\\setlength{\\voffset}{-1.5cm}\n")
                latex_file.write("\\textheight 24cm\n")
                latex_file.write("\\topmargin 0.5cm\n")
                latex_file.write("\\textwidth 16cm\n")
                latex_file.write("\\oddsidemargin 0.5cm\n")
                latex_file.write("\\evensidemargin 0cm\n\n")

                latex_file.write("\\begin{document}\n\n")
                latex_file.close()

        for i in range(self.specifier.get_number_of_batches()):
            output_dir = self.specifier.get_parameter_of_job(i, 0, 0)[1]
            if self.prog_options.mode == "tex":
		latex_file = open("%s/%s.tex" % (output_dir, self.specifier.get_name_of_batch(i)), 'w')

            	latex_file.write("\\documentclass{article}\n")
            	latex_file.write("\\usepackage{graphicx}\n")
            	latex_file.write("\\usepackage{float}\n")
            	latex_file.write("\\usepackage{rotating}\n")
            	latex_file.write("\\usepackage{xspace}\n")

            	latex_file.write("\\usepackage{soul}\n")
            	latex_file.write("\\usepackage[utf8]{inputenc}\n")
            	latex_file.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
            	latex_file.write("\\usepackage[usenames,dvipsnames]{color} % beamer: no\n")
            	latex_file.write("\\usepackage{manfnt}\n")
            	latex_file.write("\\usepackage{wasysym}\n")

            	latex_file.write("\\setlength{\\voffset}{-1.5cm}\n")
            	latex_file.write("\\textheight 24cm\n")
            	latex_file.write("\\topmargin 0.5cm\n")
            	latex_file.write("\\textwidth 16cm\n")
            	latex_file.write("\\oddsidemargin 0.5cm\n")
            	latex_file.write("\\evensidemargin 0cm\n\n")

            	latex_file.write("\\begin{document}\n\n")
            	latex_file.close()

            for num_job in range(self.specifier.get_number_of_jobs(i)):           

                if self.prog_options.mode == "run":
                    os.system(self.specifier.get_execution_command(i, num_job))

                if self.prog_options.mode == "plot":
                    file_names = self.get_file_names(self.specifier.get_output_prefix(i, num_job), output_dir , "ndists")
                    for file_name in file_names:
                        self.plot_histogram(file_name)

                if self.prog_options.mode == "pdf":
                    file_names = self.get_file_names(self.specifier.get_output_prefix(i, num_job), output_dir, "eps")
                    for file_name in file_names:
                        self.generate_pdf(file_name)

                if self.prog_options.mode == "tex":
                    file_names = self.get_file_names(self.specifier.get_output_prefix(i, num_job), output_dir, "pdf")
                    self.generate_tex(i, output_dir, self.specifier.get_output_prefix(i, num_job), file_names)

            if self.prog_options.mode == "tex":
                latex_file = open("%s/%s.tex" % (output_dir, self.specifier.get_name_of_batch(i)), 'a')
                latex_file.write("\\end{document}\n\n")
                latex_file.close()
                      
                cwd = os.getcwd()
		os.chdir(output_dir)
                os.system("pdflatex %s.tex" % (self.specifier.get_name_of_batch(i)))
		os.chdir(cwd)
              
	if self.prog_options.mode == "tex":
        	latex_file = open("%s/figures.tex" % (output_dir), 'a')
                latex_file.write("\\end{document}\n\n")
                latex_file.close()
              
                cwd = os.getcwd()
                os.chdir(output_dir)
                os.system("pdflatex figures.tex")
                os.chdir(cwd)
  

## parsing the command line
#i################################################################################
parser = OptionParser()
parser.add_option("-f", "--spec-file", dest="spec_file", help="Specification file of the batch", metavar="FILE")
parser.add_option("-m", "--mode", dest="mode", help="Run mode: run plot pdf tex")

## Main
#i################################################################################
(options, args) = parser.parse_args()
if not options.spec_file:
    print "Error: you have to provide a specification file with -f"
    exit()
eng = Engine(options)
eng.run()

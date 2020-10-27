## Load as follows
#from SBL import SBL_pytools
#from SBL_pytools import SBL_pytools as sblpyt
#
## Use as follows
#sblpyt.find_and_show_images(".png", odir, 50)

import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

import matplotlib.pyplot as plt
import matplotlib.image as mplimg



#i################################################################################
##\sbl_add_package_main_class{MyModule, SBL::SBL_pytools::SBL_pytools ,
##
##  Find files, handle directories, display images, etc
##
## }
#i################################################################################

class SBL_pytools:

    @staticmethod
    def find_file_in_output_directory(suffix, odir):

        cmd = "find %s -name \"*%s\"" % (odir,suffix)
        files = os.popen(cmd).readlines()
        if len(files)!=1:
            print("Seeking file in directory ",odir)
            sys.exit(("Expected 1 file but got %d for suffix %s" % (len(files), suffix)))
        return files[0].rstrip()


    @staticmethod
    def convert_eps_to_png(ifname, osize):
        ofname = re.sub(".eps", ".png", ifname)
        os.system( ("convert %s %s" % (ifname, ofname)))
        #cmd = "gs -sDEVICE=png16m -r%s -dFirstPage=1 -dLastPage=1 -dNOPAUSE -dBATCH -sOutputFile=%s %s" % (osize, ofname,ifname)
        #os.system( cmd )
        return ofname

    @staticmethod
    def convert_pdf_to_png(ifname, osize):
        ofname = re.sub(".pdf", ".png", ifname)
        # os.system( ("convert %s %s" % (ifname, ofname)))
        cmd = "gs -sDEVICE=png16m -r%s -dFirstPage=1 -dLastPage=1 -dNOPAUSE -dBATCH -sOutputFile=%s %s"  % (osize, ofname,ifname)
        os.system( cmd )
        return ofname

    @staticmethod
    def show_eps_file(eps_file, osize):
        plt.imshow( mplimg.imread( SBL_pytools.convert_eps_to_png(eps_file, osize) ) )

    @staticmethod
    def show_pdf_file(pdf_file):
        plt.imshow( mplimg.imread( SBL_pytools.convert_eps_to_png(pdf_file, osize) ) )

    @staticmethod
    def show_image(img):
        plt.imshow( mplimg.imread(img) )

    # find file with suffix, convert, and return image file
    @staticmethod
    def find_and_convert(suffix, odir, osize):
       cmd = "find %s -name \"*%s\"" % (odir,suffix)
       files = os.popen(cmd).readlines()
       if len(files)==1:
           ifname = files[0].rstrip()
       else:
           print("Files found:", files)
           sys.exit("Num files expected is one")

       # just return filename
       if re.search(".png", ifname):
           return ifname
       # convert and return
       if re.search(".eps", ifname):
           return SBL_pytools.convert_eps_to_png(ifname, osize)
        # convert and return
       elif re.search(".pdf", ifname):
           return SBL_pytools.convert_pdf_to_png(ifname, osize)

    @staticmethod
    def show_row_n_images(images, size):
        n = len(images)# num figs in the table
        fig, ax = plt.subplots(1, n, figsize=(size,size))
        for i in range(0,n):
            ax[i].set_xticks([]); ax[i].set_yticks([])

            ax[i].imshow( mplimg.imread( images[i] ) )
        plt.show()
        print("Figs displayed")


    @staticmethod
    def find_and_show_images(suffix, odir, osize):
        cmd = "find %s -name \"*%s\"" % (odir,suffix)
        lines = os.popen(cmd).readlines()
        images = [line.rstrip() for line in lines]
        print("Images:",images)
        SBL_pytools.show_row_n_images(images, osize)

    @staticmethod
    def show_this_text_file(txt_file):
        try:
            lines = open(txt_file).readlines()
            print( ("\n++Showing file %s" % txt_file) )
            for line in lines:         print(line.rstrip())
            print( "--Done\n\n")
        except ValueError:
            print( ("File %s not found" % (txt_file)) )

    @staticmethod
    def show_text_file(file_suffix, odir):
        try:
            dfn = SBL_pytools.find_file_in_output_directory(file_suffix, odir)
            print( ("\n++Showing file %s" % dfn) )
            lines = open(dfn).readlines()
            for line in lines:         print(line.rstrip())
            print( "--Done\n\n")
        except ValueError:
            print( ("File %s not found  in directory %s" % (file_suffix, odir)) )

    @staticmethod
    def show_txt_file(file_suffix, odir):
        SBL_pytools.show_text_file(file_suffix, odir)

    #@staticmethod
    # def show_text_file(dnf):
    #     try:
    #         print( ("\n++Showing file %s" % dnf) )
    #         lines = open(dnf).readlines()
    #         for line in lines:         print(line.rstrip())
    #         print( "--Done\n\n")
    #     except ValueError:
    #         print( ("File %s not found  in directory %s" % (file_suffix, odir)) )
    # @staticmethod
    # def show_txt_file(dnf):
    #     SBL_pytools.show_text_file(dnf)

    @staticmethod
    def show_log_file(odir):
        SBL_pytools.show_text_file("log.txt", odir)


#i################################################################################
##\sbl_add_package_main_class{MyModule, SBL::SBL_pytools::SBL_pytools_latex ,
##
##  Prepares and compiles a latex report, based on a
## -- a list of pictures/plots located in a directory
## -- a template (list of list of pictures/plots) from which a tabular env is created
##
## }
#i################################################################################
class SBL_pytools_latex:

    @staticmethod
    def latex_begin():
        return "\\documentclass{article}\n\\usepackage{graphicx}\n\\usepackage{fullpage}\n\n\n\\begin{document}\n"

    @staticmethod
    def latex_end():
        return "\\end{document}\n\n"

    @staticmethod
    def process_directory_for_pictures(odir, picts_tabular_pattern):

        str = "\\begin{small}\\begin{verbatim}%s\\end{verbatim}\\end{small}\n" % odir
        str += "\\begin{tabular}{cc}\n"

        for line_pattern in picts_tabular_pattern:
            # process one line
            str_incl = ""
            str_labels = ""
            for i in range(0, len(line_pattern)):

                pict_name = line_pattern[i]
                pict_file = SBL_pytools.find_file_in_output_directory(pict_name, odir)

                # last pict: finish line
                if i == len(line_pattern)-1:
                    str_incl += "\\includegraphics[width=7cm]{%s}\\\\\n" % pict_file
                    str_labels += "%s\\\\\n " % pict_name

                    str += str_incl
                    str += str_labels
                # expand line
                else:
                    str_incl += "\\includegraphics[width=7cm]{%s} & " % pict_file
                    str_labels += "%s & " % pict_name


        # close latex tabular
        str += "\\end{tabular}\n\n"
        str += "\\clearpage\n\n"
        return str




    @staticmethod
    def tex_report_pictures(report_fname, iodir, picts_tabular_pattern):
        report_prefix = report_fname
        if re.match(".tex", report_fname):
            report_prefix = re.sub(".tex", "", report_fname)

        ofn_tex = "%s/%s.tex" % (iodir, report_prefix)
        ofn_pdf = "%s/%s.pdf" % (iodir, report_prefix)
        ofp = open(ofn_tex, "w")

        str  = SBL_pytools_latex.latex_begin()
        str += SBL_pytools_latex.process_directory_for_pictures(iodir, picts_tabular_pattern)
        str +=  SBL_pytools_latex.latex_end()
        ofp.write(str)
        ofp.close()

        cmd = "pdflatex -quiet -output-directory %s %s" % (iodir,ofn_tex)
        os.system(cmd)
        cmd = "okular %s" % ofn_pdf
        os.system(cmd)
        return ofn_pdf

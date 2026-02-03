## Load as follows
#from SBL.SBL_pytools import SBL_pytools as sblpyt
#
## Use as follows
#sblpyt.find_and_show_images(".png", odir, 50)

import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python3 3 only
import math

import matplotlib.pyplot as plt
import matplotlib.image as mplimg

import math
from PIL import Image
import glob

## images are to be displayed in a tex report. this function computes the opt layout
## using the sizes (w,h) upon converting pdf images to png if needed
def get_optimal_layout(images):
    # SETTINGS
    A4_WIDTH_MM = 210 - 30    # textwidth approx (adjust)
    A4_HEIGHT_MM = 297 - 40   # textheight approx
    COLSEP_MM = 3
    ROWSEP_MM = 3

    # convert pdf to png if needed (use 'magick' for ImageMagick v7+)
    images_png = []
    for image in images:
        if image.endswith(".pdf"):
            image_png = re.sub(r"\.pdf", ".png", image)
            if not os.path.exists(image_png):
                cmd = f"magick {image} {image_png}"; os.system(cmd)
            images_png.append(image_png)
        else:
            images_png.append(image)

    # Load all images
    sizes = [Image.open(f).size for f in images_png]  # [(w,h), ...]
    n = len(sizes)

    # Assume all images similar shape (typical for figure series)
    avg_w, avg_h = map(lambda x: sum(x)/n, zip(*sizes))

    best = None  # (scale, columns, rows)

    for C in range(1, min(8, n+1)):  # test 1..7 columns
        R = math.ceil(n / C)

        available_w = A4_WIDTH_MM - (C - 1) * COLSEP_MM
        available_h = A4_HEIGHT_MM - (R - 1) * ROWSEP_MM

        if available_w <= 0 or available_h <= 0:
            continue

        # width allowed per image
        w_per_img = available_w / C
        h_per_img = available_h / R

        # compute scale relative to actual image size
        scale_w = w_per_img / avg_w
        scale_h = h_per_img / avg_h
        scale = min(scale_w, scale_h)

        if best is None or scale > best[0]:
            best = (scale, C, R)

    #print("Best layout:")
    #print(f"  Columns = {best[1]}")
    #print(f"  Rows    = {best[2]}")
    #print(f"  Scale   = {best[0]*100:.1f}% {best[0]}")
    return best[0]


#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::SBL_pytools::SBL_pytools,
##  Long: class providing utilities to handles files and directories
##  Short: class providing utilities to handles files and directories
## }
#i################################################################################
class SBL_pytools:
    @staticmethod
    def find_file_in_output_directory(suffix, odir):

        cmd = "find %s -name \"*%s\"" % (odir,suffix)
        print(cmd)
        files = os.popen(cmd).readlines()
        if len(files)!=1:
            print("Seeking file in directory ",odir)
            sys.exit(("Expected 1 file but got %d for suffix %s" % (len(files), suffix)))
        return files[0].rstrip()


    @staticmethod
    def convert_eps_to_png(ifname, osize):
        ofname = re.sub(".eps", ".png", ifname)
        cmd = "magick %s %s" % (ifname, ofname)
        os.system(cmd)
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
    def show_pdf_file(pdf_file, osize):
        plt.imshow( mplimg.imread( SBL_pytools.convert_pdf_to_png(pdf_file, osize) ) )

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

    @staticmethod
    def show_log_file(odir):
        SBL_pytools.show_text_file("log.txt", odir)

#i################################################################################
##\sbl_add_package_main_class{Script_design, SBL::SBL_pytools::SBL_pytools_latex,
##  Long: class providing utilities to generated latex reports
##  Short: class providing utilities to generated latex reports
## }
#i################################################################################
class SBL_pytools_latex:

    # I do not use a raw string here since \n does not work inside
    @staticmethod
    def latex_begin():
        return "\\documentclass{article}\\usepackage{graphicx,fullpage,placeins,amssymb,amsmath,comment}\n\\begin{document}\n"

    @staticmethod
    def latex_end():
        return "\\end{document}\n\n"

    @staticmethod
    def latex_input(fpath):
        return "\\input{%s}\n" % fpath

    @staticmethod
    def tex_figure_begin():
        return "\\begin{figure}[htb]\n"

    @staticmethod
    def tex_figure_end(caption):
        tex = "\\caption{{\\bf %s}}\n" % caption
        tex += "\\label{fig:}\n"
        tex += "\\end{figure}\n\n"
        return tex

    @staticmethod
    def tex_figure(fpath, caption, incl_prefix=None):
        incl = "%s/%s" % (incl_prefix,os.path.basename(fpath)) if incl_prefix is not None else fpath
        tex = SBL_pytools_latex.tex_figure_begin()
        tex += "\\centerline{\\includegraphics[width=.5\\linewidth]{%s}}\n" % incl
        tex += SBL_pytools_latex.tex_figure_end(caption)
        return tex


    @staticmethod
    def tex_figures_two(fpath1, fpath2, caption, incl_prefix=None):
        tex = SBL_pytools_latex.tex_figure_begin()

        incl1 = "%s/%s" % (incl_prefix,os.path.basename(fpath1)) if incl_prefix is not None else fpath1
        incl2 = "%s/%s" % (incl_prefix,os.path.basename(fpath2)) if incl_prefix is not None else fpath2

        tex += "\\centerline{\\includegraphics[width=.5\\linewidth]{%s}\\hfill\\includegraphics[width=.5\\linewidth]{%s}}\n" % (fpath1, fpath2)
        tex += SBL_pytools_latex.tex_figure_end(caption)
        return tex


    @staticmethod
    def figs_in_tabular(caption, tex_label, fpath_name_pairs, num_cols, incl_prefix=None,  with_ABCD=False):
        """
        caption: caption of the latex figure
        tex_label: tex label
        fpath_name_pairs: list of pairs [("a/b/c.png", "some-comment")]
        incl_prefix: the prefix to use in includegraphics
        num_cols: num of figures in a row of the tabular env
        with_ABCD: add (A) (B) etc in the caption
        """

        images = [p[0] for p in fpath_name_pairs]
        wcoeff = 3*get_optimal_layout(images)

        assert(isinstance(num_cols, int))# since num_cols was moved in the list of arguments
        #if len(fpath_name_pairs)==0:
        #    pdb.set_trace()
        assert(len(fpath_name_pairs)>0)
        width = 1/num_cols
        hcoeff = 1./math.ceil(1+len(fpath_name_pairs)/num_cols)

        str = "\\begin{figure}[htb]" + "\n"
        str += "\\begin{center}"  + "\n"
        str += "\\begin{tabular}{%s}" % ('c'*num_cols); str += "\n"

        n_figs = 0
        while True:

            # process one line
            str_incl = ""
            str_labels = ""

            n_figs_line = 0
            for i in range(0, num_cols):

                prefix = ''
                # ith-letter of the alphabet, i>=0: chr(65 + i)
                if with_ABCD:
                    prefix = "(%c) " % chr(65 + n_figs)

               # last pict: finish line
                if i == num_cols-1 or n_figs==len(fpath_name_pairs)-1:
                    if incl_prefix is None:
                        incl = f"{fpath_name_pairs[n_figs][0]}"
                    else:
                        incl = "%s/%s" % (incl_prefix, os.path.basename(fpath_name_pairs[n_figs][0]))

                    # str_incl   += "\\includegraphics[height=%.2f\\textheight]{%s}\\\\" % (hcoeff,incl); str_incl += "\n"
                    str_incl   += rf"\includegraphics[width={wcoeff:.3f}\textwidth]{{{incl}}}\\"; str_incl += "\n"

                    label = re.sub("_", r"\_", fpath_name_pairs[n_figs][1]); label = re.sub(r"\.\w\w\w", "", label)
                    if n_figs==len(fpath_name_pairs)-1:
                        str_labels += "{\\scriptsize " + prefix + r"%s" % label + "}"; str_labels += "\n"
                    else:
                        str_labels += prefix + r"%s\\" % label; str_labels += "\n"
                    # il faut benner dans le tex final !
                    str += str_incl
                    str += str_labels
                # expand line
                else:
                    # incl = "%s/%s" % (incl_prefix,fpath_name_pairs[n_figs][0]) if incl_prefix is not None else fpath_name_pairs[n_figs][0]
                    if incl_prefix is None:
                        incl = f"{fpath_name_pairs[n_figs][0]}"
                    else:
                        incl = "%s/%s" % (incl_prefix, os.path.basename(fpath_name_pairs[n_figs][0]))

                    # str_incl += r"\includegraphics[height=%.2f\textheight]{%s} & " % (hcoeff,incl)
                    str_incl += rf"\includegraphics[width={wcoeff:.3f}\textwidth]{{{incl}}} & "

                    label = re.sub("_", r"\_", fpath_name_pairs[n_figs][1]); label = re.sub(r"\.\w\w\w", "", label)
                    str_labels += "{\\scriptsize " + prefix + r"%s" % label + "} &"

               # exit inner loop
                n_figs += 1
                if n_figs == len(fpath_name_pairs):
                    break
           # exit outer loop
            if n_figs == len(fpath_name_pairs):
                    break

        # close latex tabular
        str += r"\end{tabular}" + "\n"
        str += r"\end{center}"  + "\n"
        str += r"\caption{{\bf %s}}" % caption; str += "\n"
        str += r"\label{%s}" % tex_label + "\n"
        str += r"\end{figure}" + "\n"

        return str

    #  fmt="%.2f" : 2 digits; fmt="%.3e" : scientific notation
    @staticmethod
    def tabular(cols_names, rows_names, values, fmt="%.2f"):
        (n,d) = values.shape
        assert(len(rows_names) == n)
        assert(len(cols_names) == d)

        # template
        clr = ["|l|"] + ["r"] * d + ["|"]
        mixed = ''.join(clr)
        tex = r"\begin{tabular}{%s}" % mixed + "\n"
        tex += r"\hline" + "\n"

        # name of variables
        seps = [" & "] * d
        mixed = [item for pair in zip(seps, cols_names) for item in pair]
        tex += ' '.join(mixed) + r"\\" + "\n"
        tex += r"\hline" + "\n"

        # table itself
        for i in range(0,n):
            # row_values = [("%.3e" % r)  for r in values[i,:]]
            row_values = [fmt % r for r in values[i, :]]

            mixed = [item for pair in zip(seps, row_values) for item in pair]
            tex += rows_names[i]  + ' '.join(mixed) + r"\\" + "\n"
        tex += r"\hline" + "\n"
        tex += r"\end{tabular}" + "\n"
        return tex

    @staticmethod
    def table_from_tabular(table, caption, label):
        tex = r"\begin{table}[htb]" + "\n"
        tex += r"\begin{center}"  + "\n"
        tex += table + "\n"
        tex += r"\end{center}"  + "\n"
        tex += r"\caption{{\bf %s}}" % caption; tex += "\n"
        tex += r"\label{%s}" % label + "\n"
        tex += r"\end{table}"  + "\n"
        return tex

    # used to be: tabular_in_table
    @staticmethod
    def table_from_data(cols_names, rows_names, values, caption, label, fmt="%.2f", minipage=False):
        tex = ""
        if minipage:
            tex += r"\begin{minipage}[t]{.45\linewidth}" + "\n"

        tex += r"\begin{table}[htb]" + "\n"
        tex += r"\begin{center}"  + "\n"
        tex += SBL_pytools_latex.tabular(cols_names, rows_names, values, fmt)
        tex += r"\end{center}"  + "\n"
        tex += r"\caption{{\bf %s}}" % caption; tex += "\n"
        tex += r"\label{%s}" % label + "\n"
        tex += r"\end{table}"  + "\n"

        if minipage:
            tex += r"\end{minipage}" + "\n"

        return tex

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


import re  #regular expressions
import sys #misc system
import os
import pdb
import shutil # python 3 only

import matplotlib.pyplot as plt
import matplotlib.image as mplimg


def find_file_in_output_directory(suffix, odir):
    cmd = "find %s -name \"*%s\"" % (odir,suffix)
    return os.popen(cmd).readlines()[0].rstrip()

def convert_eps_to_png(ifname, osize):
    ofname = re.sub(".eps", ".png", ifname)
    os.system( ("convert %s %s" % (ifname, ofname)))
    #cmd = "gs -sDEVICE=png16m -r%s -dFirstPage=1 -dLastPage=1 -dNOPAUSE -dBATCH -sOutputFile=%s %s"  % (osize, ofname,ifname)
    #os.system( cmd )
    return ofname

def convert_pdf_to_png(ifname, osize):
    ofname = re.sub(".pdf", ".png", ifname)
    # os.system( ("convert %s %s" % (ifname, ofname)))
    cmd = "gs -sDEVICE=png16m -r%s -dFirstPage=1 -dLastPage=1 -dNOPAUSE -dBATCH -sOutputFile=%s %s"  % (osize, ofname,ifname)
    os.system( cmd )
    return ofname

def show_eps_file(eps_file, osize):
    plt.imshow( mplimg.imread( convert_eps_to_png(eps_file, osize) ) )

def show_pdf_file(pdf_file):
    plt.imshow( mplimg.imread( convert_eps_to_png(pdf_file, osize) ) )

def show_image(img):
    plt.imshow( mplimg.imread(img) )

# find file with suffix, convert, and return image file
def find_and_convert(suffix, odir, osize):
   cmd = "find %s -name \"*%s\"" % (odir,suffix)
   files = os.popen(cmd).readlines()
   if len(files)==1:
       ifname = files[0].rstrip()
   else:
       sys.exit("Too many files ",len(files))

   # just return filename
   if re.search(".png", ifname):
       return ifname
   # convert and return
   if re.search(".eps", ifname):
       return convert_eps_to_png(ifname, osize)
    # convert and return
   elif re.search(".pdf", ifname):
       return convert_pdf_to_png(ifname, osize)

def show_row_n_images(images, size):
    n = len(images)# num figs in the table
    fig, ax = plt.subplots(1, n, figsize=(size,size))

    for i in range(0,n):
        ax[i].set_xticks([]); ax[i].set_yticks([])

        ax[i].imshow( mplimg.imread( images[i] ) )
    print("Figs displayed")



def find_and_show_images(suffix, odir, osize):
    cmd = "find %s -name \"*%s\"" % (odir,suffix)
    lines = os.popen(cmd).readlines()
    images = [line.rstrip() for line in lines]
    plot_row_n_images(images, osize)



def show_log_file(odir):
    #find the log file and display log file
    cmd = "find %s -name *log.txt" % odir
    lines = os.popen(cmd).readlines()
    if len(lines) > 0:
        lfname = lines[0].rstrip()
        print("Log file is:", lfname)
        log = open(lfname).readlines()
        for line in log:         print(line.rstrip())

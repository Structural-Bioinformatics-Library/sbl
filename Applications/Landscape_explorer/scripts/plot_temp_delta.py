#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re

def plot_one_stat(directory, start_number, stat_name, smoothing):

    #loading stats
    stat_values = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_stat = re.search(r'.*start_%d_.*_%s.txt' % (start_number, stat_name), filename)
            if rem_stat:
                stat_values.append([])
                fp_stats = open(os.path.join(directory, filename), "r")
                for line in fp_stats:
                    stat_values[-1].append(float(line))


    #what is maximal amount of stat values ?
    max_number_of_stat_values = 0
    for i in range(len(stat_values)):
        if len(stat_values[i]) > max_number_of_stat_values:
            max_number_of_stat_values = len(stat_values[i])

    min_stat = 0
    max_stat = 0
    for i in range(len(stat_values)):
        if min_stat == 0 or min_stat > min(stat_values[i]):
            min_stat = min(stat_values[i])
        if max_stat == 0 or max_stat < max(stat_values[i]):
            max_stat = max(stat_values[i])

    #setting up R object for stat values
    rcommand1 = "pdf(\"%s_%d_%s.pdf\")" % (os.path.basename(directory), start_number, stat_name)
    robjects.r(rcommand1)
    robjects.r("par(ps=10)")
    for i in range(len(stat_values)):
        stat_x_R = robjects.FloatVector(range(len(stat_values[i])))
        stat_y_R = robjects.FloatVector(stat_values[i])
        robjects.globalenv["nb_samples_%d" % i] = stat_x_R
        robjects.globalenv["%s_%d" % (stat_name, i)] = stat_y_R
        if smoothing > 0:
            string_plot = "y.loess <- loess(%s_%d ~ nb_samples_%d, span=%.2f, data.frame(x=nb_samples_%d, y=%s_%d))\n" % (stat_name, i, i, smoothing, i, stat_name, i)
            string_plot += "y.predict <- predict(y.loess, data.frame(x=nb_samples_%d))\n" % (i)
            string_plot += "plot(nb_samples_%d,y.predict, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, i+1, max_number_of_stat_values, min_stat, max_stat)
        else:
            string_plot = "plot(nb_samples_%d,%s_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, stat_name, i, i+1, max_number_of_stat_values, min_stat, max_stat)
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")

def plot_all_starts(directory, with_energies, smoothing):

    #detect the starts
    starts = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_delta = re.search(r'.*start_(\d+)_.*_deltas.txt', filename)
            if rem_delta:
                starts.append(int(rem_delta.group(1)))
        
    #plot for each start
    for start_number in sorted(set(starts)):
        plot_one_stat(directory, start_number, "deltas", smoothing)
        plot_one_stat(directory, start_number, "temperatures", smoothing)
        plot_one_stat(directory, start_number, "energies", smoothing)
        robjects.r("dev.off()")
     

    #output on the screen the latex for including all the produced graphics
    if with_energies:
        for start_number in sorted(set(starts)):
            print "\\begin{figure}[H]"
            print "\\centerline{\\includegraphics[height=0.3\\paperheight]{%s_%d_energies}}" % (os.path.basename(directory), start_number)
            print "\\centerline{\\includegraphics[width=0.3\\paperheight]{%s_%d_deltas}}" % (os.path.basename(directory), start_number)
            print "\\centerline{\\includegraphics[width=0.3\\paperheight]{%s_%d_temperatures}}" % (os.path.basename(directory), start_number)
            caption = "\\caption{Evolution of energy (top), delta (middle) and temperature (bottom) for %s, start point %d}" % (os.path.basename(directory), start_number)
            print caption
            print "\\end{figure}"
            print "\\newpage"
    else:
        #output on the screen the latex for including all the produced graphics                            
        print "\\begin{figure}[H]"
        caption = "\\caption{Evolution of delta (left) and temperature (right) for %s, start point being (from top to bottom): " % (os.path.basename(directory))

        for start_number in sorted(set(starts)):
            print "\\centerline{\\includegraphics[width=0.5\\linewidth]{%s_%d_deltas}\\hfill\\includegraphics[height=0.5\\linewidth]{%s_%d_temperatures}}" % (os.path.basename(directory), start_number, os.path.basename(directory), start_number)
            caption += " %d" % start_number
        print caption + "}"
        print "\\end{figure}"
        print "\\newpage"  

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")
parser.add_option("--with-energies", dest="with_energies", action="store_true", help="Print also energies evolution (huge files)")
parser.add_option("--smoothing", dest="smoothing", type="float", default=-1., help="Smooth the curves with a factor > 0 (higher it is, smoother it is)")


(options, args) = parser.parse_args()
plot_all_starts(options.directory, options.with_energies, options.smoothing)

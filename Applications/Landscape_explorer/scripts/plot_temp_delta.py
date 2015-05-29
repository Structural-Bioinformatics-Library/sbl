#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re

def plot_one_stat(directory, start_number, stat_name):

    #loading stats
    stat_values = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_stat = re.search(r'.*start_%d_.*__%s.txt' % (start_number, stat_name), filename)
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
        robjects.globalenv["time_%d" % i] = stat_x_R
        robjects.globalenv["%s_%d" % (stat_name, i)] = stat_y_R
        string_plot = "plot(time_%d,%s_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, stat_name, i, i+1, max_number_of_stat_values, min_stat, max_stat)
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")

def plot_all_starts(directory):

    #detect the starts
    starts = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_delta = re.search(r'.*start_(\d+)_.*__deltas.ps', filename)
            if rem_delta:
                starts.append(int(rem_delta.group(1)))
        
    #plot for each start
    for start_number in sorted(set(starts)):
        plot_one_stat(directory, start_number, "deltas")
        plot_one_stat(directory, start_number, "temperatures")
        plot_one_stat(directory, start_number, "energies")
        robjects.r("dev.off()")
        
    #output on the screen the latex for including all the produced graphics
    print "\\begin{figure}[H]"
    caption = "\\caption{Evolution of energy (left), delta (middle) and temperature (right) for %s; from top to bottom, the start point is :" % os.path.basename(directory)
    for start_number in sorted(set(starts)):
        print "\\centerline{\\includegraphics[width=0.3\\linewidth]{%s_%d_energies}\\hfill\\includegraphics[width=0.3\\linewidth]{%s_%d_deltas}\\hfill\\includegraphics[width=0.3\\linewidth]{%s_%d_temperatures}}" % (os.path.basename(directory), start_number, os.path.basename(directory), start_number, os.path.basename(directory), start_number)
        caption += "%d " % start_number
    caption += "}"
    print caption
    print "\\end{figure}"
    print "\\newpage"
    

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")

(options, args) = parser.parse_args()
plot_all_starts(options.directory)

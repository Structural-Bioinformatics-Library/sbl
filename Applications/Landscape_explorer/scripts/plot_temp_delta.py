#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re
from Latex_reporter import *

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
    report = Latex_reporter("%s_statistics.tex" % (os.path.basename(directory)))
    section = report.add_section(os.path.basename(directory), "section-label", "%s_statistics.tex" % (os.path.basename(directory)))
    if with_energies:
        for start_number in sorted(set(starts)):
            page = section.add_page()
            figure = page.add_figure("Evolution of Energy of %s for start %d" % (os.path.basename(directory), start_number), "", "fig-%d-energy" % start_number)
            figure.add_row(["%s_%d_energies" % (os.path.basename(directory), start_number)])
            page = section.add_page()
            figure = page.add_figure("Evolution of Delta of %s for start %d" % (os.path.basename(directory), start_number), "", "fig-%d-delta" % start_number)
            figure.add_row(["%s_%d_deltas" % (os.path.basename(directory), start_number)])
            page = section.add_page()
            figure = page.add_figure("Evolution of Temperature of %s for start %d" % (os.path.basename(directory), start_number), "", "fig-%d-temperature" % start_number)
            figure.add_row(["%s_%d_temperatures" % (os.path.basename(directory), start_number)])
    else:
        #output on the screen the latex for including all the produced graphics 
        page = section.add_page()
        for start_number in sorted(set(starts)):
            figure = page.add_figure("Evolution of Delta and Temperature of %s for start %d" % (os.path.basename(directory), start_number), "{\\bf Top}: delta; {\\bf Bottom}: temperature", "fig-%d" % start_number)
            figure.add_row(["%s_%d_deltas" % (os.path.basename(directory), start_number), "%s_%d_temperatures" % (os.path.basename(directory), start_number)])

    report.run()

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")
parser.add_option("--with-energies", dest="with_energies", action="store_true", help="Print also energies evolution (huge files)")
parser.add_option("--smoothing", dest="smoothing", type="float", default=-1., help="Smooth the curves with a factor > 0 (higher it is, smoother it is)")

Latex_reporter.add_program_options(parser)

(options, args) = parser.parse_args()
plot_all_starts(options.directory, options.with_energies, options.smoothing)

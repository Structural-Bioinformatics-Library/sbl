#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re

def plot_one(directory, start_number):

    #loading deltas
    deltas = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_delta = re.search(r'.*start_%d_.*__deltas.txt' % start_number, filename)
            if rem_delta:
                deltas.append([])
                fp_deltas = open(os.path.join(directory, filename), "r")
                for line in fp_deltas:
                    deltas[-1].append(float(line))


    #what is maximal amount of delta ?
    max_number_of_delta = 0
    for i in range(len(deltas)):
        if len(deltas[i]) > max_number_of_delta:
            max_number_of_delta = len(deltas[i])

    min_delta = 0
    max_delta = 0
    for i in range(len(deltas)):
        if min_delta == 0 or min_delta > min(deltas[i]):
            min_delta = min(deltas[i])
        if max_delta == 0 or max_delta < max(deltas[i]):
            max_delta = max(deltas[i])


    #setting up R object for deltas
    rcommand1 = "pdf(\"%s_%d_deltas.pdf\")" % (os.path.basename(directory), start_number)
    robjects.r(rcommand1)
    robjects.r("par(ps=10)")
    for i in range(len(deltas)):
        delta_x_R = robjects.FloatVector(range(len(deltas[i])))
        delta_y_R = robjects.FloatVector(deltas[i])
        robjects.globalenv["time_%d" % i] = delta_x_R
        robjects.globalenv["delta_%d" % i] = delta_y_R
        string_plot = "plot(time_%d,delta_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, i, i+1, max_number_of_delta, min_delta, max_delta)
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")




    #loading temps                                                                                         
    temps = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            rem_temp = re.search(r'.*start_%d_.*__temperatures.txt' % start_number, filename)
            if rem_temp:
                temps.append([])
                fp_temps = open(os.path.join(directory, filename), "r")
                for line in fp_temps:
                    temps[-1].append(float(line))

    #what is maximal amount of temp ?
    max_number_of_temp = 0
    for i in range(len(temps)):
        if len(temps[i]) > max_number_of_temp:
            max_number_of_temp = len(temps[i])

    min_temp = 0
    max_temp = 0
    for i in range(len(temps)):
        if min_temp == 0 or min_temp > min(temps[i]):
            min_temp = min(temps[i])
        if max_temp == 0 or max_temp < max(temps[i]):
            max_temp = max(temps[i])


    #setting up R object for temps
    rcommand1 = "pdf(\"%s_%d_temperatures.pdf\")" % (os.path.basename(directory), start_number)
    robjects.r(rcommand1)
    robjects.r("par(ps=10)")
    for i in range(len(temps)):
        temp_x_R = robjects.FloatVector(range(len(temps[i])))
        temp_y_R = robjects.FloatVector(temps[i])
        robjects.globalenv["time_%d" % i] = temp_x_R
        robjects.globalenv["temp_%d" % i] = temp_y_R
        string_plot = "plot(time_%d,temp_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%.2f, %.2f))\n" % (i, i, i+1, max_number_of_temp, min_temp, max_temp)
        robjects.r(string_plot)
        robjects.r("par(new=TRUE)")
    robjects.r("dev.off()")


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
        plot_one(directory, start_number)
        
    #output on the screen the latex for including all the produced graphics
    print "\\begin{figure}[H]"
    caption = "\\caption{Evolution of delta (left) and temperature (right) for %s; from top to bottom, the start point is :" % os.path.basename(directory)
    for start_number in sorted(set(starts)):
        print "\\centerline{\\includegraphics[height=%.2fcm]{%s_%d_deltas}\\hfill\\includegraphics[height=%.2fcm]{%s_%d_temperatures}}" % (20./len(sorted(set(starts))), os.path.basename(directory), start_number, 20./len(sorted(set(starts))), os.path.basename(directory), start_number)
        caption += "%d " % start_number
    caption += "}"
    print caption
    print "\\end{figure}"
    print "\\newpage"
    

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")

(options, args) = parser.parse_args()
plot_all_starts(options.directory)

#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")

(options, args) = parser.parse_args()

#loading deltas
deltas = []
for filename in os.listdir(options.directory):
    if os.path.isfile(os.path.join(options.directory, filename)):
        rem_delta = re.search(r'.*__deltas.ps', filename)
        if rem_delta:
            deltas.append([])
            fp_deltas = open(os.path.join(options.directory, filename), "r")
            for line in fp_deltas:
                deltas[-1].append(float(line))

#loading temps                                                                                         
temps = []
for filename in os.listdir(options.directory):
    if os.path.isfile(os.path.join(options.directory, filename)):
        rem_temp = re.search(r'.*__temperatures.ps', filename)
        if rem_temp:
            temps.append([])
            fp_temps = open(os.path.join(options.directory, filename), "r")
            for line in fp_temps:
                temps[-1].append(float(line))

 
#make the data frame for deltas


#setting up R object for deltas
rcommand1 = "pdf(\"deltas.pdf\")"
robjects.r(rcommand1)
robjects.r("par(ps=10)")
for i in range(len(deltas)):
    delta_x_R = robjects.FloatVector(range(len(deltas[i])))
    delta_y_R = robjects.FloatVector(deltas[i])
    robjects.globalenv["time_%d" % i] = delta_x_R
    robjects.globalenv["delta_%d" % i] = delta_y_R
    string_plot = "plot(time_%d,delta_%d, pch=4, col = %d)\n" % (i, i, i+1)
    robjects.r(string_plot)
    string_plot = "lines(time_%d,delta_%d, col = %d)\n" % (i, i, i+1)
    robjects.r(string_plot)
    robjects.r("par(new=TRUE)")
robjects.r("dev.off()")

#setting up R object for temps                                                                        
rcommand1 = "pdf(\"temps.pdf\")"
robjects.r(rcommand1)
robjects.r("par(ps=10)")
for i in range(len(temps)):
    temp_x_R = robjects.FloatVector(range(len(temps[i])))
    temp_y_R = robjects.FloatVector(temps[i])
    robjects.globalenv["time_%d" % i] = temp_x_R
    robjects.globalenv["temp_%d" % i] = temp_y_R
    string_plot = "plot(time_%d,temp_%d, pch=4, col = %d)\n" % (i, i, i+1)
    robjects.r(string_plot)
    string_plot = "lines(time_%d,temp_%d, col = %d)\n" % (i, i, i+1)
    robjects.r(string_plot)
    robjects.r("par(new=TRUE)")
robjects.r("dev.off()")



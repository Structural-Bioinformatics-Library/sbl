#!/usr/bin/python


from optparse import OptionParser
import rpy2.robjects as robjects
import os
import re

parser = OptionParser()

parser.add_option("--directory", dest="directory", type="string", help="Directory containing all the files with the delta and temp values")
parser.add_option("--start-number", dest="start_number", type="int", help="Number of the start to consider")

(options, args) = parser.parse_args()

#loading deltas
deltas = []
for filename in os.listdir(options.directory):
    if os.path.isfile(os.path.join(options.directory, filename)):
        rem_delta = re.search(r'.*start_%d_.*__deltas.ps' % options.start_number, filename)
        if rem_delta:
            deltas.append([])
            fp_deltas = open(os.path.join(options.directory, filename), "r")
            for line in fp_deltas:
                deltas[-1].append(float(line))

#loading temps                                                                                         
temps = []
for filename in os.listdir(options.directory):
    if os.path.isfile(os.path.join(options.directory, filename)):
        rem_temp = re.search(r'.*start_%d_.*__temps.ps' % options.start_number, filename)
        if rem_temp:
            temps.append([])
            fp_temps = open(os.path.join(options.directory, filename), "r")
            for line in fp_temps:
                temps[-1].append(float(line))

 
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
rcommand1 = "pdf(\"deltas.pdf\")"
robjects.r(rcommand1)
robjects.r("par(ps=10)")
for i in range(len(deltas)):
    delta_x_R = robjects.FloatVector(range(len(deltas[i])))
    delta_y_R = robjects.FloatVector(deltas[i])
    robjects.globalenv["time_%d" % i] = delta_x_R
    robjects.globalenv["delta_%d" % i] = delta_y_R
    string_plot = "plot(time_%d,delta_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%d, %d))\n" % (i, i, i+1, max_number_of_delta, min_delta, max_delta)
    robjects.r(string_plot)
    robjects.r("par(new=TRUE)")
robjects.r("dev.off()")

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
rcommand1 = "pdf(\"temps.pdf\")"
robjects.r(rcommand1)
robjects.r("par(ps=10)")
for i in range(len(temps)):
    temp_x_R = robjects.FloatVector(range(len(temps[i])))
    temp_y_R = robjects.FloatVector(temps[i])
    robjects.globalenv["time_%d" % i] = temp_x_R
    robjects.globalenv["temp_%d" % i] = temp_y_R
    string_plot = "plot(time_%d,temp_%d, pch=4, col = %d, type = \"l\", xlim=c(0, %d), ylim=c(%d, %d))\n" % (i, i, i+1, max_number_of_temp, min_temp, max_temp)
    robjects.r(string_plot)
    robjects.r("par(new=TRUE)")
robjects.r("dev.off()")


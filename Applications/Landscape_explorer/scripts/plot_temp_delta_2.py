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

#what is maximal amount of delta ?
max_number_of_delta = 0
for i in range(len(deltas)):
    if len(deltas[i]) > max_number_of_delta:
        max_number_of_delta = len(deltas[i])

for i in range(len(deltas)):
    if len(deltas[i]) < max_number_of_delta:
        last_value = deltas[i][-1]
        for j in range(max_number_of_delta - len(deltas[i])):
            deltas[i].append(last_value)

#import ggplot in R
cmd = "library(ggplot2)\n"
robjects.r(cmd)

#output file name for delta
cmd = "pdf(\"deltas.pdf\")"
robjects.r(cmd)
robjects.r("par(pdf=16)")

#make the data frame of delta
robjects.globalenv["time_delta"] = range(max_number_of_delta)
delta_data_frame = "dfd <- data.frame(time_delta"
for i in range(len(deltas)):
    robjects.globalenv["delta_%d" % i] = deltas[i]
    delta_data_frame += ", delta_%d" % i
delta_data_frame += ")"
print delta_data_frame
robjects.r(delta_data_frame)

#plots using ggplot
cmd = "g <- ggplot(data = dfd, aes(x = time_delta))"
for i in range(len(deltas)):
    cmd += " + geom_line(aes(y=delta_%d), colour=\'red\')" % i
print cmd
robjects.r(cmd)
robjects.r("dev.off()")


"""
#output file name for temp
cmd = "pdf(\"temps.pdf\")"
robjects.r(cmd)
robjects.r("par(pdf=16)")

#loading temps
temps = []
for filename in os.listdir(options.directory):
    if os.path.isfile(os.path.join(options.directory, filename)):
        rem_temp = re.search(r'.*__temps.ps', filename)
        if rem_temp:
            temps.append([])
            fp_temps = open(os.path.join(options.directory, filename), "r")
            for line in fp_temps:
                temps[-1].append(float(line))

#what is maximal amount of temp ?
max_number_of_temp = 0
for i in range(len(temps)):
    if len(temps[i]) > max_number_of_temp:
        max_number_of_temp = len(temps[i])

for i in range(len(temps)):
    if len(temps[i]) < max_number_of_temp:
        last_value = temps[i][-1]
        for j in range(max_number_of_temp - len(temps[i])):
            temps[i].append(last_value)


#make the data frame of temp
robjects.globalenv["time_temp"] = range(max_number_of_temp)
temp_data_frame = "dft <- data.frame(time_temp"
for i in range(len(temps)):
    robjects.globalenv["temp_%d" % i] = temps[i]
    temp_data_frame += ", temp_%d" % i
temp_data_frame += ")"
robjects.r(temp_data_frame)

#plots using ggplot
cmd = "ggplot(dft, aes(time_temp))"
for i in range(len(temps)):
    cmd += "\n + geom_line(aes(y=temp_%d))" % i
robjects.r(cmd)
robjects.r("dev.off()")
"""

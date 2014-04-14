#!/usr/bin/python

import sys
import os
import heapq
import numpy as np
import pylab as plt
from bitstring import BitArray

def get_first_number_from_file_name(fn):
    for s in os.path.splitext(fn)[0].split("_"):
        if s.isdigit():
            return int(s)

def file_accepted(fn):
    return ("txt" in fn and "pdf" not in fn and
            "Code" in fn)

#if len(sys.argv) < 2:
#    sys.exit("Usage: %s data.txt" % sys.argv[0])

#fname = sys.argv[1]

# gain data and code length data have 
# different structures
# gain_data = True
nb_best_kept = 5

best_kept_total = []
data_total = []

#for fname in os.listdir('.') if os.path.isfile(fname) and os.path.splitext(fname)[1] == "txt":
#for fname in ("Code_length_data_2.txt", "Code_length_data_3.txt"):
uflist = os.listdir('.')
fuflist = [f for f in uflist if file_accepted(f)]
flist = sorted(fuflist, key=lambda x: get_first_number_from_file_name(x))
for fname in flist:
    if not os.path.isfile(fname) or not "Code" in fname or "pdf" in fname:
        continue
    print(fname)

    best_kept_file = []
    data_file = []
    data_total.append([])

    fh = open(fname, 'r')    

    for line in fh:
        spl_line = line.strip().split(" ")
        score = float(spl_line[1])
        # if (gain_data):
        #     (from_mask, to_mask) = spl_line[0].split("->")
        #b_from_mask = BitArray(bin=from_mask)
        # b_to_mask = BitArray(bin=to_mask)
        #temp = [b_from_mask, b_to_mask]
        #temp.extend(spl_line[2:])
        #temp = spl_line[2:]
        # else
        mask = BitArray(bin=spl_line[0])
        # temp = [mask]
        # temp.extend(spl_line[1:])
        temp = spl_line[1:]
        l = len(best_kept_file) 

        if l == 0:
            best_kept_file.append(score)
            worst_indx_file = 0
        elif l < nb_best_kept:
            best_kept_file.append(score)
            if score > best_kept_file[worst_indx_file]:
                worst_indx_file = l - 1
        else:
            if score < best_kept_file[worst_indx_file]:
                best_kept_file[worst_indx_file] = score
                worst_indx_file = np.argmax(best_kept_file)
            
        l = len(best_kept_total)     
        if l == 0:
            best_kept_total.append(score)
            worst_indx_total = 0
        elif l < nb_best_kept:
            best_kept_total.append(score)
            if score > best_kept_total[worst_indx_total]:
                worst_indx_total = l - 1
        else:
            if score < best_kept_total[worst_indx_total]:
                best_kept_total[worst_indx_total] = score
                worst_indx_total = np.argmax(best_kept_total)


        # data.append(temp)
        data_total[-1].append(score)
        data_file.append(score)

    fig = plt.figure()
    ax = fig.add_subplot(111)
    ax.hist(data_file)
    fig.savefig("test_" + fname + ".pdf", type="pdf")
    print sorted(best_kept_file)

fig = plt.figure()
ax = fig.add_subplot(111)
ax.hist(data_total)
ax.boxplot(data_total)
fig.savefig("test_all.pdf", type="pdf")
print sorted(best_kept_total)

fh.close()

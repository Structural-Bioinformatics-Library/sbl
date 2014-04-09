#!/usr/bin/python

import sys

if len(sys.argv) < 2:
    sys.exit("Usage: %s file.fa"% sys.argv[0])
    
max_len = 0;

with open(sys.argv[1], "r") as ifh:
    with open ("lengths.txt", "w") as ofh:
        for line in ifh:
            sline = line.strip()
            # ignore empty lines
            if sline == "" or sline[0] == ">":
                continue
            ofh.write(str(len(sline)) + "\n")
            #if len(sline) > max_len:
            #    max_len = len(sline)
#print(max_len)

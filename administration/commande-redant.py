#! /usr/bin/python

import re  #regular expressions 
import pdb

#jour-date 16.03.2016
#jour-tag I D M-b M-f M-i
#jour-desc <seqan> <alignments> <Morse> <sse> <doc-annotations>

lines = open("todolist-general.txt").readlines()
#lines = open("toto.txt").readlines()

i = 0; nb = 0
while(i<len(lines)):
    line=lines[i]
    if re.search("jour-date", line):
        print line,lines[i+1],lines[i+2]
        i = i+3; nb = nb+1 ; print "\n"
    else: i = i+1
print "Nb of days:",nb

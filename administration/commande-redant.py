#! /usr/bin/python

import re  #regular expressions 

#jour-date 16.03.2016
#jour-tag I D M-b M-f M-i
#jour-desc <seqan> <alignments> <Morse> <sse> <doc-annotations>

lines = open("todolist-general.txt").read()
for block in lines.split("jour-date"):
    lines = block.split()
    line1 = lines[0]
    line2 = lines[1]
    line3 = lines[2]

    print line1,"\n",line2,"\n",line3,"\n"

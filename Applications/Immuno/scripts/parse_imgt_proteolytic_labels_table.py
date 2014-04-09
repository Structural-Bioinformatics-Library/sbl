#!/usr/bin/env python

import sys
import re
## extract information from the table at
# http://imgt.org/IMGTScientificChart/SequenceDescription/IMGT3Dkeywords.html#Ipf

if len(sys.argv) < 2:
    sys.exit("Please provide an input file")

cur_line_nb = 0
re_within_tags = re.compile(".*>([^<]+)<")
temp_pair = ""
state = 0

with open(sys.argv[1], "r") as fhi:
    with open("imgt_table.out", "w") as fho:
        for line in fhi:
            if re.match("[ \t]*<tr>.*", line) :
                if cur_line_nb >= 12 and state == 1 :
                    cur_line_nb = 0
                elif cur_line_nb >= 7 and state == 0:
                    cur_line_nb = 0

            elif cur_line_nb == 3:
                if re.match('.*rowspan="2".*', line):
                    fho.write("\ntwo\n")
                    state = 1
                    fho.write(re_within_tags.match(line).group(1) + "\n")
                else :
                    fho.write("\none\n")
                    state = 0
                    fho.write(re_within_tags.match(line).group(1) + "\t")

            elif state == 0:
                if cur_line_nb == 4:
                    temp_pair = re_within_tags.match(line).group(1) + "\t"
                elif cur_line_nb == 5:
                    temp_pair += re_within_tags.match(line).group(1) + "\n"
                    fho.write(temp_pair)

            else:
                if cur_line_nb in {4, 9}:
                    temp_pair = re_within_tags.match(line).group(1) + "\t"
                if cur_line_nb in {5, 10}:
                    temp_pair += re_within_tags.match(line).group(1)  + "\n"
                    fho.write(temp_pair)

            cur_line_nb += 1


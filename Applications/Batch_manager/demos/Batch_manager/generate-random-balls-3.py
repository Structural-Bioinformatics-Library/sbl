#! /usr/bin/python3

#Script generating random 3D balls and storing them in a file "balls-3.txt"

import sys
import optparse
import random

parser = optparse.OptionParser()

#parser.add_option("-c", action="store_true", dest="do_cc", default=False, help="Do the cc analysis")
parser.add_option("-n", "--number", dest="number", help="number of 3D balls to generate")
parser.add_option("-m", "--max-radius", dest="max_radius", help="maximal radius of 3D balls")
parser.add_option("-b", "--box-size", dest="box_size", help="size of the bounding box for the centers")

(options, args) = parser.parse_args()

if options.number and options.max_radius and options.box_size:

    random.seed()
    f = open("balls-3.txt", "w")

    for i in range(int(options.number)):
        x = random.uniform(0, float(options.box_size))
        y = random.uniform(0, float(options.box_size))
        z = random.uniform(0, float(options.box_size))
        r = (1 - random.random())*float(options.max_radius)
        f.write("%.2f %.2f %.2f %.2f\n" % (x, y, z, r))
    
    f.close()

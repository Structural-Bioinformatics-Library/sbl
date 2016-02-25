#!/usr/bin/python

import re  #regular expressions 
import sys #misc system
import os
import math
import random
from optparse import OptionParser
import pdb

class Data_generator:

    def __init__(self):
        
        self.__number_of_samples__ = 10000
        self.__sampling_mode__     = "grid" 
        self.__bounding_box__      = 1.
        self.__output_prefix__     = "data"
        self.__dimension__         = 2
        self.__function_model__      = "Gauss6a"

    def __generate_one_sample_grid__(self, index):

        coordinates = []

        grid_size = int(math.floor(math.pow(float(self.__number_of_samples__), 1./float(self.__dimension__))))

        x = float(index % grid_size) / float(grid_size) * self.__bounding_box__ - self.__bounding_box__/2. 
        y = float(index / grid_size) / float(grid_size) * self.__bounding_box__ - self.__bounding_box__/2. 
        coordinates.append(x)
        coordinates.append(y)

        return coordinates

    def __generate_one_sample_random__(self, index):

        coordinates = []
        
        x = random.uniform(-self.__bounding_box__/2., self.__bounding_box__/2)
        y = random.uniform(-self.__bounding_box__/2., self.__bounding_box__/2)
        coordinates.append(x)
        coordinates.append(y)        

        return coordinates

    def __generate_height_from_MullerBrown__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return -200.0*math.exp(-math.pow(x-1.0,2.0)-10.0*y*y)-100.0*math.exp(-x*x-10.0*math.pow(y-0.5, 2.0))-170.0*math.exp(-0.65E1*math.pow(x+0.5,2.0)+11.0*(x+0.5)*(y-0.15E1)-0.65E1*math.pow(y-0.15E1,2.0))+15.0*math.exp(0.7*math.pow(x+1.0,2.0)+0.6*(x+1.0)*(y-1.0)+0.7*math.pow(y-1.0,2.0))

    def __generate_height_from_Rastrigin__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return 20.0*x*x-200.0*math.cos(2.0*0.3141592653589793E1*x)+20.0*y*y-200.0*math.cos(2.0*0.3141592653589793E1*y)

    def __generate_height_from_Himmelblau__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return math.pow(x*x+y-11.0,2.0) + math.pow(y*y+x-7.0,2.0)

    def __generate_height_from_Gauss6a__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return math.exp(-math.pow(x-25.0,2.0)/2.0+math.pow(y-17.0,2.0)/6.0)/0.3141592653589793E1/20.0-math.exp(-math.pow(x-25.0,2.0)/16.0+math.pow(y-10.0,2.0)/20.0)/0.3141592653589793E1/24.0-math.exp(-math.pow(x-25.0,2.0)/20.0+math.pow(y-20.0,2.0)/16.0)/0.3141592653589793E1/16.0-math.exp(-math.pow(x-20.0,2.0)/2.0+math.pow(y-25.0,2.0)/6.0)/0.3141592653589793E1/6.0+math.exp(-math.pow(x-30.0,2.0)/6.0+math.pow(y-19.0,2.0)/4.0)/0.3141592653589793E1/12.0+math.exp(-math.pow(x-20.0,2.0)/10.0+math.pow(y-22.0,2.0)/4.0)/0.3141592653589793E1/20.0

    def __generate_height_from_Gauss6b__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return math.exp(-math.pow(x-25.0,2.0)/2.0+math.pow(y-17.0,2.0)/6.0)/0.3141592653589793E1/20.0-math.exp(-math.pow(x-25.0,2.0)/16.0+math.pow(y-10.0,2.0)/20.0)/0.3141592653589793E1/24.0-math.exp(-math.pow(x-25.0,2.0)/20.0+math.pow(y-20.0,2.0)/16.0)/0.3141592653589793E1/16.0-math.exp(-math.pow(x-20.0,2.0)/2.0+math.pow(y-25.0,2.0)/6.0)/0.3141592653589793E1/6.0+math.exp(-math.pow(x-30.0,2.0)/6.0+math.pow(y-19.0,2.0)/4.0)/0.3141592653589793E1/12.0+math.exp(-math.pow(x-20.0,2.0)/4.0+math.pow(y-17.0,2.0)/10.0)/0.3141592653589793E1/20.0

    def __generate_height_from_Peaks__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return 3.0*math.pow(1.0-x,2.0)*math.exp(-x*x-math.pow(y+1.0,2.0))-10.0*(x/5.0-x*x*x-y*y*y*y*y)*math.exp(-x*x-y*y)-math.exp(-math.pow(x+1.0,2.0)-y*y)/3.0;


    def __generate_height_from_PeaksE__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return 3.0*math.pow(1.0-x,2.0)*math.exp(-x*x-math.pow(y+1.0,2.0))-math.exp(-math.pow(x+1.0,2.0)-y*y)/3.0-10.0*(x/5.0-x*x*x-y*y*y*y*y)*math.exp(-x*x-y*y)-math.pow(x-1.0/4.0,3.0)*math.exp(-math.pow(x-2.0,2.0)-y*y)/2.0;


    def __generate_height_from_MonkeySaddle__(self, coordinates):

        x = coordinates[0]
        y = coordinates[1]
        return x*x*x-3.0*x*y*y

    def __generate_height__(self, coordinates):

        if self.__function_model__ in "MullerBrown" and "MullerBrown" in self.__function_model__:
            return self.__generate_height_from_MullerBrown__(coordinates)
        elif self.__function_model__ in "Rastrigin" and "Rastrigin" in self.__function_model__:
            return self.__generate_height_from_Rastrigin__(coordinates)
        elif self.__function_model__ in "Himmelblau" and "Himmelblau" in self.__function_model__:
            return self.__generate_height_from_Himmelblau__(coordinates)
        elif self.__function_model__ in "Gauss6a" and "Gauss6a" in self.__function_model__:
            return self.__generate_height_from_Gauss6a__(coordinates)
        elif self.__function_model__ in "Gauss6b" and "Gauss6b" in self.__function_model__:
            return self.__generate_height_from_Gauss6b__(coordinates)
        elif self.__function_model__ in "Peaks" and "Peaks" in self.__function_model__:
            return self.__generate_height_from_Peaks__(coordinates)
        elif self.__function_model__ in "PeaksE" and "PeaksE" in self.__function_model__:
            return self.__generate_height_from_PeaksE__(coordinates)
        elif self.__function_model__ in "MonkeySaddle" and "MonkeySaddle" in self.__function_model__:
            return self.__generate_height_from_MonkeySaddle__(coordinates)
        


    def __generate_one_sample__(self, index, out_points, out_heights):

        if   self.__sampling_mode__ in "grid" and "grid" in self.__sampling_mode__:
            coordinates = self.__generate_one_sample_grid__(index)
        elif self.__sampling_mode__ in "rand" and "rand" in self.__sampling_mode__:
            coordinates = self.__generate_one_sample_random__(index)
        else:
            return False

        out_points.write("%d" % len(coordinates))
        for x in coordinates:
            out_points.write(" %.5f" % x)
        out_points.write("\n")


        height = self.__generate_height__(coordinates)

        out_heights.write("%.5f\n" % height)

        return True;

    def set_number_of_samples(self, number_of_samples):

         self.__number_of_samples__ = number_of_samples

    def set_sampling_mode(self, sampling_mode):

         self.__sampling_mode__ = sampling_mode

    def set_bounding_box(self, bounding_box):

         self.__bounding_box__ = bounding_box

    def set_function_model(self, function_model):

         self.__function_model__ = function_model

    def set_output_prefix(self, output_prefix):

         self.__output_prefix__ = output_prefix


    def run(self):

        out_points  = open(self.__output_prefix__ + "_points.txt", "w")
        out_heights = open(self.__output_prefix__ + "_heights.txt", "w")

        for i in range(self.__number_of_samples__):
            if not self.__generate_one_sample__(i, out_points, out_heights):
                exit("Problem while generating samples")

        out_points.close()
        out_heights.close()

# main
#i################################################################################

parser = OptionParser()
parser.add_option("-n", dest="number_of_samples", type="int", default=10000, help="Number of samples to generate")
parser.add_option("-s", dest="sampling_mode", type="string", default="grid", help="Mode of sampling: could be grid or rand")
parser.add_option("-b", dest="bounding_box", type="float", default=1., help="Size of the bounding box where samples are generated")
parser.add_option("-f", dest="function_model", type="string", default="Gauss6a", help="Model for the height: could be Gauss6a, Gauss6b, MonkeySaddle, Peaks, PeaksE, Rastrigin Himmelblau, MullerBrown")
parser.add_option("-o", dest="output_prefix", type="string", default="data", help="Prefix for the files containing the generated data")


(options, args) = parser.parse_args()

generator = Data_generator()
generator.set_number_of_samples(options.number_of_samples)
generator.set_sampling_mode(options.sampling_mode)
generator.set_bounding_box(options.bounding_box)
generator.set_function_model(options.function_model)
generator.set_output_prefix(options.output_prefix)

generator.run()

import re  #regular expressions 
import sys #misc system
import os
import math
import random
import pdb

class Samples_2_generator:
    
    __number_of_samples__ = 10000
    __sampling_mode__     = "grid" 
    __bounding_box__      = 1.
    __dimension__         = 2
    __function_model__    = "None"

    def __generate_one_sample_grid__(self, index):

        coordinates = []

        grid_size = int(math.floor(math.pow(float(Samples_2_generator.__number_of_samples__), 1./float(Samples_2_generator.__dimension__))))

        x = float(index % grid_size) / float(grid_size) * Samples_2_generator.__bounding_box__ - Samples_2_generator.__bounding_box__/2. 
        y = float(index / grid_size) / float(grid_size) * Samples_2_generator.__bounding_box__ - Samples_2_generator.__bounding_box__/2. 
        coordinates.append(x)
        coordinates.append(y)

        return coordinates

    def __generate_one_sample_random__(self, index):

        coordinates = []
        
        x = random.uniform(-Samples_2_generator.__bounding_box__/2., Samples_2_generator.__bounding_box__/2)
        y = random.uniform(-Samples_2_generator.__bounding_box__/2., Samples_2_generator.__bounding_box__/2)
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

        if Samples_2_generator.__function_model__ in "MullerBrown" and "MullerBrown" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_MullerBrown__(coordinates)
        elif Samples_2_generator.__function_model__ in "Rastrigin" and "Rastrigin" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_Rastrigin__(coordinates)
        elif Samples_2_generator.__function_model__ in "Himmelblau" and "Himmelblau" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_Himmelblau__(coordinates)
        elif Samples_2_generator.__function_model__ in "Gauss6a" and "Gauss6a" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_Gauss6a__(coordinates)
        elif Samples_2_generator.__function_model__ in "Gauss6b" and "Gauss6b" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_Gauss6b__(coordinates)
        elif Samples_2_generator.__function_model__ in "Peaks" and "Peaks" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_Peaks__(coordinates)
        elif Samples_2_generator.__function_model__ in "PeaksE" and "PeaksE" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_PeaksE__(coordinates)
        elif Samples_2_generator.__function_model__ in "MonkeySaddle" and "MonkeySaddle" in Samples_2_generator.__function_model__:
            return self.__generate_height_from_MonkeySaddle__(coordinates)
        


    def __generate_one_sample__(self, index, out_points, out_heights):

        if   Samples_2_generator.__sampling_mode__ in "grid" and "grid" in Samples_2_generator.__sampling_mode__:
            coordinates = self.__generate_one_sample_grid__(index)
        elif Samples_2_generator.__sampling_mode__ in "rand" and "rand" in Samples_2_generator.__sampling_mode__:
            coordinates = self.__generate_one_sample_random__(index)
        else:
            return False

        out_points.write("%d" % len(coordinates))
        for x in coordinates:
            out_points.write(" %.5f" % x)
        out_points.write("\n")


        if Samples_2_generator.__function_model__ not in "None" or "None" not in Samples_2_generator.__function_model__:
            height = self.__generate_height__(coordinates)
            out_heights.write("%.5f\n" % height)

        return True;

    @staticmethod
    def add_program_options(parser):

        parser.add_option("--num-samples", dest="number_of_samples", type="int", action = "callback", callback = Samples_2_generator.__set_number_of_samples__, default=10000, help="Number of samples to generate")
        parser.add_option("--sampling-mode", dest="sampling_mode", type="string", action = "callback", callback = Samples_2_generator.__set_sampling_mode__, default="grid", help="Mode of sampling: could be grid or rand")
        parser.add_option("--bounding-box", dest="bounding_box", type="float", action = "callback", callback = Samples_2_generator.__set_bounding_box__, default=1., help="Size of the bounding box where samples are generated")
        parser.add_option("--function-model", dest="function_model", type="string", action = "callback", callback = Samples_2_generator.__set_function_model__, default="None", help="Model for the height: could be None, Gauss6a, Gauss6b, MonkeySaddle, Peaks, PeaksE, Rastrigin Himmelblau, MullerBrown")
   

    @staticmethod
    def __set_number_of_samples__(option, opt_str, value, parser):

         Samples_2_generator.__number_of_samples__ = int(value)

    @staticmethod
    def __set_sampling_mode__(option, opt_str, value, parser):

         Samples_2_generator.__sampling_mode__ = str(value)

    @staticmethod
    def __set_bounding_box__(option, opt_str, value, parser):

         Samples_2_generator.__bounding_box__ = float(value)

    @staticmethod
    def __set_function_model__(option, opt_str, value, parser):

         Samples_2_generator.__function_model__ = str(value)
         

    def run(self, output_prefix = "sampling"):

        out_points  = open(output_prefix + "_points.txt", "w")
        out_heights = ""
        if Samples_2_generator.__function_model__ not in "None" or "None" not in Samples_2_generator.__function_model__:
            out_heights = open(output_prefix + "_heights.txt", "w")

        for i in range(Samples_2_generator.__number_of_samples__):
            if not self.__generate_one_sample__(i, out_points, out_heights):
                exit("Problem while generating samples")

        out_points.close()
        if Samples_2_generator.__function_model__ not in "None" or "None" not in Samples_2_generator.__function_model__:
            out_heights.close()

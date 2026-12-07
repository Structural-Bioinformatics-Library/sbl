import re  #regular expressions 
import sys #misc system
import os
import math
import random
import pdb

class Spheres_d_generator:
    
    __number_of_spheres__ = 10000
    __bounding_box__      = 1.
    __dimension__         = 2
    __mean_radius__       = 1.
    __deviation_radius__  = 0.1

    def __generate_one_sphere_random__(self):

        coordinates = []
        
        for i in range(Spheres_d_generator.__dimension__):
            coordinates.append(random.uniform(-Spheres_d_generator.__bounding_box__/2., Spheres_d_generator.__bounding_box__/2))      

        radius = -1
        while radius <= 0:
            radius = random.uniform(Spheres_d_generator.__mean_radius__ - Spheres_d_generator.__deviation_radius__, Spheres_d_generator.__mean_radius__ + Spheres_d_generator.__deviation_radius__)
        
        return [coordinates, radius]

    @staticmethod
    def add_program_options(parser):

        parser.add_option("--num-spheres", dest="number_of_spheres", type="int", action = "callback", callback = Spheres_d_generator.__set_number_of_spheres__, default=10000, help="Number of spehres to generate. Default -- 10000")
        parser.add_option("--dimension", dest="dimension", type="int", action = "callback", callback = Spheres_d_generator.__set_dimension__, default=2, help="Dimension of the spheres to generate. Default -- 2")
        parser.add_option("--bounding-box", dest="bounding_box", type="float", action = "callback", callback = Spheres_d_generator.__set_bounding_box__, default=1., help="Size of the bounding box where samples are generated. Default -- 1.")
        parser.add_option("--radius-mean", dest="radius_mean", type="float", action = "callback", callback = Spheres_d_generator.__set_mean_radius__, default=1., help="Mean radius of the spheres to generate. Default -- 1")
        parser.add_option("--radius-deviation", dest="radius_deviation", type="float", action = "callback", callback = Spheres_d_generator.__set_deviation_radius__, default=0.1, help="Standard deviation on the radius of the spheres to generate. Default -- 0.1")

    @staticmethod
    def __set_number_of_spheres__(option, opt_str, value, parser):

         Spheres_d_generator.__number_of_spheres__ = int(value)
         
         
    @staticmethod
    def __set_dimension__(option, opt_str, value, parser):

         Spheres_d_generator.__dimension__ = int(value)

    @staticmethod
    def __set_bounding_box__(option, opt_str, value, parser):

         Spheres_d_generator.__bounding_box__ = float(value)

    @staticmethod
    def __set_mean_radius__(option, opt_str, value, parser):

         Spheres_d_generator.__mean_radius__ = float(value)

    @staticmethod
    def __set_deviation_radius__(option, opt_str, value, parser):

         Spheres_d_generator.__deviation_radius__ = float(value)
         

    def run(self, output_prefix = "sampling"):

        out_spheres  = open(output_prefix + "_spheres.txt", "w")

        for i in range(Spheres_d_generator.__number_of_spheres__):
            sphere = self.__generate_one_sphere_random__()
            for x in sphere[0]:
                out_spheres.write("%.5f " % x)
            out_spheres.write("%.5f\n" % sphere[1])
            
        out_spheres.close()

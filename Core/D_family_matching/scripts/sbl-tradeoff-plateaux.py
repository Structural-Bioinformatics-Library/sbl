#! /usr/bin/python

import os
from optparse import OptionParser
import sys
from SBL import Batch_manager
from Batch_manager import *
from SBL import PALSE
from PALSE import *
#for the plots
import matplotlib.pyplot as plt
import matplotlib.patches as patches

results_re = re.compile("D(\d+)")

class Plateaux_computer:

    def __init__(self, dfam_res_directory):
        self.__results__ = dict()
        self.__score_matrix__ = dict()
        self.__plateaux__ = []
        self.__recover_results__(dfam_res_directory)

    def __recover_results__(self, results_dir):
        results = dict()
        for dir in os.walk(results_dir):
            d = results_re.search(dir[0])
            if(d):
                diameter = d.group(1)
                score = self.__PALSE_directory__(dir[0])
                self.__results__[int(diameter)] = score

    def __PALSE_directory__(self, directory):
        database = PALSE_xml_DB()
        database.load_from_directory(directory, ".*.xml")
        best_solution_score = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_database("d_family_matching/solution/best_solution/score", float))
        return best_solution_score[0]

    def __compute_matrix__(self):

        #initialize the matrix
        for d in self.__results__:
            self.__score_matrix__[d] = dict()

        for d1 in self.__results__:
            self.__score_matrix__[d1][d1] = 0
            for d2 in self.__results__:
                if d1 >= d2: continue

                width = d2 - d1

                # we need to get the max in min height in this diameter range
                min_score, max_score = self.__get_range_score_bounds__(d1, d2)
                height = max_score - min_score

                #it will never happen that (w/h == 100)
                #we don't use -float('inf') because it would
                #cause erratic behavior in the DP 
                if(height == 0):
                    self.__score_matrix__[d1][d2] = -100
                else:
                    self.__score_matrix__[d1][d2] = -(width/height)

    def __get_range_score_bounds__(self, d1, d2):

        # we need to get the max in min height in this diameter range
        min_score = self.__results__[d1]
        max_score = self.__results__[d1]
        for d in range(d1, d2+1):
            if(self.__results__[d] > max_score):
                max_score = self.__results__[d]
            if(self.__results__[d] < min_score):
                min_score = self.__results__[d]

        return min_score, max_score

    def compute_plateaux(self):

        #first compute the score matrix
        self.__compute_matrix__()

        rho = []
        #rho(0) = 0
        #rho(1) = 0
        #each solution is a score as well as a list of tuples (the plateaux)
        rho.append([0, []])
        rho.append([0, [[1,1]]])

        for d in self.__score_matrix__:
            #d==1 has already been processed
            if d==1: continue
            #we are inspecting the score for step d of the DP
            min_i = 1
            min_score = 0
            for i in range(0, d):
                score = rho[i][0] + self.__score_matrix__[i+1][d] 
                if score < min_score:
                    min_score = score
                    min_i = i+1

            #append the new solution (keep track of plateaux)
            sol_d = [min_score, rho[min_i-1][1]]
            sol_d[1].append([min_i, d])
            rho.append(sol_d)

        #return the optimal solution
        self.__plateaux__ = rho[len(rho)-1]

    def plot_plateaux(self):
        diameters = [d for d in self.__results__]
        scores = [self.__results__[d] for d in self.__results__]

        fig, ax = plt.subplots(1)
        ax.plot(diameters, scores)

        #these offsets are used to draw rectangles for the plateaux (so that they are centered)
        height_offset = 10 * (max(scores) - min(scores)) / 100
        width_offset = 0.1

        #we want to highlight each plateau by drawing a rectangle around
        for p in self.__plateaux__[1]:
            width = p[1] - p[0]
            min_score, max_score = self.__get_range_score_bounds__(p[0], p[1])
            height = max_score - min_score

            # coordinates of the bottom left corner
            xy = (p[0]-(width_offset/2), self.__results__[p[0]]-(height_offset/2))

            # rectangle to draw
            rect = patches.Rectangle(xy, width+width_offset,height+height_offset,linewidth=1,edgecolor='r',facecolor='none')

            # Add the patch to the Axes
            ax.add_patch(rect)

        plt.show()

parser = OptionParser()

parser.add_option("-r", "--results_dir", dest="results_dir", type="string", help="Results directory")
(options, args) = parser.parse_args()


if not (options.results_dir) :
    sys.exit("You must provide a results directory.")
else:
    plateaux_comp = Plateaux_computer(options.results_dir)
    plateaux_comp.compute_plateaux()
    plateaux_comp.plot_plateaux()

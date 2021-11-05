#! /usr/bin/env python3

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
        self.__contributions__ = [[],[]]
        self.__recover_results__(dfam_res_directory)

    def __recover_results__(self, results_dir):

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
                height = max_score - min_score + 1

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

    def __get_range_score_mean__(self, d1, d2):

        # we need to get the max in min height in this diameter range
        mean_score = 0
        for d in range(d1, d2+1):
            mean_score += self.__results__[d]

        return (mean_score / (d2 + 1 - d1))

    def __compute_plateaux_contribution__(self):

        #the first plateau does not have a contribution
        for i in range(1, len(self.__plateaux__[1])):

            p_i = self.__plateaux__[1][i]
            p_i_minus_1 = self.__plateaux__[1][i-1]

            #the contribution of a plateau is its mean score minus the previous plateau's mean score
            mean_i_minus_1 = self.__get_range_score_mean__(p_i_minus_1[0], p_i_minus_1[1])
            mean_i = self.__get_range_score_mean__(p_i[0], p_i[1])
            contribution = mean_i - mean_i_minus_1

            #we will want to plot the contribution at the middle of the plateau
            x_coord = p_i[0] + ((p_i[1] - p_i[0])/2.0)

            self.__contributions__[0].append(x_coord)
            self.__contributions__[1].append(contribution)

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
            sol_d = [min_score, list(rho[min_i-1][1])]
            sol_d[1].append([min_i, d])
            rho.append(sol_d)

        #return the optimal solution
        self.__plateaux__ = rho[len(rho)-1]

        #compute the plateaux contributions
        self.__compute_plateaux_contribution__()


    def plot_plateaux(self):

        diameters = [d for d in self.__results__]
        scores = [self.__results__[d] for d in self.__results__]
        diameters.insert(0, 0)
        scores.insert(0, 0)

        fig, ax = plt.subplots(1)

        #plot the score vs diameter
        ax.plot(diameters, scores, label=r'$\Phi')
        #plot the contributions
        ax.plot(self.__contributions__[0], self.__contributions__[1], 'D-', label="Plateau contribution")
        #plot vertical lines for reading purposes
        for x in self.__contributions__[0]:
            ax.axvline(x, color='orange', linestyle='--')


        plt.rc('text', usetex=True)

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

        ax.set_xticks(range(0, max(diameters) + 1))
        ax.set_xlabel(r'$D$', fontsize=30)
        ax.set_ylabel(r'$\Phi(D)$', fontsize=30)

        for tick in ax.xaxis.get_major_ticks():
            tick.label.set_fontsize(20)

        for tick in ax.yaxis.get_major_ticks():
            tick.label.set_fontsize(20)

        plt.setp(ax.get_yticklabels()[1], visible=False)    
        plt.setp(ax.get_xticklabels()[0], visible=False)
        ax.grid(True)
        ax.legend(fontsize=30, loc='upper left')
        plt.show()

parser = OptionParser()

parser.add_option("-r", "--results_dir", dest="results_dir", type="string", help="Results directory")
parser.add_option("-p", "--pdf_filename", dest="pdf_filename", type="string", help="Filename to save the plateau plot")
(options, args) = parser.parse_args()


if not (options.results_dir) :
    sys.exit("You must provide a results directory.")
else:
    plateaux_comp = Plateaux_computer(options.results_dir)
    plateaux_comp.compute_plateaux()
    plateaux_comp.plot_plateaux()

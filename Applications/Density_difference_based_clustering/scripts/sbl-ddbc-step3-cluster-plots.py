#!/usr/bin/env python3

# -*- coding: utf-8 -*-
"""
Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
All rights reserved.

This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
to use this file for non-commercial research purposes only.
This file remains at your institution and is not published, distributed,
or otherwise transferred or made available to other than institution employees
and students involved in research under your supervision.

NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE.
PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).

This file is provided "as is" and user undertakes to use the file on its own and entire liability.
Any express or implied warranties, including, but not limited to, the implied warranties of merchantability
and fitness for a particular purpose are disclaimed.

You should have received a copy of the license along with SBL (see LICENSE.txt).
If not, see <http://sbl.inria.fr/license>

Author(s)     : Alix Lhéritier <alix.lheritier@inria.fr>

"""

__author__ = 'alheriti'

##\sbl_add_program_to_Applications{sbl-ddbc-step-3-cluster-plots.py, Density difference based clustering\, step 3:  cluster analysis, Density_difference_based_clustering}

import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib as mp
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import math
import os
import re
import sys
import argparse

class DDBC_step3:

    def __init__(self, options):
        self.options = options
        #print(self.options)

    # By Jake VanderPlas
    # License: BSD-style
    def discrete_cmap(self, N, base_cmap=None):
        """Create an N-bin discrete colormap from the specified input map"""

        # Note that if base_cmap is a string or None, you can simply do
        #    return plt.cm.get_cmap(base_cmap, N)
        # The following works for string, None, or a colormap instance:

        base = plt.cm.get_cmap(base_cmap)
        color_list = base(np.linspace(0, 1, N))
        cmap_name = base.name + str(N)
        return base.from_list(cmap_name, color_list, N)

    ## from stackoverflow : Creative Commons License
    def shifted_color_map(self, cmap, start=0, midpoint=0.5, stop=1.0, name='shiftedcmap'):
        '''
        Function to offset the "center" of a colormap. Useful for
        data with a negative min and positive max and you want the
        middle of the colormap's dynamic range to be at zero

        Input
        -----
          cmap : The matplotlib colormap to be altered
          start : Offset from lowest point in the colormap's range.
              Defaults to 0.0 (no lower ofset). Should be between
              0.0 and `midpoint`.
          midpoint : The new center of the colormap. Defaults to
              0.5 (no shift). Should be between 0.0 and 1.0. In
              general, this should be  1 - vmax/(vmax + abs(vmin))
              For example if your data range from -15.0 to +5.0 and
              you want the center of the colormap at 0.0, `midpoint`
              should be set to  1 - 5/(5 + 15)) or 0.75
          stop : Offset from highets point in the colormap's range.
              Defaults to 1.0 (no upper ofset). Should be between
              `midpoint` and 1.0.
        '''
        cdict = {        'red': [],        'green': [],        'blue': [],        'alpha': []    }

        # regular index to compute the colors
        reg_index = np.linspace(start, stop, 257)

        # shifted index to match the data
        shift_index = np.hstack([
            np.linspace(0.0, midpoint, 128, endpoint=False),
            np.linspace(midpoint, 1.0, 129, endpoint=True)
        ])

        for ri, si in zip(reg_index, shift_index):
            r, g, b, a = cmap(ri)

            cdict['red'].append((si, r, r))
            cdict['green'].append((si, g, g))
            cdict['blue'].append((si, b, b))
            cdict['alpha'].append((si, a, a))

        newcmap = colors.LinearSegmentedColormap(name, cdict)
        plt.register_cmap(cmap=newcmap)

        return newcmap



    def read_CC(self, xmlFname = 'sbl-Morse-theory-based-analyzer-nng-euclid__sublevelsets_connected_components.xml'):

        tree = ET.parse(xmlFname)
        root = tree.getroot()
        basins = root.findall('.//sublevelsets_connected_components/item')
        itemsPerBasin = [ [int(x.text) for x in b.findall('./item')] for b in basins]
        cc = range(len(itemsPerBasin))
        cc = [[c]*len(l) for c,l in zip(cc,itemsPerBasin)]
        cc = [item for sublist in cc for item in sublist]
        indices = [item for sublist in itemsPerBasin for item in sublist]
        indCC = np.column_stack([indices,cc])
        return indCC


    def max_div(self, theta0):
        return -math.log(min(theta0,1-theta0),2)

    #indCC is the object returned by readCC
    #fromZero must be the opposite of --indices-from-1 of sbl-Morse-theory-based-analyzer-nng-euclid.exe
    def make_bar_plot(self, verticesFname, indCC, theta0 , fromZero=True):
        vertices = np.loadtxt(verticesFname)
        n = vertices.shape[0]


        #indCC may not contain all the indices/vertices, so we need to add the missing ones and assign them to cluster N+1
        if indCC.shape[0]<n:
            #full range of indices/vertices
            if fromZero:
                full = set(range(n))
            else:
                full = set(range(1,n+1))
            missing = list(full - set(indCC[:,0]))
            missing = np.column_stack([missing,[max(indCC[:,1])+1]*len(missing)])
            indCC = np.concatenate((indCC,missing))

        indCC = pd.DataFrame(indCC)

        #array version of the full range
        if fromZero:
            full = np.arange(n)
        else:
            full = np.arange(1,n+1)

        vertices = pd.DataFrame(np.column_stack((full,vertices)))
        indCC.columns = ['id','cc']
        vertices.columns = ['id','pop','div']
        indCC = indCC.merge(vertices, on='id')

        summ = indCC.groupby('cc').agg({'cc':'count','pop':'sum','div':'sum'}).rename(columns={'cc':'n_of_cc'})
        summ['div'] /= n
        summ['theta'] = 1. - summ['pop']/summ['n_of_cc']
        summ['width'] = summ['n_of_cc']/n
        summ['left'] = summ['width'].cumsum(axis=0) - summ['width']
        # height is such that area is proportional to JSD contribution
        summ['height'] = summ['div'] / summ['width']
        cmap = plt.cm.get_cmap('bwr_r')
        cmap = self.shifted_color_map(cmap, midpoint=theta0,  name='shiftedcmap')

        #get parent axes
        ax = plt.gca()

        #notice that plt.bar doesn't have an attribute colormap that would simplify things as in scatter plot
        #therefore I have to index myself the colormap to directly pass the colors

        bars = plt.bar(summ['left']+summ['width']/2,height=summ['height'],width=summ['width'],color=cmap(summ['theta']))
        plt.xlabel('clusters (relative size)')
        plt.ylabel('JSD/bar_width')

        #put cluster number on the top of bars
        for ii,rect in enumerate(bars):
            height = rect.get_height()
            plt.text(rect.get_x()+rect.get_width()/2., 1.02*height, '%i'% ii,
                    ha='center', va='bottom')

        maxDiv =  self.max_div(theta0)
        totalDiv = sum(summ['div'])

        plt.plot([0, 1], [maxDiv, maxDiv], 'k-')
        plt.plot([0, 1], [totalDiv, totalDiv], 'k--')

        #this is the way I found to add a color bar since plt.bar doesn't have an attribute colormap
        #make new axes from parent axes
        cax, kw = mp.colorbar.make_axes(ax)
        #put the colorbar inside
        mp.colorbar.ColorbarBase(cax, cmap=cmap, **kw)




    #twoDFname has an index from 0 to n-1 in the first column (used for subsampling)
    def make_2D_colored_plot(self, indCC, twoDFname, fromZero=True):
        points2d = np.loadtxt(twoDFname)
        plt.scatter(points2d[:,1],points2d[:,2], color='gray')

        if not fromZero:
            indCC[:,0] -= 1

        indCC = pd.DataFrame(indCC)
        points2d = pd.DataFrame(points2d)

        indCC = indCC.merge(points2d, how='inner', left_on=0, right_on=0 )

        #colored2dPoints = points2d[indCC[:,0],:]
        N = len(np.unique(indCC.iloc[:,1]))
        if N==1:
            cmap = colors.ListedColormap(['darkblue'])
        else:
            cmap = self.discrete_cmap(N, 'jet')

        plt.scatter(indCC.iloc[:,2],indCC.iloc[:,3],c=indCC.iloc[:,1], cmap=cmap,lw = 0)

        plt.colorbar(ticks=range(N))
        plt.clim(-0.5, N - 0.5)

    #twoDFname has an index from 0 to n-1 in the first column (used for subsampling)
    def make_discrepancy_cumulative_distribution(self, verticesFname):

        filename = os.path.splitext(verticesFname)[0] + ".heightDiv"
        fp = open(filename, "r")

        lines = fp.readlines()
        data = [float(line.rstrip()) for line in lines]

        values, base = np.histogram(data, bins=40)
        #evaluate the cumulative
        cumulative = np.cumsum(values)
        cumulative_ratio = []
        ratio = float(len(data))
        for val in cumulative:
            cumulative_ratio.append(float(val)/ratio)
        # plot the cumulative function
        plt.plot(base[:-1], cumulative_ratio, c='blue')
        plt.ylim([0, 1])

    def run(self):
        ofname_prefix = re.sub(".vertices", "", options.verticesFname)

        indCC = self.read_CC(options.xmlFname)
        plt.figure(1)
        self.make_bar_plot(options.verticesFname, indCC, options.theta0)
        plt.savefig(ofname_prefix + "-step3-bars.png")

        plt.figure(2)
        self.make_discrepancy_cumulative_distribution(options.verticesFname)
        plt.savefig(ofname_prefix + "-step3-discrepancy-cumulative-distribution.png")

        if options.twoDFname is not None:
            plt.figure(3)
            self.make_2D_colored_plot(indCC,options.twoDFname)
            plt.savefig(ofname_prefix + "-step3-2Dembedding-clusters.png")

        if options.view:
            plt.show()

# Parser
#i################################################################################

parser = argparse.ArgumentParser(description='My parser')
parser.add_argument('-f', '--vertices-file', dest='verticesFname', help='Vertices filename generated in step 1 (.vertices file format, see step 1)', default=None)
parser.add_argument('-p', '--2Dpoints-file', dest='twoDFname', help='Optional 2D embedding generated by sbl-ddbc-disc-based-colored-embedding.py  (.2Dpoints file format)', default=None)
parser.add_argument('-c', '--connected-comp-file', dest='xmlFname', help='Connected components filename generated in step 2 (*__sublevelsets_connected_components.xml file format, see step 2) [default: %%default]', default='sbl-Morse-theory-based-analyzer-nng-euclid__sublevelsets_connected_components.xml')
parser.add_argument('-t', '--theta0', dest='theta0', type=float, help='theta0 parameter for the random multiplexer, see step 1 [default: %%default]', default=0.5)
parser.add_argument("-v", action="store_true", dest="view", default=False, help="Show the plots")

options = parser.parse_args()
proj   = DDBC_step3(options)
proj.run()

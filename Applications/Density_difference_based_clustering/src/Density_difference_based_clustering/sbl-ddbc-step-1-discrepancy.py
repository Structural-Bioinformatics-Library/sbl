#!/usr/bin/python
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

##\sbl_add_program_to_Applications{sbl-ddbc-step-1-discrepancy.py, Density difference based clustering\, step 1: discrepancy estimation, Density_difference_based_clustering}

__author__ = 'alheriti'

from sklearn import neighbors
import numpy as np
from SBL import ddbc_commons as cm
import os.path
import random as rd

class DDBC_feedback:
    #delimiter default= any whitespace
    def __init__(self,  fname0, fname1, kofn, B, theta0, localapp="", delimiter=None, skiprows=1, directory="."):
        #save parameters

        #read files to memory as two datasets
        self.datasets = {0: np.loadtxt(fname0,delimiter=delimiter, skiprows=skiprows),
                         1: np.loadtxt(fname1,delimiter=delimiter, skiprows=skiprows)}

        if directory == None:
            directory = "."
        self.feedbackPrefix = os.path.join(directory,\
                                           os.path.splitext(os.path.basename(fname0))[0] + '_' +\
                                           os.path.splitext(os.path.basename(fname1))[0])

        self. directory = directory

        self.fname0 = fname0

        self.fname1 = fname1

        self.kofn = kofn

        self.B = B

        self.theta0 = theta0

        self.localapp=localapp

    def random_device(self):

        counts = {0:0, 1:0}
        
        stop = False
        #generate sequence of labels until no more samples available from one population
        while not stop:
            label = rd.randint(0,1)
            if counts[label] == self.datasets[label].shape[0]:
                stop = True
            else:
                counts[label] += 1

        #uniformly draw them from the two populations
        #create the arrays for points and labels
        nsampled = sum(counts.values())
        dim = self.datasets[0].shape[1]
        points = np.ndarray(shape=(nsampled,dim))
        labels = np.ndarray(shape=(nsampled,))


        points[0:counts[0],:] = self.datasets[0][[rd.sample(range(self.datasets[0].shape[0]),counts[0])]]
        labels[0:counts[0]] = np.zeros((counts[0],))

        points[counts[0]:,:] = self.datasets[1][[rd.sample(range(self.datasets[1].shape[0]),counts[1])]]
        labels[counts[0]:] = np.ones((counts[1],))


        return [points,labels]


    def feedback(self):
        #init table where results will be stored : one row per sample point in the original pooled data set
        locJSDTable = np.ndarray(shape=(self.datasets[0].shape[0]+self.datasets[1].shape[0],self.B))

        f = lambda cprob: cm.localJSD(cprob,self.theta0)

        #resample
        for b in range(self.B):
            #subsample datasets with random device
            pointsLabels = self.random_device()
            k = self.kofn(pointsLabels[0].shape[0])
            if self.localapp != "" :
                pointds=np.zeros((pointsLabels[0].shape[0],pointsLabels[0].shape[1]+1))
                pointds[:,0]=pointsLabels[0].shape[1]
                pointds[:,1:]=pointsLabels[0]
                fmt="%i "
                for i in range(0,pointsLabels[0].shape[1]):
                    fmt+=" %f"
                np.savetxt("tmp_point_file.txt",pointds,fmt=fmt)
                np.savetxt("tmp_label_file.txt",pointsLabels[1])
                queries=np.zeros((self.datasets[0].shape[0]+self.datasets[1].shape[0],self.datasets[0].shape[1]+1))
                queries[0:self.datasets[0].shape[0],1:]=self.datasets[0]
                queries[self.datasets[0].shape[0]:,1:]=self.datasets[1]
                print(queries.shape)
                queries[:,0]=self.datasets[0].shape[1]
                np.savetxt("tmp_query_file.txt",queries,fmt=fmt)
                print(self.localapp+" -p tmp_point_file.txt -r tmp_label_file.txt -q tmp_query_file.txt -s -o "+self.directory+"/ -k "+str(k))
                os.system(self.localapp+" -p tmp_point_file.txt -r tmp_label_file.txt -q tmp_query_file.txt -s -o "+self.directory+"/ -k "+str(k))
                locJSDTable[:,b]=np.loadtxt(self.directory+"/tmp_point_file.proba")
            else:
                #init knn structure
                clf = neighbors.KNeighborsClassifier(k)

                #train knn with subsample
                clf.fit(pointsLabels[0],pointsLabels[1])

                prob0_0 = clf.predict_proba(self.datasets[0])[:,0]
                prob0_1 = clf.predict_proba(self.datasets[1])[:,0]

                locJSDTable[0:prob0_0.shape[0],b] = list(map(f,prob0_0))
                locJSDTable[prob0_0.shape[0]:,b] = list(map(f,prob0_1))

        local_jsd = np.apply_along_axis(np.median,1,locJSDTable)

        labeledPoints = []
        labeledPoints.extend(map(lambda point: cm.LabeledPoint(point,0),self.datasets[0]  ))
        labeledPoints.extend(map(lambda point: cm.LabeledPoint(point,1),self.datasets[1]  ))
        cm.outputFeedback(labeledPoints,local_jsd,self.feedbackPrefix)
        if self.localapp != "" :
            os.remove("tmp_point_file.txt")
            os.remove("tmp_label_file.txt")
            os.remove("tmp_query_file.txt")
            os.remove(self.directory+"/tmp_point_file.proba")


if __name__ == "__main__":
    from optparse import OptionParser

    parser = OptionParser()
    parser.add_option('-f', '--fileX', dest='fnameX', help='First input file in matrix format (one row = one observation/sample). NB: these samples are assigned the label 0.', default=None)
    parser.add_option('-g', '--fileY', dest='fnameY', help='Second input file in matrix format, as above. NB: these samples are assigned the label 1.', default=None)
    parser.add_option('-s', '--skiprows', dest='skiprows', type='int',
                      help='Number of rows to skip at the beginning of each file [default: %default]', default=0)
    parser.add_option("-d", "--delimiter", dest="delimiter", help="Delimiter between entries in the matrix representation of input files [default: %default]", default=' ')

    parser.add_option('-t', '--theta0', dest='theta0', type='float',
                      help='theta0 parameter for the random multiplexer [default: %default]', default=0.5)
    parser.add_option('-p', '--kofn-power', dest='kofn_power', type='float',
                      help='Power p in  kofn=k^p, to set the number of neighbors used by the regressor [default: %default]', default=0.66)

    parser.add_option('-B', '--resamples', dest='B', type='int',
                      help='Number of iterations of the resampling process [default: %default]', default=1)
    
    parser.add_option("--directory", dest="directory", help="Directory for the output files", default=None)

    parser.add_option("-l", "--local", dest="localapp", default="",help="Use given local SBL application for nearest neighbour search")

    (options, args) = parser.parse_args()


    fk = DDBC_feedback(options.fnameX, options.fnameY, lambda n: cm.kofn_pow(n,options.kofn_power),\
                       options.B, options.theta0, delimiter=options.delimiter, localapp=options.localapp, skiprows=options.skiprows, directory=options.directory)


    fk.feedback()



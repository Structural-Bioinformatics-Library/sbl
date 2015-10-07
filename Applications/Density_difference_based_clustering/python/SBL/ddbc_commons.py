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

import math
import numpy as np


from collections import namedtuple

from SBL import lrmsd


LabeledPoint = namedtuple('LabeledPoint', 'point label')


def localJSD(condProb0,theta0):
    f = lambda condP,th0: 0 if condP == 0 else math.log(condP/th0,2)
    return condProb0 *  f(condProb0,theta0) + (1-condProb0) *  f(1-condProb0,1-theta0)


def outputFeedback(labeledpoints, local_jsd, fnamePrefix):
    pointsWdimFname = fnamePrefix + '.pointsWdim'
    #condProb0Fname = fnamePrefix + '.condProb0'
    localJSDFname = fnamePrefix + '.heightDiv'
    verticesFname = fnamePrefix + '.vertices'

    pointsWdimFp = open( pointsWdimFname, 'w');
    #condProb0Fp = open( condProb0Fname, 'w');
    localJSDFp = open( localJSDFname, 'w');
    verticesFp = open(verticesFname, 'w')

    for i in xrange(len(labeledpoints)):
        lp = labeledpoints[i]

        pointsWdimFp.write('%i %s\n' % (len(lp.point),' '.join(map(str, lp.point))))
        #condProb0Fp.write('%.5f\n' % condProb0[i])
        localJSDFp.write('%.5f\n' % -local_jsd[i])
        verticesFp.write('%i %.5f\n'  % (lp.label,local_jsd[i]))

    pointsWdimFp.close()
    #condProb0Fp.close()
    localJSDFp.close()
    verticesFp.close()


def euclidean_dist_square(x, y):
    diff = np.array(x) - np.array(y)
    return np.dot(diff, diff)

def get_lrmsd(x, y):
    return lrmsd.compute(x, y)

def kofn_pow(n,power):
    return int(math.ceil(math.pow(n,power)))

def toArrays(labeledpoints):
    points = np.zeros(shape=(len(labeledpoints),len(labeledpoints[0].point)))
    labels = np.zeros(shape=(len(labeledpoints),1))
    i=0
    for lp in labeledpoints:
        points[i] = lp.point
        labels[i] = lp.label
        i += 1
    return points,labels








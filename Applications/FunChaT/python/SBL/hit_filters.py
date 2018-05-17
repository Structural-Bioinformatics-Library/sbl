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

Author(s)     : Romain Tetley <romaintetley@gmail.com> 
                Frederic Cazals <Frederic.Cazals@inria.fr>
"""

import re  #regular expressions
import string 
import sys #misc system
import os
from SBL import Sequence_filters
from Sequence_filters import *


class Chordata_Class_II_hit_filter:

    def __init__(self):
        self.seq_filter = Class_II_filter()

    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence) and hit.get_taxon_name("phylum") == "Chordata"
    
class Class_II_hit_filter: 

    def __init__(self):
        self.seq_filter = Class_II_filter()

    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence)

class E_value_filter:

    def __init__(self, e_value):
        self.e_value = e_value

    def filter(self, hit):
        return hit.e_value <= self.e_value

class Class_II_E_value_filter:
    
    def __init__(self, e_value):
        self.e_value = e_value
        self.seq_filter = Class_II_filter()
        
    def filter(self, hit):
        return self.seq_filter.filter(hit.annotated_sequence) and hit.e_value <= self.e_value

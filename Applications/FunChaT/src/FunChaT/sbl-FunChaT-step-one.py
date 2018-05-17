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

#! /usr/bin/python
##\sbl_add_program_to_Applications{sbl-FunChaT-step-one.py, Performs the first step of FunChaT which given a set of proteins computes structural motifs, FunChaT}

#Building hybrid HMMs from the motifs returned by the Rigid blocks algo

import os
from optparse import OptionParser
from SBL import Batch_manager
from Batch_manager import *
from joblib import Parallel, delayed

#function used for the parallel for
def run_batch(batch):
    batch.run()

parser = OptionParser()

parser.add_option("-p", "--pdb", dest="pdb", type="string", help="Input the directory containing the PDB files for the structures you wish to process")
parser.add_option("-o", "--output-dir", dest="output_dir", type="string", help="Input an output directory (by default, the results are stored in the current directory)" )
parser.add_option("-s", "--spec-file", dest="spec_file", type="string", default="demos/data/FunChaT-default.spec", help="FunChaT specification file" )
parser.add_option("--parallel", dest="parallel", default=0, type=int, help="Launch in parallel. Provide number of cores to use.")
(options, args) = parser.parse_args()

if not options.pdb:
    sys.exit("You must provide a valid PDB directory.")
else:

    batch = BM_Batch()
    #Load a dataset from a directory: take all the files, even in subdirectories.
    batch.load_dataset(options.pdb, ".*\.pdb$", False)
    #Load the run specification from a file.
    batch.load_run_specification(options.spec_file)
    
    if options.output_dir:
        batch.set_output_directory_prefix(options.output_dir)

    if options.parallel:        

        #Split the batch such that each batch is invariant with the NFO options.
        batches = batch.split_per_IFO()

        #Run in parallel
        Parallel(n_jobs=options.parallel)(delayed(run_batch)(batch) for batch in batches)

    
    else:
        #Split the batch such that each batch is invariant with the NFO options.
        batches = batch.split_per_IFO()
        for b in batches:
            #Run.
            b.run()

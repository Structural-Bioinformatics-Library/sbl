#! /usr/bin/python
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


##\sbl_add_program_to_Applications{sbl-FunChaT-step-two-and-three.py, Given a set of proteins as well as structural motifs computes a HMM and queries a local copy of Uniprot, FunChaT}
#Building hybrid HMMs from the motifs returned by the Rigid blocks algo

from optparse import OptionParser
from SBL.Rigid_blocks_sequence_analyzer import *

parser = OptionParser()

# fetch the results in the given directory
parser.add_option("-r", "--results", dest="res_directory", type="string", help="Input the directory containing the rigid blocks results, must also contain a spec_file directory")
parser.add_option("-f", "--fasta", dest="fasta_file", type="string", help="Input a file containing the fasta sequences of all the structures which will be analyzed")
parser.add_option("-d", "--domain", dest="domains", action="append", type="string", help="Input the domain you which to scan (D1, D2, D3, ALL)")
parser.add_option("-t", "--threshold", dest="threshold", type="float", help="Input the threshold to start the analysis from.")
parser.add_option("-u", "--uniprot", dest="uniprot_dir", type="string", help="Input the directory containing the Sqlite Uniprot DB.")
parser.add_option("-a", "--uniprot_fasta", dest="uniprot_fasta_dir", type="string", help="Input the directory containing the Uniprot fasta dump.")
parser.add_option("-n", "--ncbi", dest="ncbi_dir", type="string", help="Input the directory containing the Sqlite NCBI Taxonomy DB.")
parser.add_option("-c", "--cores", dest="num_cores", type="int", default=4, help="Amount of cores on which parallel computations will take place.")
parser.add_option("-o", "--output", dest="output_directory", type="string", help="Input the directory to output the HMM files. (Optional)")
parser.add_option("--no-step-3", dest="step_three", action="store_false", default=True, help="Do not perform the post-processing step. " )
parser.add_option("--hmm_res_file", dest="hmm_res_file", type="string", help="Parse the results of an already processed HMM and perform the post-processing step." )
parser.add_option("--bootstrap", dest="bootstrap_iterations", type="int", default=0, help="Number of bootstrap iterations to perform")
parser.add_option("--test", dest="test", action="store_true", default=False, help="Peform a computation with a plain HMM (no motifs) for comparison purposes. " )
parser.add_option("-m", "--muscle", dest="muscle", action="store_true", default=False, help="Use Muscle instead of Clustal Omega. " )

(options, args) = parser.parse_args()

if options.hmm_res_file:
    seq_ana = Sequence_analyzer(options.uniprot_fasta_dir, options.uniprot_dir, options.ncbi_dir, options.num_cores)
    seq_ana.run_step_three(options.hmm_res_file)
elif (not options.res_directory):
    sys.exit("You must provide a valid results directory.")
elif (not options.threshold):
    sys.exit("You must provide a valid threshold.")
elif(not options.fasta_file):
    sys.exit("You must provide a fasta file.")
elif(not options.uniprot_fasta_dir):
    sys.exit("You must provide a folder containing the Uniprot fasta dump.")
elif(not options.uniprot_dir):
    sys.exit("You must provide a folder containing the Uniprot Sqlite DB.")
elif(not options.ncbi_dir):
    sys.exit("You must provide a folder containing the NCBI Sqlite DB.")
elif(not options.output_directory):

    seq_ana = Sequence_analyzer(options.uniprot_fasta_dir, options.uniprot_dir, options.ncbi_dir, options.muscle, options.num_cores, options.res_directory, options.fasta_file)

    if options.test:
        seq_ana.run_plain_HMM(options.bootstrap_iterations)

    if(options.domains):
        seq_ana.run_step_two(options.threshold, options.step_three, options.domains, options.bootstrap_iterations)
    else:
        seq_ana.run_step_two(options.threshold, options.step_three, bootstrap_iterations=options.bootstrap_iterations)
            
else:
    
    seq_ana = Sequence_analyzer(options.uniprot_fasta_dir, options.uniprot_dir, options.ncbi_dir, options.muscle, options.num_cores, options.res_directory, options.fasta_file, options.output_directory)

    if options.test:
        seq_ana.run_plain_HMM(options.bootstrap_iterations)

    if(options.domains):
        seq_ana.run_step_two(options.threshold, options.step_three, options.domains, options.bootstrap_iterations)
    else:
        seq_ana.run_step_two(options.threshold, options.step_three, bootstrap_iterations=options.bootstrap_iterations)

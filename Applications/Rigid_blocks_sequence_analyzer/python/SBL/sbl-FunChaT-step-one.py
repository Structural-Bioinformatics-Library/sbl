#! /usr/bin/python
#Building hybrid HMMs from the motifs returned by the Rigid blocks algo

import os
from optparse import OptionParser
from SBL import Batch_manager
from Batch_manager import *
from joblib import Parallel, delayed
# import mpi4py.MPI 


#function used for the parallel for
def run_batch(batch):
    batch.run()

parser = OptionParser()

parser.add_option("-p", "--pdb", dest="pdb", type="string", help="Input the directory containing the PDB files for the structures you wish to process")
parser.add_option("-o", "--output-dir", dest="output_dir", type ="string", help="Input an output directory (by default, the results are stored in the current directory)" )
parser.add_option("--parallel", dest="parallel", action="store_true", default=False, help="Generate scripts for parallel launch.")
(options, args) = parser.parse_args()

if not options.pdb:
    sys.exit("You must provide a valid PDB directory.")
else:

    #Compute the volume of molecular structures.
    batch = BM_Batch()
    #Load a dataset from a directory: take all the files, even in subdirectories.
    batch.load_dataset(options.pdb, ".*\.pdb$", False)
    #Load the run specification from a file.
    # batch.load_run_specification("FunChaT-default.spec")
    batch.load_run_specification("Random-blocks.spec")
    
    if options.output_dir:
        batch.set_output_directory_prefix(options.output_dir)



    # if options.parallel:
    #     batch.make_scripts()
    
    # else:
    #     #Split the batch such that each batch is invariant with the NFO options.
    #     batches = batch.split_per_IFO()
    #     # Parallel(n_jobs=3)(delayed(run_batch) for batch in batches)
    #     for b in batches:
    #         #Run.
    #         b.run()


    #Split the batch such that each batch is invariant with the NFO options.
    batches = batch.split_per_IFO()

    ##XRT: WITH joblib
    Parallel(n_jobs=10)(delayed(run_batch)(batch) for batch in batches)

    ##XRT: WITH mpi4py

    # rank = mpi4py.MPI.COMM_WORLD.Get_rank()
    # size = mpi4py.MPI.COMM_WORLD.Get_size()

    # for i, batch in enumerate(batches):
    #     if i % size != rank: continue
    #     print "Job %d being done by proc %d of %d" % (i, rank, size)
    #     run_batch(batch)

    # for b in batches:
        #Run.
        # print b.get_lists_of_run_options()
        # b.run()
        # b.make_scripts()

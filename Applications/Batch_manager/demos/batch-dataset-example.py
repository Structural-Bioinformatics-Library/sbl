from SBL import Batch_manager
from Batch_manager import *

#Compute the volume of molecular structures.
batch = BM_Batch()
#Load a dataset from a directory: take all the files, even in subdirectories.
batch.load_dataset("data", ".*", True)
#Load the run specification from a file.
if batch.load_run_specification("batch-vorlume-pdb.spec"):

    #Print the lists of options for each run in the batch.
    #print(batch.get_lists_of_run_options())
    
    #Split the batch such that each batch is invariant with the NFO options.
    batches = batch.split_per_NFO()
    for b in batches:
        #Run.
        b.run()

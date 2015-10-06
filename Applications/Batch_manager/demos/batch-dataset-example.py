from SBL import Batch_manager
from Batch_manager import *
<<<<<<< HEAD

=======
>>>>>>> a29faa594e6dac27b5bdeab6629e6a76e1c2d6e4
#Compute the volume of molecular structures.
batch = BM_Batch()
#Load a dataset from a directory: take all the files, even in subdirectories.
batch.load_dataset("data", ".*", True)
#Load the run specification from a file.
batch.load_run_specification("batch-vorlume-pdb.spec")

#Split the batch such that each batch is invariant with the NFO options.
batches = batch.split_per_NFO()
for b in batches:
    #Run.
    b.run()

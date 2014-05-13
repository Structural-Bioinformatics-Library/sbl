from Batch_manager import *

#Compute the volume of molecular structures.
batch = BM_Batch()
#Load a dataset from a directory.
batch.load_dataset("data")
#Load the run specification from a file.
batch.load_run_specification("batch-vorlume-pdb.spec")

#Split the batch such that each batch is invariant with the NFO options.
batches = batch.split_per_NFO()
for b in batches:
    #Run.
    b.run()

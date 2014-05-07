from Batch_manager import *

batch = BM_Batch()

##Add a run specification manually.
#batch.add_run_specification(BM_Run_specification_tuple("../build/sbl-vorlume-pdb.exe"). \
#                            add_option("o").add_option("l").add_file_option("f", "../data/1vfb.pdb"))


#Load a dataset from a directory, only files ending with .pdb, and looking only in the directory, not subdirectories
batch.load_dataset("/user/tdreyfus/home/mols_archives/LoConte_Janin_JMB99", ".*\.pdb$", False)
#Load the run specification from a file
batch.load_run_specification("../vorlume-pdb.spec")

##Run the whole batch once for each run
batch.run()
print "Results are stored in " + batch.get_output_directory()

#Split the batch such that each batch is invariant with the NFO options
batches = batch.split_per_NFO()
for b in batches:
    #Start all the runs in the batch, with 3 instances (default is 1) of each run
    b.run(3)
    print "Results are stored in " + b.get_output_directory()

from Batch_manager import *

batch = BM_Batch()
#Load a dataset from a directory, only files ending with .pdb, and looking only in the directory, not subdirectories
batch.load_dataset("/user/tdreyfus/home/mols_archives/LoConte_Janin_JMB99", ".*\.pdb$", False)

#Add a run specification manually. Note that in the options, the files must be given with their absolute path
batch.add_run_specification(BM_Run_specification_tuple("../build/sbl-vorlume-txt.exe"). \
                            add_option("o").add_option("l").add_file_option("f", "../data/spheres.txt"))

#Load the run specification from a file
batch.load_run_specification("../run_spec.txt")

##Run the batch once for each run
batch.run(1)

#Split the batch such that each batch is invariant with the IFO options
batches = batch.split_per_IFO()
for b in batches:
    #Start all the runs in the batch, with only 1 instance (default) of each run
    b.run(1)
    print "Results are stored in " + b.get_output_directory()

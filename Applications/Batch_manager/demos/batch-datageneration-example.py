from SBL import Batch_manager
from Batch_manager import *

#generate random spheres
batch_data = BM_Batch()
batch_data.load_run_specification("batch-generate-spheres.spec")
output_dirs = []     
#Run each splited batch ten times
for b in  batch_data.split_per_NFO():
    # repeat an execution 10 times; nb: the files created contains _instance_i, i=0..9
    b.repeat(10)
    # record the directory name of the dataset
    output_dirs.append(b.get_output_directory())

#for each generated output directory, create a batch computing the volume of files generated in this output directory.
batches = []
for directory in output_dirs:
    batches.append(BM_Batch())
    # load files of the dataset
    batches[-1].load_dataset(directory)
    # load the  batch-vorlume-txt.spec specification to compute the volume of the balls in the file
    batches[-1].load_run_specification("batch-vorlume-txt.spec")
    # run
    batches[-1].run()
    

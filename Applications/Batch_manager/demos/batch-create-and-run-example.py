from SBL import Batch_manager
from Batch_manager import *

#1) Generates random 3D balls.
batch_data = BM_Batch()
batch_data.load_run_specification("batch-generate-balls-3.spec")
output_dirs = []
for b in  batch_data.split_per_NFO():
    #Repeat an execution 10 times; nb: the files created contains _instance_i, i=0..9.
    b.repeat(10)
    #Record the directory name of the dataset.
    output_dirs.append(b.get_output_directory())


#2) For each generated output directory, create a batch computing the volume of files generated in this output directory.
batches = []
for directory in output_dirs:
    batches.append(BM_Batch())
    #Load files of the dataset.
    batches[-1].load_dataset(directory)
    #Load the  batch-vorlume-txt.spec specification to compute the volume of the balls in the file.
    batches[-1].load_run_specification("batch-vorlume-txt.spec")
    #Run.
    batches[-1].run()
    

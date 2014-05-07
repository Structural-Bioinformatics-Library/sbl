from Batch_manager import *

#generate random spheres
batch_data = BM_Batch()
batch_data.load_run_specification("batch-generate-spheres.spec")
batches = batch_data.split_per_NFO()
output_dirs = []
#Run each splited batch ten times
for b in batches:
    b.run(10)
    output_dirs.append(b.get_output_directory())

#for each generated output directory, create a batch computing the volume of files generated in this output directory.
batches = []
for directory in output_dirs:
    batches.append(BM_Batch())
    batches[-1].load_dataset(directory, "spheres\.txt")
    batches[-1].load_run_specification("batch-vorlume-txt.spec")
    batches[-1].run()
    

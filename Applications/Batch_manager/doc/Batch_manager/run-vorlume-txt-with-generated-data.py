from Batch_manager import *

#generate random spheres
batch_data = BM_Batch()
batch.load_run_specification("../random-spheres.spec")
batches = batch.split_per_NFO()
output_dirs = []
for b in batches:
    b.run(10)
    output_dirs.append(b.get_output_directory())

#for each batch of generated random spheres, create a batch computing the volume of files in dataset of the batch.
batches = []
for directory in output_dirs:
    batches.append(BM_Batch())
    batches[-1].load_dataset(directory, "\.txt")
    batches[-1].load_run_specification("../vorlume-spheres.spec")
    batches[-1].run()
    

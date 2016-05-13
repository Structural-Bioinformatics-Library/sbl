from SBL import Batch_manager
from Batch_manager import *
<<<<<<< HEAD

=======
>>>>>>> a29faa594e6dac27b5bdeab6629e6a76e1c2d6e4
#Compute the volume of 1vfb.
batch = BM_Batch()
#Add a run specification manually.
batch.add_run_specification(BM_Run_specification_tuple("sbl-vorlume-pdb.exe"). \
                            add_option("output-prefix").add_option("log").add_file_option("f", "data/1vfb.pdb"))
#Run.
batch.run()

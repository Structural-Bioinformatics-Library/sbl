from Batch_manager import *

batch = BM_Batch()

#Add a run specification manually.
batch.add_run_specification(BM_Run_specification_tuple("sbl-vorlume-pdb.exe"). \
                            add_option("o").add_option("l").add_file_option("f", "data/1vfb.pdb"))
#Starts the run
batch.run()

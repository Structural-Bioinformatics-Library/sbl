from Batch_manager import *

#for pdb
batch_pdb = BM_Batch()
batch_pdb.load_dataset("data")
batch_pdb.load_run_specification("sbl-vorlume-pdb.spec")
batch_pdb.run()

#for txt
batch_txt = BM_Batch()
batch_txt.load_dataset("data")
batch_txt.load_run_specification("sbl-vorlume-txt.spec")
batch_txt.run()

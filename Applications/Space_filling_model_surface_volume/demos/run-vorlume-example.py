from Batch_manager import *

#for pdb
batch_pdb = BM_Batch()
batch_pdb.add_run_specification(BM_Run_specification_tuple("sbl-vorlume-pdb.exe"). \
                            add_option("v").add_option("o").add_option("l").add_file_option("f", "data/1vfb.pdb"))
batch_pdb.run()

#for txt
batch_txt = BM_Batch()
batch_txt.add_run_specification(BM_Run_specification_tuple("sbl-vorlume-txt.exe"). \
                            add_option("v").add_option("o").add_option("l").add_file_option("f", "data/spheres.txt"))
batch_txt.run()

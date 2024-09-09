from SBL import Spectraldom_dataset as SPD
from SBL.Spectraldom_dataset import Spectraldom_dataset
from SBL import Spectraldom_run

#from Spectraldom_dataset import Spectraldom_dataset


import os
import os.path as path

datasets_path = ""
if not("SBL_DIR" in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
else:
    datasets_path = os.environ.get("SBL_DIR")  +"/Applications/Spectral_domain_explorer/data/datasets"

datasets_tmp = [
    Spectraldom_dataset(
        short_name = "AcrB",
        long_name = "AcrB",
        pdb_fpath = path.join(datasets_path, "AcrB/4ZIW.pdb"),
        chain = "A",
        msa_file_path = "",
        msa_file_subspec = "",
        dssp_file_path = path.join(datasets_path, "AcrB/4ZIW.dssp")
        ),

    Spectraldom_dataset(
        short_name = "gluco",
        long_name = "Glucosamine Kinase : AF-Q9UJ70-F1-model_v4",
        pdb_fpath = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb"),
        chain = "A",
        msa_file_path = "",
        msa_file_subspec = "",
        dssp_file_path = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.dssp")
        ),

    Spectraldom_dataset(
        short_name = "gluta",
        long_name = "Glutamate receptor : AF-Q13002-F1-model_v4",
        pdb_fpath = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.pdb"),
        chain = "A",
        msa_file_path = "",
        msa_file_subspec = "",
        dssp_file_path = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.dssp")
        ),

    Spectraldom_dataset(
        short_name = "fusion",
        long_name = "Class II Fusion proteins, both prefusion and postfusion conformations",
        pdb_fpath = None, # path.join(datasets_path,"class_II_fusion/1RER.pdb"),
        chain = "A",
        msa_file_path = path.join(datasets_path,"class_II_fusion/aligned.afa"),
        msa_file_subspec = path.join(datasets_path,"class_II_fusion/sorted_pdb.txt"),
        dssp_file_path = "",
        )
    ]

Datasets = {}
for dataset in datasets_tmp:
    Datasets[dataset.get_name()] = dataset

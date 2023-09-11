from Spectrus_dataset import Spectrus_dataset
import os
import os.path as path


spectrus_executable = "sbl-spectrus.exe"

SBL_DIR = os.getenv('SBL_DIR')
spectrus_executable = SBL_DIR+"/Applications/Spectrus/src/Spectrus/build/sbl-spectrus.exe"
datasets_path = SBL_DIR+"/Applications/Spectrus/data/datasets"

datasets_tmp = [
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "AcrB",
        full_name = "AcrB",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path, "AcrB/4ZIW.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path, "AcrB/4ZIW.dssp")
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "gluco",
        full_name = "Glucosamine Kinase : AF-Q9UJ70-F1-model_v4",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.dssp")
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "gluta",
        full_name = "Glutamate receptor : AF-Q13002-F1-model_v4",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.dssp")
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "fusion",
        full_name = "Class II Fusion proteins, both prefusion and postfusion conformations",
        msa_file_path = path.join(datasets_path,"class_II_fusion/aligned.afa"),
        pdb_path_file_path = path.join(datasets_path,"class_II_fusion/sorted_pdb.txt"),
        pdb_file_path = path.join(datasets_path,"class_II_fusion/1RER.pdb"),
        chain = "A",
        dssp_file_path = "",
        pdb_file_path_prefix = path.join(datasets_path,"class_II_fusion")
        )
    ]

Datasets = {}
for dataset in datasets_tmp:
    Datasets[dataset.get_name()] = dataset

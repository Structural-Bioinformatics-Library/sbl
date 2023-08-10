from Spectrus_dataset import Spectrus_dataset
import os.path as path


spectrus_executable = "sbl-spectrus.exe"

datasets_path = "/home/jules/Documents/stage-INRIA/sbl/Core/Spectrus/data/datasets"

datasets_tmp = [
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "AcrB",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path, "AcrB/4ZIW.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path, "AcrB/4ZIW.dssp")
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "gluco",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path,"glucosamine_kinase/AF-Q9UJ70-F1-model_v4.dssp")
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "gluta",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.pdb"),
        chain = "A",
        dssp_file_path = path.join(datasets_path,"glutamate_receptor/AF-Q13002-F1-model_v4.dssp")
        ),
    ]

Datasets = {}
for dataset in datasets_tmp:
    Datasets[dataset.get_name()] = dataset

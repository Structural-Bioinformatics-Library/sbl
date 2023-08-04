from Spectrus_dataset import Spectrus_dataset



spectrus_executable = "sbl-spectrus.exe"


datasets_tmp = [
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "AcrB",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = "",
        chain = "",
        dssp_file_path = ""
        ),
    Spectrus_dataset(
        # enter all info about the files that are part of the dataset
        name = "Acrb",
        msa_file_path = "",
        pdb_path_file_path = "",
        pdb_file_path = "",
        chain = "",
        dssp_file_path = ""
        ),
    ]

Datasets = {}
for dataset in datasets_tmp:
    Datasets[dataset.get_name()] = dataset

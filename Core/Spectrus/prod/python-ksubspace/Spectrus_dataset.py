class Spectrus_dataset :
    def __init__(self, name, msa_file_path, pdb_path_file_path, pdb_file_path, chain, dssp_file_path):
        self.name = name
        self.msa_file_path = msa_file_path
        self.pdb_path_file_path = pdb_path_file_path
        self.pdb_file_path = pdb_file_path
        self.chain = chain
        self.dssp_file_path = dssp_file_path
        
    def get_name():
        return self.name
    def get_msa_file_path():
        return self.msa_file_path
    def get_pdb_path_file_path():
        return self.pdb_path_file_path
    def get_pdb_file_path():
        return self.pdb_file_path
    def get_chain():
        return self.chain
    def get_dssp_file_path():
        return self.dssp_file_path

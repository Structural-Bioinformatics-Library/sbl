class Spectrus_dataset :
    def __init__(self, name, full_name, msa_file_path, pdb_path_file_path, pdb_file_path, chain, dssp_file_path, pdb_file_path_prefix = None):
        self.name = name
        self.full_name = full_name 
        self.msa_file_path = msa_file_path
        self.pdb_path_file_path = pdb_path_file_path
        self.pdb_file_path = pdb_file_path
        self.chain = chain
        self.dssp_file_path = dssp_file_path
        self.pdb_file_path_prefix = pdb_file_path_prefix 
        
    def get_name(self):
        return self.name
    def get_full_name(self):
        return self.full_name
    def get_msa_file_path(self):
        return self.msa_file_path
    def get_pdb_path_file_path(self):
        return self.pdb_path_file_path
    def get_pdb_file_path(self):
        return self.pdb_file_path
    def get_chain(self):
        return self.chain
    def get_dssp_file_path(self):
        return self.dssp_file_path
    def get_pdb_file_path_prefix(self):
        return self.pdb_file_path_prefix

    def has_pdb_file_path_prefix(self):
        return (self.pdb_file_path_prefix != None)

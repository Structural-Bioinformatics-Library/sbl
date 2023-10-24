
class Spectrus_dataset :
    def __init__(self, name, full_name, pdb_file_path, chain, msa_file_path, msa_file_subspec, dssp_file_path):
        self.name = name
        self.full_name = full_name

        self.pdb_file_path = pdb_file_path
        self.chain = chain

        self.msa_file_path = msa_file_path
        self.msa_file_subspec = msa_file_subspec
        self.dssp_file_path = dssp_file_path


    def get_name(self):
        return self.name
    def get_full_name(self):
        return self.full_name

    def get_pdb_file_path(self):
        return self.pdb_file_path
    def get_chain(self):
        return self.chain

    def get_msa_file_path(self):
        return self.msa_file_path
    def get_msa_file_subspec(self):
        return self.msa_file_subspec

    def get_dssp_file_path(self):
        return self.dssp_file_path

    def get_pdb_file_path_prefix(self):
        if not os.path.exists(self.pdb_file_path):
            sys.exit( ("File %s does not exist" % self.pdb_file_path) )
        return  os.path.split(self.pdb_file_path)[0]

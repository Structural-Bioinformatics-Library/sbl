
class Spectrus_dataset :
    def __init__(self, short_name, long_name, pdb_fpath, chain, msa_fpath, msa_subspec_fpath, dssp_fpath):
        self.short_name = short_name
        self.long_name  = long_name

        self.pdb_fpath = pdb_fpath
        self.chain = chain

        self.msa_fpath = msa_fpath
        self.msa_subspec_fpath = msa_subspec_fpath
        self.dssp_fpath = dssp_fpath


    def get_short_name(self):
        return self.short_name
    def get_long_name(self):
        return self.full_name

    def get_pdb_fpath(self):
        return self.pdb_fpath
    def get_chain(self):
        return self.chain

    def get_msa_fpath(self):
        return self.msa_fpath
    def get_msa_subspec_fpath(self):
        return self.msa_subspec_fpath

    def get_dssp_fpath(self):
        return self.dssp_fpath

    def get_pdb_fpath_prefix(self):
        if not os.path.exists(self.pdb_fpath):
            sys.exit( ("File %s does not exist" % self.pdb_fpath) )
        return  os.path.dirname(self.pdb_fpath)

import re
import pdb
from os import path

class Spectraldom_dataset :
    def __init__(self, short_name, long_name, pdb_fpath, chain, msa_fpath, structures_fpath, dssp_fpath):
        self.short_name = short_name
        self.long_name  = long_name

        self.pdb_fpath = pdb_fpath
        self.chain = chain

        self.msa_fpath = msa_fpath
        self.structures_fpath = structures_fpath
        self.dssp_fpath = dssp_fpath


    def get_short_name(self):
        return self.short_name
    def get_long_name(self):
        return self.full_name

    # DM mode
    def get_pdb_fpath(self):
        assert(self.pdb_fpath != None)
        return self.pdb_fpath

    # MSA mode
    def get_first_pair_pdbfpath_chain(self):
        assert(self.structures_fpath != None)

        pdb_fpath = ""
        with open(self.structures_fpath, "r") as fp :
            line = fp.readline().rstrip()
            aux = re.split(r"\s+", line)
            assert(len(aux)==2) # expected: filepath chainid
            (pdbfpath, chain) = re.split(r"\s+", line)

            #pdb_path = path.join(self.options["dataset"].get_pdb_fpath_prefix(),pdb_path)
        return (pdbfpath, chain)


    def get_chain(self):
        return self.chain

    def get_msa_fpath(self):
        return self.msa_fpath
    def get_structures_fpath(self):
        return self.structures_fpath

    def get_dssp_fpath(self):
        return self.dssp_fpath

    # def get_pdb_fpath_prefix(self):
    #     if not os.path.exists(self.pdb_fpath):
    #         sys.exit( ("File %s does not exist" % self.pdb_fpath) )
    #     return  os.path.dirname(self.pdb_fpath)

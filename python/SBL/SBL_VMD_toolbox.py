
import os
import re

class SBL_VMD_toolbox:

    # Save a vmd state with one mol represenation for each (pdbid, chainid)
    @staticmethod
    def save_vmd_state(pdbid1, chainid1, pdbid2, chainid2, odir):
        ofname = "%s/%s-%s--%s-%s.vmd" % (odir, pdbid1, chainid1, pdbid2, chainid2)

        vmd = "mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % pdbid1
        vmd += "mol delrep 0 top\n"
        vmd += "mol representation Ribbons\n"
        vmd += "mol color ColorID 0\n"
        vmd += "mol selection {chain %s and backbone}\n" % chainid1
        vmd += "mol material Opaque\n"
        vmd += "mol addrep top\n"
        vmd += "mol rename top %s\n\n" % os.path.split(pdbid1)[1]

        vmd += "mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % pdbid2
        vmd += "mol delrep 0 top\n"
        vmd += "mol representation NewRibbons\n"
        vmd += "mol color ColorID 1\n"
        vmd += "mol selection {chain %s and backbone}\n" % chainid2
        vmd += "mol material Opaque\n"
        vmd += "mol addrep top\n"
        vmd += "mol rename top %s\n" % os.path.split(pdbid2)[1]

        fp = open(ofname, "w")
        fp.write(vmd)
        fp.close
        msg = "vmd -e %s" % ofname
        print(msg)

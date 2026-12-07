import pdb
import os
import re

class SBL_VMD_toolbox:

    # Save a vmd state with one mol represenation for each (pdbid, chainid)
    @staticmethod
    def save_vmd_state(pdbfpath1, chainid1, pdbfpath2, chainid2, odir):
        f1 = re.sub(".pdb", "", os.path.split(pdbfpath1)[1])
        f2 = re.sub(".pdb", "", os.path.split(pdbfpath2)[1])

        ofname = "%s/%s-%s--%s-%s.vmd" % (odir, f1, chainid1, f2, chainid2)
        vmd = "mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % pdbfpath1
        vmd += "mol delrep 0 top\n"
        vmd += "mol representation Ribbons\n"
        vmd += "mol color ColorID 0\n"
        vmd += "mol selection {chain %s and backbone}\n" % chainid1
        vmd += "mol material Opaque\n"
        vmd += "mol addrep top\n"
        vmd += "mol rename top %s\n\n" % os.path.split(pdbfpath1)[1]

        vmd += "mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % pdbfpath2
        vmd += "mol delrep 0 top\n"
        vmd += "mol representation NewRibbons\n"
        vmd += "mol color ColorID 1\n"
        vmd += "mol selection {chain %s and backbone}\n" % chainid2
        vmd += "mol material Opaque\n"
        vmd += "mol addrep top\n"
        vmd += "mol rename top %s\n" % os.path.split(pdbfpath2)[1]

        fp = open(ofname, "w")
        fp.write(vmd)
        fp.close
        msg = "vmd -e %s" % ofname; print(msg)
        msg = "\tNB: %s: blue; %s: red" % (f1, f2); print(msg)

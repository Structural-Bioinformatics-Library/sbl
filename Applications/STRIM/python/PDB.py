# file PDB.py

import re
import sys
import os.path

def getenv_or_die(name):
    if not(name in os.environ.keys()):
        sys.exit(("The env. %s must be defined. exiting." % name))
    else:
        return os.environ.get(name)    

#i################################################################################

## class PDB_exception

#i################################################################################
class PDB_exception(Exception):
    """
    Throwing an exeception when a PDB specification fails
    """
    def __init__(self,msg):
        self.msg = msg
    def __str__(self):
        return repr( "PDB_exception <%s>" % self.msg)

##-------------------------------------------------------------------------------
##Function to get dict of pdb atom record store in pdbline
##In:
##  pdbline: read from inteface file
##out:
##  atom_rec_dic : storing records based on char/columns specified in pdb atom record specification
##Notes:
##  this function can be replaced by get_field_from_pdblin(....) in future
##   we do cast the fields for int and float
##-------------------------------------------------------------------------------
def get_record_from_pdbline(pdbline):
    
    atom_rec_dico=dict({}) #list of atom record fields
    
    atom_rec_dico["record_name"]              = pdbline[0:6].strip()      
    atom_rec_dico["atom_sernum"]              = int(pdbline[6:11].strip())# serial number
    atom_rec_dico["atom_name"]                = pdbline[12:16].strip()    
    atom_rec_dico["alt_location"]             = pdbline[16:17].strip()    
    
    # atom_rec_dico["res__name"]                = pdbline[17:20].strip()
    atom_rec_dico["res_name"]                 = pdbline[17:20].strip()
    atom_rec_dico["chain_id"]                 = pdbline[21:22].strip()

    if pdbline[22:26].strip() == "":
        str = "Problem since res_seqnum cannot be inferred from <%s>" % pdbline[22:26]
        raise PDB_exception(str)
    else:
        atom_rec_dico["res_seqnum"]               = int(pdbline[22:26].strip()) # sequence number

    atom_rec_dico["res_insertion_code"]       = pdbline[26:27].strip() 
    atom_rec_dico["res_seqnum_ic"]            = pdbline[22:27].strip()      # res num + insertion code
    
    atom_rec_dico["xcoord"]                   = float(pdbline[30:38].strip()) #xcoord
    atom_rec_dico["ycoord"]                   = float(pdbline[38:46].strip()) #ycoord
    atom_rec_dico["zcoord"]                   = float(pdbline[46:54].strip()) #zcoord
    
    atom_rec_dico["occupancy"]                = float(pdbline[54:60].strip())
    atom_rec_dico["temp_factor"]              = float(pdbline[60:66].strip())
    
    return atom_rec_dico


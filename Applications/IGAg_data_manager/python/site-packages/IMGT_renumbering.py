import os
import re
from Exception_handling import *
import gzip

class IMGT_renumbering(object):

    """ 
    This class sets two dictionaries HC_renum_seqnum_ic_imgt2pdb and
    LC_renum_seqnum_ic_imgt2pdb, for the H and L chains respectively, to map the
    residues ids from the IMGT numbering to the nubering of the original
    PDB. Two dictionaries are set, namely:
    HC_renum_seqnum_ic_imgt2pdb : dico for heavy chain
    LC_renum_seqnum_ic_imgt2pdb : dico for light chain
    """

    def __init__(self, fname):
        (path, short) = os.path.split(self._infer_renumber_filename(fname))
        find_cmd = "find %s -iname \"*%s*\" " % (path, short)
        for tmp_file in os.popen(find_cmd).readlines():     # run find command
            if ".gz" in tmp_file:
                cmd = "gunzip %s" % tmp_file
                os.system(cmd)
        self.imgt_renum_filename = "%s/%s" % (path, short)

    def _infer_renumber_filename(self, imgt_pdb_fn):
        # if we have an absolute path
        pdb_fn = os.path.split(imgt_pdb_fn)[1]
        
        # directories
        pdb_dir = os.path.split(imgt_pdb_fn)[0]
        renum_dir = "%s/%s" % (os.path.split(pdb_dir)[0],"IMGT3DNumComp")
        
        re_renum = re.compile("(\w\w\w\w)-(\w\w\w\w).pdb")
        rem_renum = re_renum.match(pdb_fn)
        if rem_renum:
            return "%s/%s-NUMBERINGCOMP-%s.pdb" % \
                (renum_dir, rem_renum.group(1), rem_renum.group(2))
            # print self.imgt_renum_filename
        # check
        if not rem_renum or not os.path.isfile(self.imgt_renum_filename):
            raise IMGT_exception("Missing renumbering file", self.imgt_renum_filename)

    def fill_renumbering_maps_variable_domains(self, chain_renumbering):
        """
        This function fills the renumbering map for those residues of the variable domains
        of the (H and L) chains.
        
        This maps are filled from the IMGT renumbering files, which contain
        the renumbering for all domains of the #(H and L)# chains.  The format of
        this file is the following:

                        IMGT   IMGT_DOMAIN  IMGT_file   PDB        residue
                      domain   numbering    numbering   numbering 
        indices:         0            1         2       3           4      5
        exple line:     VH           1V         1       1          GLN     Q

        # In particular, the first column contains the specification of the 
        domain id, from which one can infer whether the Heavy or Ligh chain
        is being processed.
        Each chain is indexed in the dictionnary by its chain id and the corresponding entry 
        is another dictionnary mapping the numbering found in the file to the fixed renumbering.
        """        
        # print "\n+++Loading renumbering file ",self.imgt_renum_filename
        re_chain_id = re.compile("^CHAIN\t+[A-Za-z0-9]{4}_(\w)")
        try:
            with open(self.imgt_renum_filename, "r") as imgt_num_fp:
                # <IMGT domain>	<IMGT domain numbering>	<IMGT file numbering>	<PDB numbering>	<Residue (3 letters code)>	<Residue (1 letter code)>
                # VH	1V	1 	1	GLU	E
                # VH	2V	2 	2	VAL	V
                # VH	3V	3 	3	GLN	Q
                line_number = 0
                for line in imgt_num_fp.readlines():
                    line_number += 1
                    words = line.split()
                    rem_chain_id = re_chain_id.match(line)
                    if rem_chain_id:
                        chain_id = rem_chain_id.group(1)
                        chain_renumbering[chain_id] = {}

                    if len(words) == 6:
                        fixed_seqnum = words[1]
                        chain_renumbering[chain_id][words[2]] = fixed_seqnum

        except IOError:
            raise IMGT_exception("Could not find renumbering file", self.imgt_renum_filename)


#i################################################################################

## Class Renumbering_exception: a residue position in an IMGT renumbering file
# could not be interpreted as a number

#i################################################################################

class Renumbering_exception(Exception):
    def __init__(self, fname, lnumber, value):
        self.file_name =  os.path.basename(fname)
        self.line_number = lnumber
        self.value_found = value 

    def __str__(self):
        return "Renumbering_exception in file <%s> line %d: found %s instead of a number" % \
            (self.file_name, self.line_number, self.value_found)

    def __repr__(self):
        return "Renumbering_exception(file_name=%r, line_number=%r, value_found=%r" % \
            (self.file_name, self.line_number, self.value_found)



# #i################################################################################

# ## Class IMGT Renum 1000

# #i################################################################################
# class IMGT_renum_1000:


#    ## Function to set the residue ids in range of CDRs, if they are above 1000
#     @staticmethod
#     def fix_imgt_seqnum_ic(fname, line_number, resid):

#         """
#         The third column of an IMGT renumbering file has been designed to
#         highlight domains: the integer is increased of 1000 upon passing to
#         the next domain. For example, for a heavy chain which has 5 domains,
#         the a.a. will be numbered in the range 4000+. Note that this strategy
#         is valid since an upper bound on the number of AA of a domain is say
#         400.

#         On the other hand, in the collier de perle, indices are always
#         < 1000. Thus, in this funcion, we fetch the number < 1000
#         associated to the IMGT number.
#         """
#         if(resid.isdigit()):
#             if(int(resid) >= 1000):
#                 st_digit = resid[0]
#                 resid = int(resid) % (1000 * int(st_digit))               
#         # res seq number followed by an insertion code        
#         else:     
#             # sys.exit( ("Renumbering, here is a non digit case %s" % resid) )
#             # example: rfiles/IMGT3DFlatFiles/IMGT-1YEJ.pdb
#             re_literal = re.compile(r"(\d+)(\D)")
#             rem = re_literal.match(resid)   
#             if rem:        
#                 sub_key = rem.group(1)
#                 if(int(sub_key) >= 1000):
#                     st_digit = sub_key[0]
#                     sub_key = int(sub_key) % (1000*int(st_digit))
#                     resid = str(sub_key) + rem.group(2)
#             else:
#                 raise Renumbering_exception(fname, line_number, resid)
#                 #sys.exit(("Problem in fixing the following renumbering %s" % resid))
#         return str(resid)


    """
    xsm: Probably useless
    This function return the renumbered id of the first AA of the variable domain of the IG

                    IMGT   IMGT_DOMAIN  IMGT_file   PDB        residue
                  domain   numbering    numbering   numbering 
    indices:         0            1         2       3           4      5
    exple line:     VH           1V         1       1          GLN     Q

    In particular, the first column contains the specification of the 
    domain id, from which one can infer whether the Heavy or Ligh chain
    is being processed.

    # xfc: renum of the first AA of the variable domain
    def record_imgt_renumbering(self, imgt_pdb_fn, ig_ag_spec):
       
        try:
            self.infer_renumber_filename(imgt_pdb_fn)
            # load the file, and parse it
            with open(self.imgt_renum_filename, "r") as imgt_num_fp:
                # print "\n+++Loading renumbering file ",self.imgt_renum_filename

            # <IMGT domain>	<IMGT domain numbering>	<IMGT a.a. numbering>  <PDB a.a. numbering>  <Res. (3 letters code)>	<Residue (1 letter code)>
            # VH	1V	1 	1	GLU	E
            # VH	2V	2 	2	VAL	V
            # VH	3V	3 	3	GLN	Q

            # we record the <IMGT file numbering> field
            for line in imgt_num_fp.readlines():
                words = line.split()    
                if len(words) == 6:
                    ig_ag_spec.record_imgt_renumbering(words[0],words[2])

            
        # handle the exception raised    
        except IMGT_exception as e:
            print e

    """

class IMGT_IG_Ag_specification(IMGT_specification_base):


    ## TODO: what is this doing?
    def record_imgt_renumbering(self,domain_desc,rnumber):
        for c in  self.chains_infos:
            c.record_imgt_renumbering(domain_desc,rnumber)

            
    ## What is this doing?
    def get_H_or_L_chain_variable_domain_one_imgt_renumber(self, HL_enum_entry):
        # L chain sought
        if HL_enum_entry == HL_enum.L:
            if self.chains_infos[0].is_light_chain():
                return self.chains_infos[0].get_variable_domain_one_imgt_renumber()
            elif self.chains_infos[1].is_light_chain():
                return self.chains_infos[1].get_variable_domain_one_imgt_renumber()
        # H chain sought    
        elif HL_enum_entry == HL_enum.H:
            if self.chains_infos[0].is_heavy_chain():
                return self.chains_infos[0].get_variable_domain_one_imgt_renumber()
            elif self.chains_infos[1].is_heavy_chain():
                return self.chains_infos[1].get_variable_domain_one_imgt_renumber()       
            
        # still here?
        str = "Could not find the H or L chain"
        raise IMGT_exception(str)
 

    # TODO Probably useless
    # return a key which characterizes the Heavy-chain + Light-chain  + Ligand
    # used to manage IMGT_streams
    def get_HL_ligand_key(self):
        #print self.receptors_infos[0].receptor_label+"_"+self.ligands_infos[0].ligand_type
        return self.receptors_infos[0].receptor_label+"_"+self.ligands_infos[0].ligand_type


   
    # TODO still useful?
    # Example line, see str1 str2 str3 below:
    #"1dqj.pdb"	"C"	"AB"	"AA_P_L"	"AA_P_R"	"lysozyme"	"Anti-lysozyme antibody hyhel-63"	" "	" "	"2.00"	"antigen type=protein"
    #1.pdb   2.chain  3.chain   4.class1   5.class2      
    #6.data1 7.data2  8.annot1  9.annot2  
    #10.RES     11.comments
    def dump_infos_for_binding_patches_for_noel(self):
            
            # map used to specify the sub-family of the complex, based on the ligand type
            sub_fam = {"Carbohydrate":"Carb", "Chemical":"Chem" , "DNA":"DNA", 
                       "Ion":"Ion", "Protein":"Prot", "Peptide":"Pept", "RNA":"RNA"}
            
            # Heavy+Light chains, and antigen
            HL = self.get_H_chain_id()+self.get_L_chain_id()
            ag = self.ligands_infos[0].chain_ids[0]

            fname = self.file_name
            fname = re.sub("files/","",fname)
            
            lig_type = self.ligands_infos[0].get_ligand_type()
            if lig_type in sub_fam:
                partner_a_spec = "AA_%s_R" % (sub_fam[lig_type])
                partner_b_spec = "AA_%s_L" % (sub_fam[lig_type])
            else:
                partner_a_spec = "AA_OTHER:%s_R" % (lig_type)
                partner_b_spec = "AA_OTHER:%s_L" % (lig_type)

            str1 = ("\"%s\"\t\"%s\"\t\"%s\"\t\"%s\"\t\"%s\"") % (fname,HL,ag,partner_a_spec,partner_b_spec)

            pname = self.receptors_infos[0].get_protein_name()
            lname = self.ligands_infos[0].get_ligand_info()
            str2 = ("\"%s\"\t\"%s\"\t\"\"\t\"\"") % (pname,lname)
            
            str3 = ("%s\t\"\"") % self.get_resolution()
            
            str4 = ("\"HLrenum: %s %s\"") %  (self.get_H_or_L_chain_variable_domain_one_imgt_renumber(HL_enum.H),
                 self.get_H_or_L_chain_variable_domain_one_imgt_renumber(HL_enum.L))
            
            str = ("%s\t%s\t%s\tAAA\t%s") % (str1,str2,str3,str4)
            print str
            return str

    # TODO still usefull?
    # xfc-todo-arc: to be rewritten as follows: 
    # using IMGT_proteolytic_frags_aka_receptors_labels, 
    # check whether the domain label is in 
    # self.H_receptor2domains  or self.L_receptor2domains
    def is_light_or_heavy_variable_domain_label(self,domain_label):
        sys.exit("function to be rewritten")
#         # first chain
#         if self.chains_infos[0].is_my_variable_domain_label(domain_label):
#             return self.chains_infos[0].get_HL_type()
#         # second chain
#         elif self.chains_infos[1].is_my_variable_domain_label(domain_label):
#             return self.chains_infos[1].get_HL_type()
#         else: 
#             #self.chains_infos[0].dump()
#             #self.chains_infos[1].dump()
#             #sys.exit(("Pb with domain label here-3; not found <%s>"%label))
#             return "skip"

   

#i################################################################################

class IMGT_file_specification(IMGT_specification_base):

    ## TODO what is this doing?
    def record_imgt_renumbering(self,domain_desc,rnumber):
        for c in  self.chains_infos:
            c.record_imgt_renumbering(domain_desc,rnumber)

    ## TODO what is this doing?
    def get_H_or_L_chain_variable_domain_one_imgt_renumber(self, HL_enum_entry):
        # L chain sought
        if HL_enum_entry == HL_enum.L:
            if self.chains_infos[0].is_light_chain():
                return self.chains_infos[0].get_variable_domain_one_imgt_renumber()
            elif self.chains_infos[1].is_light_chain():
                return self.chains_infos[1].get_variable_domain_one_imgt_renumber()
        # H chain sought    
        elif HL_enum_entry == HL_enum.H:
            if self.chains_infos[0].is_heavy_chain():
                return self.chains_infos[0].get_variable_domain_one_imgt_renumber()
            elif self.chains_infos[1].is_heavy_chain():
                return self.chains_infos[1].get_variable_domain_one_imgt_renumber()       
            
        # still here?
        str = "Could not find the H or L chain"
        raise IMGT_exception(str)

    
    ## Probably useless
    def get_HL_ligand_key(self):
        #print self.receptors_infos[0].receptor_label+"_"+self.ligands_infos[0].ligand_type
        return self.receptors_infos[0].receptor_label+"_"+self.ligands_infos[0].ligand_type


#i################################################################################

class IMGT_chain:



    ## TODO: what is this doing?
    def get_variable_domain_one_imgt_renumber(self):
        return self.variable_domain_one_imgt_renumber
    
    ## TODO: what is this doing?
    def record_imgt_renumbering(self, domain_desc, rnumber):
        if self.variable_domain_description == "":
            str = "Variable domain description not set aborting renumbering"
            raise IMGT_exception(str)
            
        if  self.variable_domain_description == domain_desc and \
                self.variable_domain_one_imgt_renumber == -1:
            self.variable_domain_one_imgt_renumber = rnumber
            


#i################################################################################

class IMGT_analyzer:
# in function process current file
# in loop over IG_specs (now IG_Ag_spec)

    # xsm: FIXME. Broken now that we may have several complexes for a single file.
    # there should be two renumbering map for each complex instead of two for each file.
    # Since it was unused I have not fixed it yet.
    # load renumbering maps
    # pdb.set_trace() # xfc-noel
    # self.imgt_renumberer.record_imgt_renumbering(self.current_file, IG_spec)
    # self.imgt_renumberer.fill_renumbering_maps_variable_domains(self.current_file, IG_spec, 
    #                                                             self.HC_renum_seqnum_ic_imgt2pdb, 
    #                                                             self.LC_renum_seqnum_ic_imgt2pdb)


#i################################################################################



#i################################################################################

## Class IMGT_renumbering : mapping residues ids from IMGT to those of the original PDB file

#i################################################################################


class IMGT_renumbering:

    """ 
    OBSOLTETE BY THE TIME OF THE arc SUBMISSION
    This class sets two dictionaries HC_renum_seqnum_ic_imgt2pdb and
    LC_renum_seqnum_ic_imgt2pdb, for the H and L chains respectively, to map the
    residues ids from the IMGT numbering to the nubering of the original
    PDB. Two dictionaries are set, namely:
    HC_renum_seqnum_ic_imgt2pdb : dico for heavy chain
    LC_renum_seqnum_ic_imgt2pdb : dico for light chain
    """

    def __init__(self):
        self.imgt_renum_filename=""

    def infer_renumber_filename(self, imgt_pdb_fn):
        # if we have an absolute path
        pdb_fn = os.path.split(imgt_pdb_fn)[1]
        
        # directories
        pdb_dir = os.path.split(imgt_pdb_fn)[0]
        renum_dir = "%s/%s" % (os.path.split(pdb_dir)[0],"IMGT3DNumComp")
        
        re_renum=re.compile("(\w\w\w\w)-(\w\w\w\w).pdb")
        rem_renum = re_renum.match(pdb_fn)
        if rem_renum:
            self.imgt_renum_filename = "%s/%s-NUMBERINGCOMP-%s.pdb" % \
                (renum_dir,rem_renum.group(1),rem_renum.group(2))
            print self.imgt_renum_filename
            
        # check    
        if not rem_renum or not os.path.isfile(self.imgt_renum_filename):
            exc_str = "IMGT exception, missing renumbering file for <%s>" % self.imgt_renum_filename
            raise IMGT_exception(exc_str)

    """
    This function return the renumbered id of the first AA of the variable domain of the IG

                    IMGT   IMGT_DOMAIN  IMGT_file   PDB        residue
                  domain   numbering    numbering   numbering 
    indices:         0            1         2       3           4      5
    exple line:     VH           1V         1       1          GLN     Q

    In particular, the first column contains the specification of the 
    domain id, from which one can infer whether the Heavy or Ligh chain
    is being processed.
    """
    # xfc: renum of the first AA of the variable domain
    def record_imgt_renumbering(self, imgt_pdb_fn, ig_ag_spec):
       
        try:
            self.infer_renumber_filename(imgt_pdb_fn)
            # load the file, and parse it
            with open(self.imgt_renum_filename, "r") as imgt_num_fp:
                print "\n+++Loading renumbering file ",self.imgt_renum_filename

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



    # xfc: from ammads' period; check and rewrite    
    def fill_renumbering_maps_variable_domains(self, imgt_pdb_fn, ig_ag_spec, 
                                               HC_renum_seqnum_ic_imgt2pdb, LC_renum_seqnum_ic_imgt2pdb):
 
        """
        This function fills the renumbering map for those residues of the variable domains
        of the H and L chains.
        
        This maps are filled from the IMGT renumbering files, which contain
        the renumbering for all domains of the H and L chains.  The format of
        this file is the following:

                        IMGT   IMGT_DOMAIN  IMGT_file   PDB        residue
                      domain   numbering    numbering   numbering 
        indices:         0            1         2       3           4      5
        exple line:     VH           1V         1       1          GLN     Q

        In particular, the first column contains the specification of the 
        domain id, from which one can infer whether the Heavy or Ligh chain
        is being processed.
        """
       
        self.infer_renumber_filename(imgt_pdb_fn)
        print "\n+++Loading renumbering file ",self.imgt_renum_filename
        with open(self.imgt_renum_filename, "r") as imgt_num_fp:
            
            # <IMGT domain>	<IMGT domain numbering>	<IMGT file numbering>	<PDB numbering>	<Residue (3 letters code)>	<Residue (1 letter code)>
            # VH	1V	1 	1	GLU	E
            # VH	2V	2 	2	VAL	V
            # VH	3V	3 	3	GLN	Q
            line_number = 0
            for line in imgt_num_fp.readlines():
                line_number += 1
                words = line.split()    
                if len(words) == 6:
                    status = ig_ag_spec.is_light_or_heavy_variable_domain_label(words[0])
                    #print "status ",words[0]," ",status
                    fixed_seqnum = IMGT_renum_1000.fix_imgt_seqnum_ic(imgt_pdb_fn, line_number, words[2])
                    if status == HL_enum.H:
                        HC_renum_seqnum_ic_imgt2pdb[fixed_seqnum] = words[3]
                    elif status == HL_enum.L:
                        LC_renum_seqnum_ic_imgt2pdb[fixed_seqnum] = words[3]                    

        print ("---Renumbering maps: number of entries for H and L chains: %d %d\n" % 
               (len(HC_renum_seqnum_ic_imgt2pdb),len(LC_renum_seqnum_ic_imgt2pdb)))
        #dump_hash_table(LC_renum_seqnum_ic_imgt2pdb, "haha")



   
#i################################################################################

## Class IMGT Renum 1000

#i################################################################################
class IMGT_renum_1000:


   ## Function to set the residue ids in range of CDRs, if they are above 1000
    @staticmethod
    def fix_imgt_seqnum_ic(fname, line_number, resid):

        """
        The third column of an IMGT renumbering file has been designed to
        highlight domains: the integer is increased of 1000 upon passing to
        the next domain. For example, for a heavy chain which has 5 domains,
        the a.a. will be numbered in the range 4000+. Note that this strategy
        is valid since an upper bound on the number of AA of a domain is say
        400.

        On the other hand, in the collier de perle, indices are always
        < 1000. Thus, in this funcion, we fetch the number < 1000
        associated to the IMGT number.
        """
        if(resid.isdigit()):
            if(int(resid) >= 1000):
                st_digit=resid[0]
                resid=int(resid)%(1000*int(st_digit))               
        # res seq number followed by an insertion code        
        else:     
            # sys.exit( ("Renumbering, here is a non digit case %s" % resid) )
            # example: rfiles/IMGT3DFlatFiles/IMGT-1YEJ.pdb
            re_literal=re.compile(r"(\d+)(\D)")
            rem=re_literal.match(resid)   
            if rem:        
                sub_key=rem.group(1)
                if(int(sub_key) >= 1000):
                    st_digit=sub_key[0]
                    sub_key=int(sub_key) % (1000*int(st_digit))
                    resid=str(sub_key)+rem.group(2)
            else:
                raise Renumbering_exception(fname, line_number, resid)
                #sys.exit(("Problem in fixing the following renumbering %s" % resid))
        return str(resid)



#i################################################################################

## Class Renumbering_exception: a residue position in an IMGT renumbering file
# could not be interpreted as a number

#i################################################################################

class Renumbering_exception(Exception):
    def __init__(self, fname, lnumber, value):
        self.file_name =  os.path.basename(fname)
        self.line_number = lnummber
        self.value_found = value 

    def __str__(self):
        return "Renumbering_exception in file <%s> line %d: found %s instead of a number" % \
            (self.file_name, self.line_number, self.value_found)

    def __repr__(self):
        return "Renumbering_exception(file_name=%r, line_number=%r, value_found=%r" % \
            (self.file_name, self.line_number, self.value_found)



#i################################################################################
# in PDB.py


## OLD
## PDB module
# get_record_from_pdb_line
# check occurences of str() : pb with types

##################################################################################
## PDB stuff
##################################################################################
##--------------------------------------------------------------------------------
## In: 
##   iatoms__2__pdb_and_cdr_info = (atomid, CDRindex)
##   atomid = key against which the pdbline is taken 
##   field = name of the record 
## Out:
##   required field
#note that a range means first-past_the_end

#http://www.wwpdb.org/documentation/format23/sect9.html

# COLUMNS      DATA TYPE        FIELD      DEFINITION
# ------------------------------------------------------
#  1 -  6      Record name      "ATOM    " 
#  7 - 11      Integer          serial     Atom serial number.
# 13 - 16      Atom             name       Atom name.
# 17           Character        altLoc     Alternate location indicator.
# 18 - 20      Residue name     resName    Residue name.
# 22           Character        chainID    Chain identifier.
# 23 - 26      Integer          resSeq     Residue sequence number.
# 27           AChar            iCode      Code for insertion of residues.

# 31 - 38      Real(8.3)        x          Orthogonal coordinates for X in 
#                                          Angstroms
# 39 - 46      Real(8.3)        y          Orthogonal coordinates for Y in 
#                                          Angstroms
# 47 - 54      Real(8.3)        z          Orthogonal coordinates for Z in 
#                                          Angstroms
# 55 - 60      Real(6.2)        occupancy  Occupancy.
# 61 - 66      Real(6.2)        tempFactor Temperature factor.
# 77 - 78      LString(2)       element    Element symbol, right-justified.
# 79 - 80      LString(2)       charge     Charge on the atom.

# for string : we may apply a strip()to remove blanks
# for numbers : we cast them for later use
##--------------------------------------------------------------------------------

# def get_field_from_pdbline(iatoms__2__pdb_and_cdr_info, atomid, field):
  
#     #record name
#     if(field == "record_name"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][0:6].strip()
#     #atom serial number
#     elif(field == "atom_serial_number"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][6:11].strip()
#     #atom name
#     elif(field == "atom_name"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][12:16]
#     #alternate location indicator
#     elif(field == "alt_location"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][16:17]
#     #residue name
#     elif(field == "res_name"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][17:20]
#     #chain id
#     elif(field == "chain_id"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][21:22]
#     #residue sequence number
#     elif(field == "res_seqnum"):
#         return int(iatoms__2__pdb_and_cdr_info[atomid][0][22:26])
#     #insertion code ... in general a blank " "
#     elif(field == "res_insertion_code"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][26:27]
#     # res sequence number and insertion code
#     elif(field == "res_seqnum_ic"):
#         return iatoms__2__pdb_and_cdr_info[atomid][0][22:27].strip()
#     #x coord
#     elif(field == "xcoord"):
#         return float(iatoms__2__pdb_and_cdr_info[atomid][0][30:38])
#     # y coord
#     elif(field == "ycoord"):
#         return float(iatoms__2__pdb_and_cdr_info[atomid][0][38:46])
#     # z coord
#     elif(field == "zcoord"):
#         return float(iatoms__2__pdb_and_cdr_info[atomid][0][46:54])
#     # occupancy
#     elif(field == "occupancy"):
#         return float(iatoms__2__pdb_and_cdr_info[atomid][0][54:60])
#     elif(field == "temp_factor"):
#         return float(iatoms__2__pdb_and_cdr_info[atomid][0][60:66])
#     else:
#         sys.exit("Unknown string %s" % field)




## Sorting res_seqnum_ic, which might consist of a number and a letter. exple:
#before: L=['101A', '50A', '50B', '50Z', '50', '99', '101', '50B']
# LL sorted(L, cmp=less_resid)
# after: ['50', '50A', '50B', '50B', '50Z', '99', '101', '101A']
##-------------------------------------------------------------------------------
# example decompositions:
# "52A" -> 52,"A",True
# "61" -> 61," ",False
def res_seqnum_ic_decomposition(resid):
    
    re_resid=re.compile("(\d+)(\D)")
    rem=re_resid.match(resid)
    if rem:
        return int(rem.group(1)), rem.group(2), True   
    else:
        return int(resid)," ",False

def seqnum_ic_less(ida, idb):
    """ 
    This funciton is a less operator for the seqnum+insertion code of a residue
    
    """


    #analyse the two resids
    a_seqnum,a_ic,a_mix = res_seqnum_ic_decomposition(ida)
    b_seqnum,b_ic,b_mix = res_seqnum_ic_decomposition(idb)
        
    #numbers different : done
    if(a_seqnum != b_seqnum):
        return a_seqnum-b_seqnum
    #else: compare char after conversion to int
    else:
        return ord(a_ic)-ord(b_ic)

def seqnum_ic_consecutive(ida, idb):

    #analyse the two resids
    a_seqnum,a_ic,a_mix = res_seqnum_ic_decomposition(ida)
    b_seqnum,b_ic,b_mix = res_seqnum_ic_decomposition(idb)
        
    #numbers different : done
    if(a_seqnum != b_seqnum):
        return abs(a_seqnum-b_seqnum) == 1
    #else: compare char after conversion to int
    else:
        return abs(ord(a_ic)-ord(b_ic))==1

# infer the name of the original PDB dile
def infer_original_pdb_filename(imgt_pdb_fn):
    
    ori_pdb_fn = os.path.split(imgt_pdb_fn)[1]
    re_pdb = re.compile("(\w\w\w\w)-(\w\w\w\w).pdb")
    rem_pdb = re_pdb.match(ori_pdb_fn)
    if rem_pdb:
       ori_pdb_fn = "%s/mols_archives/IMGT3D_original_pdb_files/%s.pdb" % (getenv_or_die("HOME"),rem_pdb.group(2).lower())
       return ori_pdb_fn
    else:
        sys.exit( ("Fatal error: could not infer original filename for %s" % imgt_pdb_fn) )
        
def copy_modify_PDB_ligand_label(pdb_fn):
    
    #HETATM 3391 ZN    ZN L 601      27.431  35.404  71.116  1.00 30.11          ZN
    re_ligand_label=re.compile("HETATM(\s\d+\s+\w+\s+)(\w+)(\s\S+)")
    fp_old = open(pdb_fn, 'r')
    #mod_pdb_fn=pdb_fn.split("/")[6]
    mod_pdb_fn = os.path.split(pdb_fn)[1]
    print  mod_pdb_fn
    #sys.exit( ("fc. validate this modif before integrating it <%s>" % mod_pdb_fn) )

    fp_modified_name = "%s/mols_archives/IMGT3D_original_pdb_files/modified_pdb_files/%s" % (getenv_or_die("HOME"),mod_pdb_fn)
    fp_modified= open(fp_modified_name,'w')
    while True:
        line = fp_old.readline()
        if len (line)==0:break
        rem_ligand_label= re_ligand_label.search(line)
        if rem_ligand_label:
            #print rem_ligand_label.group(1),
            #print rem_ligand_label.group(2)
            #print rem_ligand_label.group(3) 
            if not(rem_ligand_label.group(2) == 'HOH'):
                       line=line.replace(rem_ligand_label.group(3), ' Z')
        
        fp_modified.write(line)
        
    fp_modified.close()
    fp_old.close()
    return fp_modified_name



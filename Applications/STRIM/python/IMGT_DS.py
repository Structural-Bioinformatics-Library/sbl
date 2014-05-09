# file IMGT_DS
## @package STRIM

import pdb
import re
import sys
import os.path

import PDB                                      # PDB parsing

from HL_chain_enum import HL_enum
from Exception_handling import *

# logging stuff
import logging
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)

# create a file handler
log_handler = logging.FileHandler('strim.log')
log_handler.setLevel(logging.INFO)
logger.addHandler(log_handler)
# No output on stdout
logger.propagate = False
# end logging stuff


#i################################################################################

# Class IMGT_ligand: specification of a ligand as found in the "ligand(s)" section
# of IMGT annotations in IMGT-PDB files.

#i################################################################################

# REMARK 410 ligand(s)
# REMARK 410 Lysozyme C [hen egg white] (HEL) EC:3.2.1.17                      
# REMARK 410 IMGT receptor type
# REMARK 410 
# REMARK 410 IMGT receptor description
# REMARK 410 Protein                                                           
# REMARK 410 Species
# REMARK 410 Gallus gallus (Chicken)                                           
# REMARK 410 Chain ID
# REMARK 410 1vfb_C      

# REMARK 410 ligand(s)
# REMARK 410 Manganese (II) Ion                                                
# REMARK 410 IMGT receptor type
# REMARK 410 
# REMARK 410 IMGT receptor description
# REMARK 410 Ion                                                               
# REMARK 410 Species
# REMARK 410 Chain ID
# REMARK 410 1mhp_2

##\addPackageComponent{STRIM, IMGT_ligand, Contains the information parsed in a ligand block., Contains the information parsed in a ligand block.}
class IMGT_ligand:

    ## Constructor
    def __init__(self):
        self.ligand_type = ""
        self.ligand_info = ""
        self.chain_ids = set()
        self.lengths = {}

    ## Add the ID of chain to the ligand
    def add_chain_id(self,id):
        self.chain_ids.add(id)
        # self.chain_ids.append(id)

    ## Return the chains making this ligand
    def get_chain_ids(self):
        return self.chain_ids

    ## Assign a type to the ligand (e.g. "Chemical", "Protein")
    def set_ligand_type(self,label):
        self.ligand_type=label

    ## Return the type of the ligand
    def get_ligand_type(self):
        return self.ligand_type

    ## Assign a name to the ligand (e.g. "Envelope glycoprotein gp120")
    def set_ligand_info(self,info):
        self.ligand_info=info

    ## Return the the name of the ligand
    def get_ligand_info(self):
        return self.ligand_info

    ## increment the length of a chain in the ligand
    def increment_chain_length(self, chain_id):
        if chain_id not in self.lengths:
            self.lengths[chain_id] = 1
        else:
            self.lengths[chain_id] += 1

    ## set the length of a chain in the ligand
    def set_chain_length(self, chain_id, length):
        self.lengths[chain_id] = length

    ## return the length a a chain
    def get_chain_length(self, chain_id):
        if chain_id in self.lengths:
            return self.lengths[chain_id]
        return 0
        
    ## __str__
    def __str__(self):
        info = "+-+IMGT::Ligand-dump <%s> has chain_ids: %s with lengths %s\n" \
               % (self.ligand_type, self.chain_ids, self.lengths)
        info += "    IMGT::Ligand-info <%s>" % self.ligand_info
        return info

    def __repr__(self):
        return "IMGT_ligand(ligand_type=%r, ligand_info=%r, chain_ids=%r, lengths=%r)" % \
            (self.ligand_type, self.ligand_info, self.chain_ids, self.lengths)
    

#i################################################################################

## Class IMGT_receptor: specification of a receptor as found in the "IMGT protein 
# name" section of IMGT annotations in PDB IMGT-files. 

#i################################################################################

# we just found line0, and proceed with the subsequent ones:
# see function parse_receptor_block()

# Value returned : 0 or 1 depending on whether the receptor is that of an Ig

##\addPackageComponent{STRIM, IMGT_receptor, Contains the information parsed in a receptor block., Contains the information parsed in a receptor block.}
class IMGT_receptor:

    ## Constructor
    def __init__(self):
        self.protein_name = ""
        self.receptor_label = ""
        self.species = ""
        self.chain_ids_list = set()
        # self.chain_ids_list=list()
        
    ## Assign a name to the receptor (e.g. "IG") 
    def set_protein_name(self, pname):
        self.protein_name = pname

    ## Return the name of the receptor
    def get_protein_name(self):
        return self.protein_name

    ## Assign a label to the receptor
    def set_receptor_label(self, rec):
        self.receptor_label=rec
       
    ## Assign the name of the species from which the
    # receptor comes from
    def set_species(self, name):
        self.species = name

    ## Return the name of the species from which the
    # receptor comes from
    def get_species(self, name):
        return self.species

    ## Return the label of the receptor
    def add_chain_id(self,id):
        # self.chain_ids_list.append(id)
        self.chain_ids_list.add(id)
        
    ## Predicate: is the chain ID in this receptor?
    def has_chain_id(self, id):
        return id in self.chain_ids_list

    ## __str__
    def __str__(self):
        return "+-+IMGT::Receptor label <%s> from <%s> with chain_ids %s" % \
        (self.receptor_label, self.species, self.chain_ids_list)

    def __repr__(self):
        return "IMGT_receptor(protein_name=%r, receptor_label=%r, species=%r, chain_ids_list=%r)" % \
            (self.protein_name,  self.receptor_label, self.species, self.chain_ids_list)


#i################################################################################

## Class IMGT_cdr: represents a CDR in a given chain
# Mainly used to dump a VMD savestate with colored CDRs

#i################################################################################

##\addPackageComponent{STRIM, IMGT_cdr, Contains the information about a CDR and methods for displaying it in VMD., Contains the information about a CDR and methods for displaying it in VMD.}
class IMGT_cdr:

    ## Constructor
    def __init__(self, ch_id, hl_type,  cdrid):
        self.chain_id = ch_id
        self.HL_type = hl_type
        self.cdr_id = cdrid
 
    ## Return the VMD color code for the current CDR.
    def get_vmd_cdr_color(self):        
        # The 6 CDRs are colored to match the IMGT coloring scheme as closely as possible,
        # considering the lack of flexibility of VMD when it comes to colors    .    

        # H, CDR 1: red
        if self.HL_type == HL_enum.H and self.cdr_id == 1: return 1
        # H, CDR 2: orange
        if self.HL_type == HL_enum.H and self.cdr_id == 2: return 3
        # H, CDR 3: purple
        if self.HL_type == HL_enum.H and self.cdr_id == 3: return 11

        # L, CDR 1: blue
        if self.HL_type == HL_enum.L and self.cdr_id == 1: return 23
        # L, CDR 2: green
        if self.HL_type == HL_enum.L and self.cdr_id == 2: return 7
        # L, CDR 3: "dark" green
        if self.HL_type == HL_enum.L and self.cdr_id == 3: return 20

    ## Return a string giving the bounds, in term of residue positions,
    # of the current CDR.
    def get_cdr_bounds_for_vmd (self):
        if self.cdr_id == 1:
            return "(resid >=27 and resid<=38)"

        if self.cdr_id == 2: 
            return "(resid >=56 and resid<=65)"
            
        if self.cdr_id == 3: 
            return  "(resid >=105 and resid<=117)"


    ## Print VMD commands to highlight the current CDR and color it.
    def vmd_dump(self, fn):
        with open(fn, "a") as fp:
            ## First selection: all AA of the CDR
            #mol representation VDW 1.000000 8.000000

            str = "chain %s and %s" % (self.chain_id, self.get_cdr_bounds_for_vmd())
        
            fp.write(("\n\n# chain %s, selection for cdr %s\n" % (self.chain_id,self.cdr_id)))
            #fp.write("mol representation VDW 1.000000 8.000000\n")
            #fp.write("mol representation NewRibbons 0.660000 15.000000 3.020000 0\n")
            fp.write("mol representation Licorice 0.2\n")
            fp.write( ("mol color ColorID %s\n" % self.get_vmd_cdr_color()) )
            fp.write(("mol selection { %s }\n" % str))
            fp.write("mol addrep top")

            ## Second selection: interface AA of the CDR
            ## create a representation and assign it to the molecule
            #mol representation Lines 1.000000
            #mol color Name
            #mol selection {all}
            #mol addrep top
        

    def __repr__(self):
        return "IMGT_cdr(chain_id=%r, HL_type=%r, cdr_id=%r)" % \
            (self.chain_id, self.HL_type, self.cdr_id)


#i################################################################################

## Class IMGT_chain: specification of an IG chain as found in the "Chain ID" section 
# of IMGT annotations in PDB IMGT-files. 

#i################################################################################

# Parsing IMGT chain block
# at this stage, we just grab the domain name and the lengths of the CDRs

# we just found line0, and proceed with the subsequent ones:
# REMARK 410 Chain ID                1vfb_A (1VFBA)
# REMARK 410 IMGT chain description  V-KAPPA
# REMARK 410 Chain amino acid sequence
# REMARK 410 [                                          V-REGION               
# REMARK 410 DIVLTQSPASLSASVGETVTITCRASGNIHNYLAWYQQKQGKSPQLLVYYTTTLADGVPSRFSGSG
# REMARK 410                             ] [J-REGION ]                         
# REMARK 410 SGTQYSLKINSLQPEDFGSYYCQHFWSTPRTFGGGTKLEIK                         
# REMARK 410 V-DOMAIN      IMGT domain description  V-KAPPA
# REMARK 410 V-DOMAIN      IMGT gene and allele     IGKV12-41*02, IGKV12-41*01 
# REMARK 410 V-DOMAIN      IMGT gene and allele     IGKJ1*01, IGKJ2*01         
# REMARK 410 V-DOMAIN      CDR-IMGT length          [6.3.9]
# REMARK 410 V-DOMAIN      Sheet composition        [A' B D E] [A" C C' C" F G]
# REMARK 410 V-DOMAIN                                [   CDR1   ]              
# REMARK 410 V-DOMAIN      DIVLTQSPASLSASVGETVTITCRASGNI......HNYLAWYQQKQGKSPQL
# REMARK 410 V-DOMAIN         [  CDR2  ]                                       
# REMARK 410 V-DOMAIN      LVYYT.......TTLADGVP.SRFSGSG..SGTQYSLKINSLQPEDFGSYYC
# REMARK 410 V-DOMAIN      [   CDR3    ]
# REMARK 410 V-DOMAIN      QHFWS....TPRTFGGGTKLEIK
# REMARK 410
# REMARK 410 Chain ID                1vfb_B (1VFBB)
# REMARK 410 IMGT chain description  VH
# REMARK 410 Chain amino acid sequence
# REMARK 410 [                                           V-REGION              
# REMARK 410 QVQLQESGPGLVAPSQSLSITCTVSGFSLTGYGVNWVRQPPGKGLEWLGMIWGDGNTDYNSALKSR
# REMARK 410                               ]N-A[   J-REGION   ]                
# REMARK 410 LSISKDNSKSQVFLKMNSLHTDDTARYYCARERDYRLDYWGQGTTLTVSS                
# REMARK 410 V-DOMAIN      IMGT domain description  VH
# REMARK 410 V-DOMAIN      IMGT gene and allele     IGHV2-6-7*01, IGHV2-6-7*02 
# REMARK 410 V-DOMAIN      IMGT gene and allele     IGHJ4*01                   
# REMARK 410 V-DOMAIN      CDR-IMGT length          [8.7.13]
# REMARK 410 V-DOMAIN      Sheet composition        [A' B D E] [A" C C' C" F G]
# REMARK 410 V-DOMAIN                                [   CDR1   ]              
# REMARK 410 V-DOMAIN      QVQLQESGP.GLVAPSQSLSITCTVSGFSL....TGYGVNWVRQPPGKGLEW
# REMARK 410 V-DOMAIN         [  CDR2  ]                                       
# REMARK 410 V-DOMAIN      LGMIWGD...GNTDYNSALK.SRLSISKDNSKSQVFLKMNSLHTDDTARYYC
# REMARK 410 V-DOMAIN      [   CDR3    ]
# REMARK 410 V-DOMAIN      ARERDYRLDYWGQGTTLTVSS

##\addPackageComponent{STRIM, IMGT_chain, Contains the information parsed in a chain id block., Contains the information parsed in a chain id block.}
class IMGT_chain:

    ## Constructor
    def __init__(self, fname):
        self.file_name = fname
        self.chain_id=""
        self.HL_type=""      # Heavy_chain or Light_chain; see infer_HL_enum() IMGT_HL_enum
        self.chain_description="" # VH-CH1 : a pair with the label of the Var domain followed by that of the Const
        self.v_gene_allele = ""
        self.j_gene_allele = ""
        self.cdrl = []
        self.variable_domain_description = ""
        self.cdrs_check_state = [0]*6
        self.cdr1 = None
        self.cdr2 = None
        self.cdr3 = None

    ## Assign three types of information to the current chain:
    # its ID, its type (H or L) and a description (e.g VH-CH1, L-KAPPA)
    def set_chain_infos(self, achainid, hl_type, achain_description):
        self.chain_id = achainid
        self.HL_type = hl_type
        self.chain_description = achain_description

        # we can set the CDRs since we have the chain_id
        self.cdr1 = IMGT_cdr(self.chain_id, self.HL_type, 1)
        self.cdr2 = IMGT_cdr(self.chain_id, self.HL_type, 2)
        self.cdr3 = IMGT_cdr(self.chain_id, self.HL_type, 3)


    def _check_and_truncate(self, name):
        tmp = name.split(",")
        if len(tmp) > 1:
            logger.warning("WARNING: several alleles found for file %s, chain %s. " % \
                           (self.file_name, self.chain_id) + \
                           "Only the first will be kept")
        return tmp[0].strip()
            
    def set_v_gene_allele(self, allele):
        self.v_gene_allele = self._check_and_truncate(allele)

    def get_v_gene_allele(self):
        return self.v_gene_allele

    def set_j_gene_allele(self, allele):
        self.j_gene_allele = self._check_and_truncate(allele)

    def get_j_gene_allele(self):
        return self.j_gene_allele

    ## Records if a residue was found at the start or stop position of the three CDRs.
    # Used to check that the numbering in the ATOM record are corresponding to CDRs.
    def update_cdrs_state(self, seq_num):
        # cdr 1 has started
        if seq_num == 27:
            self.cdrs_check_state[0] = 1
        # cdr 1 is complete
        elif seq_num == 38:
            self.cdrs_check_state[1] = 1
        # cdr 2 has started
        elif seq_num == 56:
            self.cdrs_check_state[2] = 1
        # cdr 2 is complete
        elif seq_num == 65:
            self.cdrs_check_state[3] = 1
        # cdr 3 has started
        elif seq_num == 105:
            self.cdrs_check_state[4] = 1
        # cdr 3 is complete
        elif seq_num == 117:
            self.cdrs_check_state[5] = 1

    ## Check that all start and stop position of the three CDRs have been recorded. 
    # Raises an exception otherwise
    # @throws Numbering_exception
    def check_cdrs_state(self):
        if sum(self.cdrs_check_state) != 6:
            raise Numbering_exception(self.file_name, self.chain_id, self.cdrs_check_state)
           
    ## Assign a variable domain description to the current chain (e.g. "V-KAPPA")
    def set_variable_domain_description(self,desc):
        self.variable_domain_description = desc

    ## Assign the length of the three CDRs of the current chain
    def set_cdr_lengths(self,a,b,c):
        self.cdrl = [a,b,c]

    ## Return the ID of the current chain 
    def get_chain_id(self):
        return self.chain_id

    ## Return the type (H, L) of the current chain
    def get_HL_type(self):
        return self.HL_type

    ## Predicate: is this a light chain?
    def is_light_chain(self):
        return self.HL_type == HL_enum.L

    ## predicate: is this a heavy chain?
    def is_heavy_chain(self):
        return self.HL_type == HL_enum.H
            
    ## __str__
    def __str__(self):
        info = "+-+IMGT::chain spec<chain_id:%s; HL_type:%s; VJ types: %s %s; chain_description:%s; lengths:%s>\n" % \
               (self.chain_id, self.HL_type, self.v_gene_allele, self.j_gene_allele, self.chain_description, self.cdrl)
        info += "    with CDR states: %s" % self.cdrs_check_state
        return info

    def __repr__(self):
        return ("IMGT_chain(HL_type=%r, chain_description=%r, v_gene_allele=%r, j_gene_allele=%r, cdrl=%r, variable_domain_description=%r, " % \
                (self.HL_type, self.chain_description, self.v_gene_allele, self.j_gene_allele, self.cdrl, self.variable_domain_description) + 
                "cdrs_check_state=%r, " % \
                (self.cdrs_check_state) +
                "cdr1=%r, cdr2=%r, cdr3=%r" % (self.cdr1, self.cdr2, self.cdr3))



#i################################################################################

## Class IMGT_specification_base: class gathering the common features of 
# IMGT_file_specification and IMGT_IG_Ag_specification

#i################################################################################

##\addPackageComponent{STRIM, IMGT_specification_base, Common features for global specifications., Common features for global specifications.}
class IMGT_specification_base(object):
    def __init__(self, fname):
        self.file_name = fname
        self.ligands_infos = []
        #how many ligands of each type?
        self.ligands_counts = {}
        self.resolution = -1

    ## Set the resolution of the data
    def set_resolution(self,r):
        self.resolution = r

    ## Return the resolution of the data
    def get_resolution(self):
        return self.resolution

     ## Return the file name.
    def get_file_name(self):
        return self.file_name

    ## Add a ligand to the current complex.
    def add_ligand_info(self, lig):
        self.ligands_infos.append(lig)

        #new ligand type?
        ltype = lig.get_ligand_type() 
        if ltype in self.ligands_counts:
            self.ligands_counts[ltype] += 1
        else:
            self.ligands_counts[ltype] = 1



#i################################################################################

## Class IMGT_IG_Ag_specification: specification of a canonical IG - Ag complex.
# It should contain one receptor, H chain, one L chain and one or more ligand 
# chains.
# @extends IMGT_specification_base

#i################################################################################

##\addPackageComponent{STRIM, IMGT_IG_Ag_specification, Contains the information about a complex (one receptor composed of one H and one L chain\, one or more Ag chains bound by the receptor)., Contains the information about a complex (one receptor composed of one H and one L chain\, one or more Ag chains bound by the receptor).}
class IMGT_IG_Ag_specification(IMGT_specification_base):

    """
    The specification of an IG - Ag complex. The fields are those found in the IMGT 
    file: receptor, chains, ligands, resolution.
    """

    ## Constructor
    def __init__(self, fname):
        super(IMGT_IG_Ag_specification, self).__init__(fname)
        self.receptor_info = None
        self.h_chain = None
        self.l_chain = None

    ## Assign a receptor to the current complex.
    def set_receptor_info(self,rec):
        self.receptor_info = rec

    ## Assign a chain to the current complex.
    def set_chain_info(self, chain):
        if chain.is_heavy_chain():
            if self.h_chain is None:
                self.h_chain = chain
            else:
                raise IMGT_exception("IMGT_IG_Ag_specification already has a heavy chain")
        elif chain.is_light_chain():
            if self.l_chain is None:
                self.l_chain = chain
            else:
                raise IMGT_exception("IMGT_IG_Ag_specification already has a light chain")
        else:
            raise IMGT_exception("Chain %s has unknown type <%s>" % (chain.chain_id, chain.get_HL_type()))


    ## Check if the current complex has several ligand types 
    # @throws Multiple_ligands_types_exception
    def check_ligand_types_number(self):
        lig_types = set()
        for ligand in self.ligands_infos:
            lig_types.add(ligand.ligand_type)
        if len(lig_types) > 1:
            raise Multiple_ligands_types_exception(self)
        
    ## Check if the current complex has several ligand 
    # @throws Multiple_ligands_chains_exception
    def check_ligand_chains_number(self):
        if len(self.ligands_infos) > 1:
            raise Multiple_ligands_chains_exception(self)

    ## Check if the CDRs have been well humbered in both chains
    # @throws IMGT_exception
    def check_chains_cdrs(self):
        self.h_chain.check_cdrs_state()
        self.l_chain.check_cdrs_state()
            
    ## Return the ID of the H chain
    # @throws IMGT_exception
    def get_H_chain_id(self):
        if self.h_chain is not None:
            return self.h_chain.chain_id
        else:
            raise IMGT_exception("Did not find the Heavy chain")
            
    ## Return the ID of the L chain
    # @throws IMGT_exception
    def get_L_chain_id(self):
        if self.l_chain is not None:
            return self.l_chain.chain_id
        else:
            raise IMGT_exception("Did not find the Light chain")


    ## Write header and footer information in a VMD savestate file.
    def vmd_header(self, vmd_fn, current_file, tag_beg_end):

        if tag_beg_end == "beg":
            with open(vmd_fn, "w") as fp:
                #fp.write( ("mol new %s/%s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % (os.getcwd(),current_file) ))
                fp.write( ("mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % (current_file) ))
                fp.write( ("mol delrep 0 top\n\n") )

                ## The first selection contains the whole PDB file
                fp.write("#Firs selection: whole PDB file\n")
                fp.write("mol representation NewCartoon\n")
                fp.write("mol color Name\n")
                fp.write("mol selection {all}\n")
                fp.write("mol addrep top\n\n")

                ligand_chains = ""
                for info in self.ligands_infos   :
                    for chain in info.chain_ids:
                        ligand_chains += "chain %s or " % chain
                
                # remove last "and "
                ligand_chains = ligand_chains[:-3]
                
                ## The second one contains the whole ligand
                #fp.write("mol representation Lines 1.000000\n") # nope: we do not see ions
                fp.write("#Second selection: the ligand\n")
                fp.write("mol representation CPK\n")
                fp.write("mol color Name\n")
                #fp.write( ("mol selection { chain %s} \n" % self.ligands_infos[0].chain_ids[0]) )
                fp.write( ("mol selection { %s} \n" % ligand_chains) )
                fp.write("mol addrep top\n\n")
            
                ## Note that the reps for the CDR are dumped from IMGT_cdr::vmd_dump

        elif tag_beg_end == "end":
            with open(vmd_fn, "a") as fp:
                #fp.write("\n\n# show all selections\n")
                #fp.write("mol showrep top 1 1  1 1 1  1 1 1\n")
                
                fp.write("\n\n# rename the main molecule\n")
                fp.write("mol rename top IgAb-complex\n")
      
  
    ## Write the complex information in a VMD savestate file.
    def vmd_all(self, current_file, nb, vmd_dir):
        vmd_fn = os.path.split(current_file)[1]
        vmd_fn = re.sub("\.pdb", "_%s.vmd" % nb, vmd_fn)
        vmd_fn = "%s/%s" % (vmd_dir, vmd_fn)
        
        if not os.path.isdir(vmd_dir):
            os.makedirs(vmd_dir)

        self.vmd_header(vmd_fn, current_file, "beg")
        # first chain
        self.h_chain.cdr1.vmd_dump(vmd_fn)
        self.h_chain.cdr2.vmd_dump(vmd_fn)
        self.h_chain.cdr3.vmd_dump(vmd_fn)
        # second chain
        self.l_chain.cdr1.vmd_dump(vmd_fn)
        self.l_chain.cdr2.vmd_dump(vmd_fn)
        self.l_chain.cdr3.vmd_dump(vmd_fn)
        
        self.vmd_header(vmd_fn, "dummy", "end")

    ## __str__
    def __str__(self):
        info = "+-+IG - Ag specification summary for %s:\n" %  self.file_name
        info += "%s\n" % self.receptor_info
        info += "%s\n" % self.h_chain
        info += "%s\n" % self.l_chain
        info += "Ligand(s):\n"
        for lig in self.ligands_infos:
            info += str(lig) + "\n"
        info += "    Ligand(s) type(s):"
        for ltype in self.ligands_counts:
            info += " %s(%d)" % (ltype, self.ligands_counts[ltype])
        info += "\n+-+RESOLUTION <%s> ANGSTROMS." % (self.resolution)
        return info
        
    def __repr__(self):
        return ("IMGT_IG_Ag_specification(file_name = %r, " % self.file_name +
                "receptor_info=%r, " % self.receptor_info + 
                "h_chain=%r, " % self.h_chain + 
                "l_chain=%r, " % self.l_chain +
                "ligands_infos=%r, "  % self.ligands_infos + 
                "ligands_counts=%r, " % self.ligands_counts +
                "resolution=%r)" % self.resolution)


#i################################################################################

## Class IMGT_file_specification: contains everything that has been parsed in the 
# file: resolution, receptors, ligands, chains
# @extends IMGT_specification_base

#i################################################################################

##\addPackageComponent{STRIM, IMGT_file_specification, Contains all the information parsed in a IMGT-PDB file., Contains all the information parsed in a IMGT-PDB file.}
class IMGT_file_specification(IMGT_specification_base):

    """
    The specification of a file. The fields are those found in the IMGT file: receptor,
    chains, ligands, resolution.    
    """

    ## Constructor
    def __init__(self, fname):
        super(IMGT_file_specification, self).__init__(fname)
        self.receptors_infos = list()
        self.heavy_chains_infos = list()
        self.light_chains_infos = list()

    ## Add a receptor to the current file spec
    def add_receptor_info(self,rec):
        self.receptors_infos.append(rec)

    ## Add a chain to the current file spec
    def add_chain_info(self,chain):
        if chain.HL_type == HL_enum.H:
            self.heavy_chains_infos.append(chain)
        elif chain.HL_type == HL_enum.L:
            self.light_chains_infos.append(chain)
        else:
            raise IMGT_exception("IMGT_file_spec.add_chain_info(): chain has no type")
            
            
    ## Check if the current file consists only in a canonical complex.
    def is_canonical(self):
        if len(self.receptors_infos) == 1 and len(self.heavy_chains_infos) == 1 and \
           len(self.light_chains_infos) == 1 and len(self.ligands_infos) == 1:
            return True
        return False

    ## If the current file contains only a is canonical comnplex
    # return the IMGT_IG_Ag_specification corresponding to that complex
    def to_IMGT_IG_Ag_specification(self):
        if not self.is_canonical():
            str = "Cannot convert IMGT_file specification to IMGT_IG_Ag_specification "
            str += "because it is not canonical."
            raise Stoichiometry_exception(self)
        IG_Ag_spec = IMGT_IG_Ag_specification(self.file_name)
        IG_Ag_spec.set_receptor_info(self.receptors_infos[0])
        IG_Ag_spec.set_chain_info(self.heavy_chains_infos[0])
        IG_Ag_spec.set_chain_info(self.light_chains_infos[0])
        IG_Ag_spec.add_ligand_info(self.ligands_infos[0])
        IG_Ag_spec.set_resolution(self.resolution)
        return IG_Ag_spec


    ## Check if the current file can be split into one or more
    # IMGT_IG_Ag_specification(s)
    def can_be_split(self):
        if len(self.heavy_chains_infos) >= 1 and len(self.light_chains_infos) >= 1 \
           and len(self.ligands_infos) > 0:
            return True
        return False

    ## Return the IMGT_chain corresponding to the chain id gven in parameter
    # or false if it does not exist in this file specification.
    def get_chain_by_chain_id(self, chain_id):
        for chain in self.heavy_chains_infos:
            if chain_id == chain.chain_id:
                return chain
        for chain in self.light_chains_infos:
            if chain_id == chain.chain_id:
                return chain
        return False
    # Return the IMGT_ligand corresponding to the chain id gven in parameter
    # or false if it does not exist in this file specification.
    def get_ligand_by_chain_id(self, chain_id):
        for chain in self.ligands_infos:
            if chain_id in chain.chain_ids:
                return chain
        return False


    ##  __str__
    def __str__(self):
        info = "+-+IMGT-PDB file specification summary for %s:\n" %  self.file_name
        info += "Receptors:\n"

        for rec in self.receptors_infos:
            info += str(rec) + "\n"

        info += "Heavy chains:\n"
        for hchain in self.heavy_chains_infos:
            info += str(hchain) + "\n" 

        info += "Light chains:\n"
        for lchain in self.light_chains_infos:
            info += str(lchain) + "\n" 

        info += "Ligand(s):\n"
        for lig in self.ligands_infos:
            info += str(lig) + "\n"

        info += "    Ligand(s) type(s):"
        for ltype in self.ligands_counts:
            info += " %s(%d)" % (ltype, self.ligands_counts[ltype])
        info += "\n+-+RESOLUTION <%s> ANGSTROMS.\n" % (self.resolution)
        return info
        
    def __repr__(self):
        return ("IMGT_file_specification(file_name = %r, " % self.file_name +
                "receptors_infos=%r, " % self.receptors_infos + 
                "heavy_chains_infos=%r, " % self.heavy_chains_infos + 
                "light_chains_infos=%r, " % self.light_chains_infos + 
                "ligands_infos=%r"  % self.ligands_infos +
                "ligands_counts=%r, " % self.ligands_counts +
                "resolution=%r)" % self.resolution)


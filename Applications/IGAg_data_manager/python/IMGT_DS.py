# file IMGT_DS
# @package IGAg_data_manager

import pdb
import re
import sys
import os.path

import PDB                                      # PDB parsing

from HL_chain_enum import HL_enum
from Exception_handling import *
import IMGT_bounds as imgt_bounds

# logging stuff
import logging
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)

# create a file handler
log_handler = logging.FileHandler('IGAg_data_manager_log.txt')
log_handler.setLevel(logging.INFO)
logger.addHandler(log_handler)
# No output on stdout
logger.propagate = False
# end logging stuff

##\sbl_add_package_internal_class{IGAg_data_manager,
##                             \class  IMGT_DS::IMGT_ligand
##                             \brief Contains the information parsed in a ligand block.
##                              \details Specification of a ligand as found in the \"ligand(s)\" section
## of IMGT annotations in IMGT-PDB files.
##
## REMARK 410 ligand(s)
## REMARK 410 Lysozyme C [hen egg white] (HEL) EC:3.2.1.17                      
## REMARK 410 IMGT receptor type
## REMARK 410 
## REMARK 410 IMGT receptor description
## REMARK 410 Protein                                                           
## REMARK 410 Species
## REMARK 410 Gallus gallus (Chicken)                                           
## REMARK 410 Chain ID
## REMARK 410 1vfb_C      
##
## REMARK 410 ligand(s)
## REMARK 410 Manganese (II) Ion                                                
## REMARK 410 IMGT receptor type
## REMARK 410 
## REMARK 410 IMGT receptor description
## REMARK 410 Ion                                                               
## REMARK 410 Species
## REMARK 410 Chain ID
## REMARK 410 1mhp_2 
## }
class IMGT_ligand(object):

    ## Constructor
    def __init__(self):
        self._ligand_type = ""
        self._ligand_info = ""
        self._chain_ids = set()
        self._atom_nb = {}

    ## Add the ID of chain to the ligand
    def add_chain_id(self, id):
        self._chain_ids.add(id)

    @property
    def chain_ids(self):
        return self._chain_ids

    @chain_ids.setter
    def chain_ids(self, ids):
        self._chain_ids = ids

    @property
    def ligand_type(self):
        return self._ligand_type

    @ligand_type.setter
    def ligand_type(self, label):
        self._ligand_type = label
        
    @property
    def ligand_info(self):
        return self._ligand_info

    @ligand_info.setter
    def ligand_info(self,info):
        self._ligand_info = info

    ## increment the number of atoms of a chain in the ligand
    def increment_atom_number(self, chain_id):
        if chain_id not in self._atom_nb:
            self._atom_nb[chain_id] = 1
        else:
            self._atom_nb[chain_id] += 1

    ## return the number of atoms of a chain
    def get_atom_number(self, chain_id):
        if chain_id in self._atom_nb:
            return self._atom_nb[chain_id]
        return 0

    ## set the number of atoms of a chain in the ligand
    def set_atom_number(self, chain_id, anb):
        self._atom_nb[chain_id] = anb
        
    """
    ## __str__
    def __str__(self):
        info = "+-+IMGT::Ligand-dump <%s> has chain_ids: %s with %s atoms\n" \
               % (self.ligand_type, self.chain_ids, self.atom_nb)
        info += "    IMGT::Ligand-info <%s>" % self.ligand_info
        return info

    def __repr__(self):
        return "IMGT_ligand(ligand_type=%r, ligand_info=%r, chain_ids=%r, atom_nb=%r)" % \
            (self.ligand_type, self.ligand_info, self.chain_ids, self.atom_nb)
    """

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_DS::IMGT_receptor
##                             \brief Contains the information parsed in a receptor block.
##                             \details Specification of a receptor as found in the \"IMGT protein name\" section of IMGT annotations in PDB IMGT-files.
##
## We just found line0\, and proceed with the subsequent ones:
## see function parse_receptor_block()
##
## Value returned : 0 or 1 depending on whether the receptor is that of an Ig.
## }
class IMGT_receptor(object):

    def __init__(self):
        self._protein_name = ""
        self._receptor_label = ""
        self._species = ""
        self._chain_ids_list = set()

    @property
    def protein_name(self):
        return self._protein_name
      
    @protein_name.setter
    def protein_name(self, pname):
        self._protein_name = pname

    @property
    def receptor_label(self):
        return self._receptor_label

    @receptor_label.setter
    def receptor_label(self, rec):
        self._receptor_label=rec

    @property
    def species(self):
        return self._species

    @species.setter       
    def species(self, name):
        self._species = name

    @property
    def chain_ids_list(self):
        return self._chain_ids_list

    ## Return the label of the receptor
    def add_chain_id(self,id):
        self._chain_ids_list.add(id)
        
    ## Predicate: is the chain ID in this receptor?
    def has_chain_id(self, id):
        return id in self._chain_ids_list

    ## convert to ligand type
    def to_ligand(self):
        lig = IMGT_ligand()
        # a receptor has to be a protein
        lig.ligand_type = "Protein"
        lig.ligand_info = self._protein_name # or self.receptor_label?
        lig.chain_ids = self._chain_ids_list
        return lig

    """
    def __str__(self):
        return "+-+IMGT::Receptor label <%s> from <%s> with chain_ids %s" % \
        (self.receptor_label, self.species, self.chain_ids_list)

    def __repr__(self):
        return "IMGT_receptor(protein_name=%r, receptor_label=%r, species=%r, chain_ids_list=%r)" % \
            (self.protein_name,  self.receptor_label, self.species, self.chain_ids_list)
    """

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_DS::IMGT_cdr
##                             \brief Contains the information about a CDR and methods for displaying it in VMD.
##                             \details Represents a CDR in a given chain.
##  }
class IMGT_cdr(object):

    ## Constructor
    def __init__(self, ch_id, hl_type,  cdrid):
        self._chain_id = ch_id
        self._HL_type = hl_type
        self._cdr_id = cdrid
        self._pdb_bounds = [None, None]
        self._numbering_has_started = False
        self._numbering_has_ended = False
        self._computed_length = 0
        self._length = None
 
    @property
    def numbering_has_started(self):
        return self._numbering_has_started

    @numbering_has_started.setter
    def numbering_has_started(self, tvalue):
        self._numbering_has_started = tvalue

    @property
    def numbering_has_ended(self):
        return self._numbering_has_ended

    @numbering_has_ended.setter
    def numbering_has_ended(self, tvalue):
        self._numbering_has_ended = tvalue

    @property
    def computed_length(self):
        return self._computed_length

    @computed_length.setter
    def computed_length(self, clen):
        self._computed_length = clen

    @property
    def length(self):
        return self._length

    @length.setter
    def length(self, len):
        self._length = len


    @property
    def pdb_bounds(self):
        return self._pdb_bounds

    ## Sets the bound of the CDR as found in the PDB file. They may differ from 
    ## the IMGT number because iof the domain numbering (e.g. 1117 instead of 117)
    def set_pdb_bounds(self, is_start, number):
        if is_start:
            self._pdb_bounds[0] = number 
        else:
            self._pdb_bounds[1] = number 

    ## Return a string giving the bounds, in term of residue positions, of the current CDR.
    def _format_pdb_bounds_for_vmd (self):
        return "(resid >=%s and resid<=%s)" % tuple(self._pdb_bounds)

    ## Return the VMD color code for the current CDR.
    def _get_vmd_cdr_color(self):        
        # The 6 CDRs are colored to match the IMGT coloring scheme as closely as possible,
        # considering the lack of flexibility of VMD when it comes to colors    .    
        
        # H, CDR 1: red
        if self._HL_type == HL_enum.H and self._cdr_id == 1: return 1
        # H, CDR 2: orange
        if self._HL_type == HL_enum.H and self._cdr_id == 2: return 3
        # H, CDR 3: purple
        if self._HL_type == HL_enum.H and self._cdr_id == 3: return 11

        # L, CDR 1: blue
        if self._HL_type == HL_enum.L and self._cdr_id == 1: return 23
        # L, CDR 2: green
        if self._HL_type == HL_enum.L and self._cdr_id == 2: return 7
        # L, CDR 3: "dark" green
        if self._HL_type == HL_enum.L and self._cdr_id == 3: return 20       

    ## Print VMD commands to highlight the current CDR and color it.
    def vmd_dump(self, fn):
        with open(fn, "a") as fp:
            # First selection: all AA of the CDR
            #mol representation VDW 1.000000 8.000000

            str = "chain %s and %s" % (self._chain_id, self._format_pdb_bounds_for_vmd())
        
            fp.write(("\n\n# chain %s, selection for cdr %s\n" % (self._chain_id, self._cdr_id)))
            #fp.write("mol representation VDW 1.000000 8.000000\n")
            #fp.write("mol representation NewRibbons 0.660000 15.000000 3.020000 0\n")
            fp.write("mol representation Licorice 0.2\n")
            fp.write( ("mol color ColorID %s\n" % self._get_vmd_cdr_color()) )
            fp.write(("mol selection { %s }\n" % str))
            fp.write("mol addrep top")

            # Second selection: interface AA of the CDR
            # create a representation and assign it to the molecule
            #mol representation Lines 1.000000
            #mol color Name
            #mol selection {all}
            #mol addrep top
        
    """
    def __repr__(self):
        return "IMGT_cdr(chain_id=%r, HL_type=%r, cdr_id=%r)" % \
            (self.chain_id, self.HL_type, self.cdr_id)
    """

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_DS::IMGT_chain
##                             \brief Contains the information parsed in a chain id block.
##                             \details Specification of an IG chain as found in the \"Chain ID\" section 
##  of IMGT annotations in PDB IMGT-files.
##
## Parsing IMGT chain block
## at this stage\, we just grab the domain name and the lengths of the CDRs
##
## we just found line0\, and proceed with the subsequent ones:
## REMARK 410 Chain ID                1vfb_A (1VFBA)
## REMARK 410 IMGT chain description  V-KAPPA
## REMARK 410 Chain amino acid sequence
## REMARK 410 [                                          V-REGION               
## REMARK 410 DIVLTQSPASLSASVGETVTITCRASGNIHNYLAWYQQKQGKSPQLLVYYTTTLADGVPSRFSGSG
## REMARK 410                             ] [J-REGION ]                         
## REMARK 410 SGTQYSLKINSLQPEDFGSYYCQHFWSTPRTFGGGTKLEIK                         
## REMARK 410 V-DOMAIN      IMGT domain description  V-KAPPA
## REMARK 410 V-DOMAIN      IMGT gene and allele     IGKV12-41*02\, IGKV12-41*01 
## REMARK 410 V-DOMAIN      IMGT gene and allele     IGKJ1*01\, IGKJ2*01         
## REMARK 410 V-DOMAIN      CDR-IMGT length          [6.3.9]
## REMARK 410 V-DOMAIN      Sheet composition        [A\' B D E] [A\" C C\' C\" F G]
## REMARK 410 V-DOMAIN                                [   CDR1   ]              
## REMARK 410 V-DOMAIN      DIVLTQSPASLSASVGETVTITCRASGNI......HNYLAWYQQKQGKSPQL
## REMARK 410 V-DOMAIN         [  CDR2  ]                                       
## REMARK 410 V-DOMAIN      LVYYT.......TTLADGVP.SRFSGSG..SGTQYSLKINSLQPEDFGSYYC
## REMARK 410 V-DOMAIN      [   CDR3    ]
## REMARK 410 V-DOMAIN      QHFWS....TPRTFGGGTKLEIK
## REMARK 410
## REMARK 410 Chain ID                1vfb_B (1VFBB)
## REMARK 410 IMGT chain description  VH
## REMARK 410 Chain amino acid sequence
## REMARK 410 [                                           V-REGION              
## REMARK 410 QVQLQESGPGLVAPSQSLSITCTVSGFSLTGYGVNWVRQPPGKGLEWLGMIWGDGNTDYNSALKSR
## REMARK 410                               ]N-A[   J-REGION   ]                
## REMARK 410 LSISKDNSKSQVFLKMNSLHTDDTARYYCARERDYRLDYWGQGTTLTVSS                
## REMARK 410 V-DOMAIN      IMGT domain description  VH
## REMARK 410 V-DOMAIN      IMGT gene and allele     IGHV2-6-7*01\, IGHV2-6-7*02 
## REMARK 410 V-DOMAIN      IMGT gene and allele     IGHJ4*01                   
## REMARK 410 V-DOMAIN      CDR-IMGT length          [8.7.13]
## REMARK 410 V-DOMAIN      Sheet composition        [A\' B D E] [A\" C C\' C\" F G]
## REMARK 410 V-DOMAIN                                [   CDR1   ]              
## REMARK 410 V-DOMAIN      QVQLQESGP.GLVAPSQSLSITCTVSGFSL....TGYGVNWVRQPPGKGLEW
## REMARK 410 V-DOMAIN         [  CDR2  ]                                       
## REMARK 410 V-DOMAIN      LGMIWGD...GNTDYNSALK.SRLSISKDNSKSQVFLKMNSLHTDDTARYYC
## REMARK 410 V-DOMAIN      [   CDR3    ]
## REMARK 410 V-DOMAIN      ARERDYRLDYWGQGTTLTVSS
##
##  }
class IMGT_chain(object):

    ## Constructor
    def __init__(self, fname):
        self._file_name = fname
        self._chain_id=""
        self._HL_type=""            # Heavy_chain or Light_chain; see infer_HL_enum() IMGT_HL_enum
        self._chain_description=""  # "VH-CH1" : a pair with the label of the Var domain followed by that of the Const
        self._v_gene_allele = ""
        self._j_gene_allele = ""
        self._last_resn = None        # used to avoid counting multiple time the same residue
        self._last_modif = "@"      # same but for the IMGT modifier (A, B, ...)
        self._variable_domain_description = ""
        self._cdr1 = None
        self._cdr2 = None
        self._cdr3 = None
        self._v_regions_bounds = [None, None]

    @property
    def chain_description(self):
        return self._chain_description

    @chain_description.setter
    def chain_description(self, c_desc):
        self._chain_description = c_desc

    @property
    def HL_type(self):
        return self._HL_type

    @HL_type.setter
    def HL_type(self, hl_type):
        self._HL_type = hl_type

    @property
    def chain_id(self):
        return self._chain_id

    @chain_id.setter
    def chain_id(self, cid):
        self._chain_id = cid
        # we can set the CDRs since we have the chain_id
        self._cdr1 = IMGT_cdr(cid, self._HL_type, 1)
        self._cdr2 = IMGT_cdr(cid, self._HL_type, 2)
        self._cdr3 = IMGT_cdr(cid, self._HL_type, 3)

    @property
    def v_gene_allele(self):
        return self._v_gene_allele
        
    @v_gene_allele.setter    
    def v_gene_allele(self, allele):
        alleles = allele.split(",")
        if len(alleles) > 1:
            self._v_gene_allele = alleles[0].strip()
            raise Multiple_alleles_exception(self._file_name, self._chain_id, alleles)
        self._v_gene_allele = allele.strip()

    @property
    def j_gene_allele(self):
        return self._j_gene_allele

    @j_gene_allele.setter    
    def j_gene_allele(self, allele):
        alleles = allele.split(",")
        if len(alleles) > 1:
            self._j_gene_allele = alleles[0].strip()
            raise Multiple_alleles_exception(self._file_name, self._chain_id, alleles)
        self._j_gene_allele = allele.strip()

    @property  
    def variable_domain_description(self):
        return self._variable_domain_description

    @variable_domain_description.setter    
    def variable_domain_description(self, desc):
        self._variable_domain_description = desc

    def get_cdr_lengths(self):
        return [self._cdr1.length,
                self._cdr2.length,
                self._cdr3.length]

    @property
    def cdr1(self):
        return self._cdr1

    @property
    def cdr2(self):
        return self._cdr2

    @property
    def cdr3(self):
        return self._cdr3

    def set_cdr_lengths(self, a, b, c):
        try:
            self._cdr1.length = a
            self._cdr2.length = b
            self._cdr3.length = c
        except AttributeError:
            raise IMGT_exception("Tried to set the CDR length before they were set", self._file_name)
            
    @property
    def v_region_bounds(self):
        return self._v_regions_bounds

    ## \brief Record the sequence number of the first and last
    ## residues of the CDR.  
    ## \details See update_imgt_bounds_pdb_numbering(self, seqnum_pdb,
    ## seqnum_imgt)
    def update_v_region_bounds_pdb_numbering(self, seqnum_pdb, seqnum_imgt):
        if (self.v_region_bounds[0] is None) and (seqnum_imgt >= imgt_bounds.VREGION[0]):
            self.v_region_bounds[0] = seqnum_pdb
            return
        if seqnum_imgt <= imgt_bounds.VREGION[1]:
            self.v_region_bounds[1] = seqnum_pdb
            return


    ## \brief Records if a residue was found at the start or stop position of the three CDRs.
    ## \details Used to check that the numbering in the ATOM record are corresponding to CDRs.
    def update_cdrs_state(self, seq_num, modif):
        if seq_num >= imgt_bounds.CDR1[0] and seq_num <= imgt_bounds.CDR3[1]:
            if seq_num == imgt_bounds.CDR1[0]:
                self._cdr1.numbering_has_started = True
            elif seq_num == imgt_bounds.CDR1[1]:
                self._cdr1.numbering_has_ended = True
            elif seq_num == imgt_bounds.CDR2[0]:
                self._cdr2.numbering_has_started = True
            elif seq_num == imgt_bounds.CDR2[1]:
                self._cdr2.numbering_has_ended = True
            elif seq_num == imgt_bounds.CDR3[0]:
                self._cdr3.numbering_has_started = True
            elif seq_num == imgt_bounds.CDR3[1]:
                self._cdr3.numbering_has_ended = True
            if seq_num != self._last_resn or modif != self._last_modif:
                if seq_num >= imgt_bounds.CDR1[0] and seq_num <= imgt_bounds.CDR1[1]: 
                    self._cdr1.computed_length += 1
                if seq_num >= imgt_bounds.CDR2[0] and seq_num <= imgt_bounds.CDR2[1]:
                    self._cdr2.computed_length += 1
                if seq_num >= imgt_bounds.CDR3[0] and seq_num <= imgt_bounds.CDR3[1]:
                    self._cdr3.computed_length += 1
                self._last_resn = seq_num
                self._last_modif = modif


    ## \brief Record the sequence number of the first and last
    ## residues of the CDR.
    ## \details This software is working with converted sequence
    ## numbers thanks to the IMGT_RENUMBERING files. However, the
    ## following softwares in the pipeline will have to work with the
    ## original numbering and may therefore miss the bundaries of the
    ## CDR. Recording the bounds found thanks to the renumbering files
    ## under the original numbering allows one to pass these bounds to
    ## the following softwares.
    def update_cdr_bounds_pdb_numbering(self, seqnum_pdb, seqnum_imgt):
        if seqnum_imgt == imgt_bounds.CDR1[0]:
            self._cdr1.set_pdb_bounds(True, seqnum_pdb)
            return
        if seqnum_imgt == imgt_bounds.CDR1[1]:
            self._cdr1.set_pdb_bounds(False, seqnum_pdb)
            return
        if seqnum_imgt == imgt_bounds.CDR2[0]:
            self._cdr2.set_pdb_bounds(True, seqnum_pdb)
            return
        if seqnum_imgt == imgt_bounds.CDR2[1]:
            self._cdr2.set_pdb_bounds(False, seqnum_pdb)
            return
        if seqnum_imgt == imgt_bounds.CDR3[0]:
            self._cdr3.set_pdb_bounds(True, seqnum_pdb)
            return
        if seqnum_imgt == imgt_bounds.CDR3[1]:
            self._cdr3.set_pdb_bounds(False, seqnum_pdb)
            return

    ## \brief Check that all start and stop position of the three CDRs have been recorded. 
    ## \details Raises an exception otherwise
    ## \throws Numbering_exception
    def check_cdrs_numbering_state(self):
        states_vector = [0, 0, 0, 0, 0, 0]
        if self._cdr1.numbering_has_started:
            states_vector[0] = 1
        if self._cdr1.numbering_has_ended:
            states_vector[1] = 1
        if self._cdr2.numbering_has_started:
            states_vector[2] = 1
        if self._cdr2.numbering_has_ended:
            states_vector[3] = 1
        if self._cdr3.numbering_has_started:
            states_vector[4] = 1
        if self._cdr3.numbering_has_ended:
            states_vector[5] = 1
        if sum(states_vector) != 6:
            raise Numbering_exception(self._file_name, self._chain_id, states_vector)

    
    def check_cdrs_state(self):
        msg = []
        if self._cdr1.length != self._cdr1.computed_length:
            msg.append("    CDR1 annotated with %d residues, found %d" % \
                       (self._cdr1.length, self._cdr1.computed_length))
        if self._cdr2.length != self._cdr2.computed_length:
            msg.append("    CDR2 annotated with %d residues, found %d" % \
                       (self._cdr2.length, self._cdr2.computed_length))
        if self._cdr3.length != self._cdr3.computed_length:
            msg.append("    CDR3 annotated with %d residues, found %d" % \
                       (self._cdr3.length, self._cdr3.computed_length))

        if len(msg) > 0:
            raise Missing_Vregion_residues_exception(self._file_name, self._chain_id, "\n".join(msg))

    ## Predicate: is this a light chain?
    def is_light_chain(self):
        return self._HL_type == HL_enum.L

    ## predicate: is this a heavy chain?
    def is_heavy_chain(self):
        return self._HL_type == HL_enum.H
            
    """
    ## TODO: UPDATE
    ## __str__
    def __str__(self):
        info = "+-+IMGT::chain spec<chain_id:%s; HL_type:%s; VJ types: %s %s; chain_description:%s; lengths:%s>\n" % \
               (self._chain_id, self._HL_type, self._v_gene_allele, self._j_gene_allele, self._chain_description, self._cdrl)
        info += "    with CDR numbering states: %s" % self._cdrs_check_numbering_state
        return info

    ## TODO: UPDATE
    def __repr__(self):
        return ("IMGT_chain(HL_type=%r, chain_description=%r, v_gene_allele=%r, j_gene_allele=%r, cdrl=%r, variable_domain_description=%r, " % \
                (self._HL_type, self._chain_description, self._v_gene_allele, self._j_gene_allele, self._cdrl, self._variable_domain_description) + 
                "cdrs_check_numbering_state=%r, " % \
                (self._cdrs_check_numbering_state) +
                "cdr1=%r, cdr2=%r, cdr3=%r" % (self._cdr1, self._cdr2, self._cdr3))
    """

##\sbl_add_package_internal_class{IGAg_data_manager, 
##                            \class IMGT_DS::IMGT_specification_base
##                            \brief Common features for global specifications.
##                            \details Class gathering the common features of 
## IMGT_file_specification and IMGT_IG_Ag_specification.
## }
class IMGT_specification_base(object):
    def __init__(self, fname):
        self._file_name = fname
        self._ligands_infos = []
        #how many ligands of each type?
        self._ligands_counts = {}
        self._resolution = None

    @property
    def resolution(self):
        return self._resolution

    @resolution.setter
    def resolution(self, res):
        self._resolution = res

    @resolution.setter
    def resolution(self,r):
        self._resolution = r

    @property
    def file_name(self):
        return self._file_name

    @file_name.setter
    def file_name(self, fname):
        self._file_name = fname

    @property
    def ligands_infos(self):
        return self._ligands_infos        

    @property
    def ligands_counts(self):
        return self._ligands_counts        


    ## Add a ligand to the current complex.
    def add_ligand_info(self, lig):
        self._ligands_infos.append(lig)

        #new ligand type?
        ltype = lig.ligand_type
        if ltype in self._ligands_counts:
            self._ligands_counts[ltype] += 1
        else:
            self._ligands_counts[ltype] = 1



#i#
# Class IMGT_IG_Ag_specification: specification of a canonical IG - Ag complex.
# It should contain one receptor, H chain, one L chain and one or more ligand 
# chains.
#i#

##\sbl_add_package_main_class{IGAg_data_manager, IMGT_DS::IMGT_IG_Ag_specification, 
##                     Contains the information about a complex (one receptor composed of one H and one L chain\, one or more Ag chains bound by the receptor).,
##    The specification of an IG - Ag complex. The fields are those found in the IMGT 
##    file: receptor\, chains\, ligands\, resolution.
##    \extends IMGT_specification_base
##}
class IMGT_IG_Ag_specification(IMGT_specification_base):

    ## Constructor
    def __init__(self, fname):
        super(IMGT_IG_Ag_specification, self).__init__(fname)
        self._receptor_info = None
        self._h_chain = None
        self._l_chain = None

    @property
    def receptor_info(self):
        return self._receptor_info

    @receptor_info.setter
    def receptor_info(self, rec):
        self._receptor_info = rec

    @property
    def h_chain(self):
        return self._h_chain

    @h_chain.setter
    def h_chain(self, chain):
        if self._h_chain is None:
            self._h_chain = chain
        else:
            raise IMGT_exception("IMGT_IG_Ag_specification already has a heavy chain", self._file_name)
    @property
    def l_chain(self):
        return self._l_chain

    @l_chain.setter
    def l_chain(self, chain):
        if self._l_chain is None:
            self._l_chain = chain
        else:
            raise IMGT_exception("IMGT_IG_Ag_specification already has a light chain", self._file_name)

    ## \brief Check if the current complex has several ligand types 
    ## \throws Multiple_ligands_types_exception
    def check_ligand_types_number(self):
        lig_types = set()
        for ligand in self._ligands_infos:
            lig_types.add(ligand.ligand_type)
        if len(lig_types) > 1:
            raise Multiple_ligands_types_exception(self)
        
    ## \brief Check if the current complex has several ligand 
    ## \throws Multiple_ligands_chains_exception
    def check_ligand_chains_number(self):
        if len(self._ligands_infos) > 1:
            raise Multiple_ligands_chains_exception(self)

    ## \brief Check if the CDRs have been well humbered in both chains
    ## \throws Numbering_exception
    def check_chains_cdrs_numbering(self):
        self._h_chain.check_cdrs_numbering_state()
        self._l_chain.check_cdrs_numbering_state()

    ## \brief Check if CDRs have missing residues
    ## \throws Missing_Vregion_residues_exception
    def check_chains_cdrs(self):
        self._h_chain.check_cdrs_state()
        self._l_chain.check_cdrs_state()
            
    ## \throws IMGT_exception
    @property
    def H_chain_id(self):
        if self._h_chain is not None:
            return self._h_chain.chain_id
        else:
            raise IMGT_exception("Did not find the Heavy chain", self._file_name)
            
    ## \brief Return the ID of the L chain
    ## \throws IMGT_exception
    @property
    def L_chain_id(self):
        if self._l_chain is not None:
            return self._l_chain.chain_id
        else:
            raise IMGT_exception("Did not find the Light chain", self._file_name)


    ## Write header and footer information in a VMD savestate file.
    def _vmd_header(self, vmd_fn, current_file, tag_beg_end):

        if tag_beg_end == "beg":
            with open(vmd_fn, "w") as fp:
                #fp.write( ("mol new %s/%s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % (os.getcwd(),current_file) ))
                fp.write( ("mol new %s type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n" % (current_file) ))
                fp.write( ("mol delrep 0 top\n\n") )

                # The first selection contains the whole PDB file
                fp.write("#Firs selection: whole PDB file\n")
                fp.write("mol representation NewCartoon\n")
                fp.write("mol color Name\n")
                fp.write("mol selection {all}\n")
                fp.write("mol addrep top\n\n")

                ligand_chains = ""
                for info in self._ligands_infos   :
                    for chain in info.chain_ids:
                        ligand_chains += "chain %s or " % chain
                
                # remove last "and "
                ligand_chains = ligand_chains[:-3]
                
                # The second one contains the whole ligand
                #fp.write("mol representation Lines 1.000000\n") # nope: we do not see ions
                fp.write("#Second selection: the ligand\n")
                fp.write("mol representation CPK\n")
                fp.write("mol color Name\n")
                #fp.write( ("mol selection { chain %s} \n" % self.ligands_infos[0].chain_ids[0]) )
                fp.write( ("mol selection { %s} \n" % ligand_chains) )
                fp.write("mol addrep top\n\n")
            
                # Note that the reps for the CDR are dumped from IMGT_cdr::vmd_dump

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

        self._vmd_header(vmd_fn, current_file, "beg")
        # first chain
        self._h_chain.cdr1.vmd_dump(vmd_fn)
        self._h_chain.cdr2.vmd_dump(vmd_fn)
        self._h_chain.cdr3.vmd_dump(vmd_fn)
        # second chain
        self._l_chain.cdr1.vmd_dump(vmd_fn)
        self._l_chain.cdr2.vmd_dump(vmd_fn)
        self._l_chain.cdr3.vmd_dump(vmd_fn)
        
        self._vmd_header(vmd_fn, "dummy", "end")

    ## __str__
    def __str__(self):
        info = "+-+IG - Ag specification summary for %s:\n" %  self._file_name
        info += "%s\n" % self._receptor_info
        info += "%s\n" % self._h_chain
        info += "%s\n" % self._l_chain
        info += "Ligand(s):\n"
        for lig in self._ligands_infos:
            info += str(lig) + "\n"
        info += "    Ligand(s) type(s):"
        for ltype in self._ligands_counts:
            info += " %s(%d)" % (ltype, self._ligands_counts[ltype])
        info += "\n+-+RESOLUTION <%s> ANGSTROMS." % (self._resolution)
        return info
        
    def __repr__(self):
        return ("IMGT_IG_Ag_specification(file_name = %r, " % self._file_name +
                "receptor_info=%r, " % self._receptor_info + 
                "h_chain=%r, " % self._h_chain + 
                "l_chain=%r, " % self._l_chain +
                "ligands_infos=%r, "  % self._ligands_infos + 
                "ligands_counts=%r, " % self._ligands_counts +
                "resolution=%r)" % self._resolution)


#i#
# Class IMGT_file_specification: contains everything that has been parsed in the 
# file: resolution, receptors, ligands, chains
#i#

##\sbl_add_package_main_class{IGAg_data_manager, IMGT_DS::IMGT_file_specification, 
##                     Contains all the information parsed in a IMGT-PDB file., 
##  The specification of a file. The fields are those found in the IMGT file: receptor\,
##    chains\, ligands\, resolution.
##  \extends  IMGT_specification_base
##    }
class IMGT_file_specification(IMGT_specification_base):

    ## Constructor
    def __init__(self, fname):
        super(IMGT_file_specification, self).__init__(fname)
        self._receptors_infos = list()
        self._heavy_chains_infos = list()
        self._light_chains_infos = list()

    @property
    def receptors_infos(self):
        return self._receptors_infos

    @property
    def heavy_chains_infos(self):
        return self._heavy_chains_infos

    @property
    def light_chains_infos(self):
        return self._light_chains_infos
        
    ## Add a receptor to the current file spec
    def add_receptor_info(self, rec):
        self._receptors_infos.append(rec)

    ## Add a chain to the current file spec
    def add_chain_info(self, chain):
        if chain.HL_type == HL_enum.H:
            self._heavy_chains_infos.append(chain)
        elif chain.HL_type == HL_enum.L:
            self._light_chains_infos.append(chain)
        else:
            raise IMGT_exception("IMGT_file_spec.add_chain_info(): chain has no type", self._file_name)
            
            
    ## Check if the current file consists only in a canonical complex.
    def is_canonical(self):
        if len(self._receptors_infos) == 1 and len(self._heavy_chains_infos) == 1 and \
           len(self._light_chains_infos) == 1 and len(self._ligands_infos) == 1:
            return True
        return False

    ## \brief If the current file contains only a is canonical comnplex.
    ## \details return the IMGT_IG_Ag_specification corresponding to that complex
    def to_IMGT_IG_Ag_specification(self):
        if not self.is_canonical():
            str = "Cannot convert IMGT_file specification to IMGT_IG_Ag_specification "
            str += "because it is not canonical."
            raise Stoichiometry_exception(self)
        IG_Ag_spec = IMGT_IG_Ag_specification(self._file_name)
        IG_Ag_spec.receptor_info = self._receptors_infos[0]
        IG_Ag_spec.h_chain = self._heavy_chains_infos[0]
        IG_Ag_spec.l_chain = self._light_chains_infos[0]
        IG_Ag_spec.add_ligand_info(self._ligands_infos[0])
        IG_Ag_spec.resolution = self._resolution
        return IG_Ag_spec


    ## Check if the current file can be split into one or more IMGT_IG_Ag_specification(s)
    def can_be_split(self):
        if len(self._heavy_chains_infos) >= 1 and len(self._light_chains_infos) >= 1 \
           and len(self._ligands_infos) > 0:
            return True
        return False

    ## Return the IMGT_chain corresponding to the chain id gven in parameter or false if it does not exist in this file specification.
    def get_chain_by_chain_id(self, chain_id):
        for chain in self._heavy_chains_infos:
            if chain_id == chain.chain_id:
                return chain
        for chain in self._light_chains_infos:
            if chain_id == chain.chain_id:
                return chain
        return False
    ## Return the IMGT_ligand corresponding to the chain id gven in parameter or false if it does not exist in this file specification.
    def get_ligand_by_chain_id(self, chain_id):
        for chain in self._ligands_infos:
            if chain_id in chain.chain_ids:
                return chain
        return False


    ##  __str__
    def __str__(self):
        info = "+-+IMGT-PDB file specification summary for %s:\n" %  self._file_name
        info += "Receptors:\n"

        for rec in self._receptors_infos:
            info += str(rec) + "\n"

        info += "Heavy chains:\n"
        for hchain in self._heavy_chains_infos:
            info += str(hchain) + "\n" 

        info += "Light chains:\n"
        for lchain in self._light_chains_infos:
            info += str(lchain) + "\n" 

        info += "Ligand(s):\n"
        for lig in self._ligands_infos:
            info += str(lig) + "\n"

        info += "    Ligand(s) type(s):"
        for ltype in self._ligands_counts:
            info += " %s(%d)" % (ltype, self._ligands_counts[ltype])
        info += "\n+-+RESOLUTION <%s> ANGSTROMS.\n" % (self._resolution)
        return info
        
    def __repr__(self):
        return ("IMGT_file_specification(file_name = %r, " % self._file_name +
                "receptors_infos=%r, " % self._receptors_infos + 
                "heavy_chains_infos=%r, " % self._heavy_chains_infos + 
                "light_chains_infos=%r, " % self._light_chains_infos + 
                "ligands_infos=%r"  % self._ligands_infos +
                "ligands_counts=%r, " % self._ligands_counts +
                "resolution=%r)" % self._resolution)


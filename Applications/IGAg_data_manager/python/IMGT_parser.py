# \file IMGT_parser.py

#\package IGAg_data_manager 
#Documentation for this module.
#Main steps : Parsing a file + filling an IMGT_file_specification + throwing exceptions

import pdb
import re
import sys
import os.path
import pdb

import PDB
from PDB import PDB_exception
import IMGT_DS
import IMGT_renumbering
import Post_processing

from Exception_handling import *
from HL_chain_enum import HL_enum

# logging stuff
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
import logging
logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)
# create a file handler
log_handler = logging.FileHandler('IGAg_data_manager_log.txt')
log_handler.setLevel(logging.INFO)
logger.addHandler(log_handler)
# No output on stdout
logger.propagate = False
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#


# DEBUG
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
def dump_hash_table(dico, msg):

    print("Dumping dictionary [%s] with %d keys" % (msg,len(dico)))
    #for key in iter(dico):
    for k in sorted(dico.iterkeys()):    
        #print(key,"->",imgtId_to_pdbIdMapOfH[key])
            str1 = "[%s->%s] " % (k,dico[k])
            sys.stdout.write(str1+'\n')
    print("---end of hash table")


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_parser::IMGT_re
##                             \brief All regular expressions used to parse IMGT files.
##                             \details The file header of an IMGT PDB file
##                            contains a number of pieces of
##                            information : this class contains a
##                            number of regular expressions used to
##                            parse these blocks. 
##                            }
class IMGT_re(object):

    re_receptor = re.compile("^(\S+)")
    re_protein_ligand_name = re.compile('REMARK 410\s+(.*)')
    re_chain_domains=re.compile("([\w\d\_-]+)\s+([\w\d\s,-]+)")
    re_receptor_chain_domains=re.compile("(\S+)\s+([\w\d\_-]+)\s+([\w\d\s,-]+)")

    #species
    re_species = re.compile("REMARK 410\s+(.+)$")
    
    # gene alleles
    re_v_gene_allele = re.compile("REMARK 410 V-DOMAIN\s+IMGT gene and allele\s+(.*[vV].*)$")
    re_j_gene_allele = re.compile("REMARK 410 V-DOMAIN\s+IMGT gene and allele\s+(.*[jJ].*)$")

    # receptor label
    re_receptorlabel = re.compile('REMARK 410\s([\S]+)')

    #REMARK 410 Chain ID                1mhp_H (1MHPH)
    re_chainid_verbose  = re.compile('REMARK 410 Chain ID\s+(\w\w\w\w)_(\w)')
    
    #REMARK 410 1mhp_2     
    #REMARK 410 1mhp_X,1mhp_Y 
    re_chainid_stripped  = re.compile('REMARK 410 (\w\w\w\w)_(\w)')
    re_chainids_stripped = re.compile('REMARK 410 (\w\w\w\w)_(\w),(\w\w\w\w)_(\w)')

    #REMARK 410 IMGT chain description  V-KAPPA
    #REMARK 410 IMGT chain description  VH-CH1
    re_chain_description=re.compile('REMARK 410 IMGT chain description\s+\(?([\w\d\_-]+)\)?')
    
    # V-DOMAIN description
    re_variable_domain_description = re.compile('REMARK 410 V-DOMAIN      IMGT domain description\s+\(?([\w\d\_-]+)\)?')
    
    #length of the CDRs
    re_cdrlengths = re.compile('REMARK 410 V-DOMAIN\s+CDR-IMGT length\s+\[(\d+)\.(\d+)\.(\d+)\]')
    #which cdr are we processing?
    re_cdrid = re.compile('REMARK 410 V-DOMAIN\s+\[\s*(CDR\d)\s*\]')
    
    #used in parse_ligand_block
    re_410_any_string = re.compile("REMARK 410\s+([\(\)-_\w]+)")

    # REMARK   2 RESOLUTION. 1.85 ANGSTROMS.           
    re_resolution=re.compile("REMARK\s+2\s+RESOLUTION\.\s+([\d\.]+)\s+ANGSTROMS\.")


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_parser::IMGT_proteolytic_frags_aka_receptors_labels
##                             \brief A description of all proteolytic fragments of IG.
##                             \details For immunoglobulins (Ig)\, std IMGT types are presented in the section
##      {\em IMGT/PROTEIN-DB and IMGT/3Dstructure-DB keywords and labels: IG
##      proteolytic fragments} at
##      http://www.imgt.org/textes/IMGTScientificChart/SequenceDescription/IMGT3Dkeywords.html#notes
##
##    The standard labels are of three types:
##    <ul>
##    <li> Receptor: refers to the FAB\, FAB2 or Fc region of the Ig
##    <li> Chain: Heavy (alpha\, delta\, epsilon\, mu\, gamma) or Light chain (kappa\, lambda)
##    <li> Domain(s): constant or variable
##    </ul>
##
##    When the receptor refers to the FAB or FAB2 region of the Ig\, we find
##    four domains\, that is 2 on the H and L chain. For example:
##
##    two
##    FAB-ALPHA_KAPPA         
##    VH-CH1          VH\, CH1
##    L-KAPPA         V-KAPPA\, C-KAPPA
##
##    If it refers to the Fc region --- Ig sometimes complexes on the Fc
##    fragment\, we only get two domain on the heavy chain. For example:
##
##    one
##    FC-GAMMA-2-B  	CH2-CH3  	CH2\, CH3
##
##    All these specifications are found in the file
##    txt/IMGT_Ig_proteolytic_fragments_labels.txt\, which is parsed by the
##    class IMGT_proteolytic_frags_aka_receptors_labels.  Upon parsing this
##    file\, the class fills four dictionaries--see attributes.
##
##    In particular\, given an IMGT domain label\, this class can determine
##    the type (Heavy_chain or Light_chain) of the chain by seeking the
##    label in the values of the maps. See function
##    infer_HL_type_from_chain_description().
##
##    The instance of class IMGT_proteolytic_labels
##    should be used within the IMGT module (parse_IMGT_pdb) and should not
##    be visible\, a priori\, from the main application.
##    %%
##    Upon parsing the IMGT PDB file\, the information is transferred into an
##    instance of class IMGT_file_specification\, which also contains the functions
##    to know whether a chain is heavy of light.
##    }
class IMGT_proteolytic_frags_aka_receptors_labels(object):

    def __init__(self):
        # heavy chain
        self.H_receptor2chain = dict()
        self.H_receptor2domains = dict()
        # light chain
        self.L_receptor2chain = dict()
        self.L_receptor2domains = dict() 
    
    ## label : of a chain or domain
    def infer_HL_type_from_chain_description(self, file_name, chain_label):
        if  chain_label in self.H_receptor2chain.values():
            return HL_enum.H
        elif chain_label in self.L_receptor2chain.values():
            return HL_enum.L
        else:
            raise Chain_description_exception(file_name, chain_label)

    def list_of_domains_from_string(self, string):
        sb = re.compile("\s+")
        line = sb.sub("", string)
        return line.split(",")
    
    def fill_maps_HL_chains(self, file_name, imgt_labels_fp):
        
        line1 = imgt_labels_fp.readline(); 
        line1 = line1.rstrip("\n")        
        rem_receptor       = IMGT_re.re_receptor.match(line1)
        if not rem_receptor:
            raise Regexp_exception(file_name, imgt_labels_fp.current_line_number, \
                                   "F(AB')2-GAMMA-4_LAMBDA", line1, "load_labels")

        line2 = imgt_labels_fp.readline(); 
        line2 = line2.rstrip("\n")
        rem_chain_domains2 = IMGT_re.re_chain_domains.match(line2)
        if not rem_chain_domains2:
            raise Regexp_exception(file_name, imgt_labels_fp.current_line_number, \
                                   "VH-CH1\tVH, CH1", line2, "load_labels")
        
        line3 = imgt_labels_fp.readline(); 
        line3 = line3.rstrip("\n")
        rem_chain_domains3 = IMGT_re.re_chain_domains.match(line3)
        if not rem_chain_domains3:
            if not rem_chain_domains2:
                raise Regexp_exception(file_name, imgt_labels_fp.current_line_number, \
                                   "L-LAMBDA\tV-LAMBDA, C-LAMBDA", line3, "load_labels")
        
        # Store the chains; ATT: key is the same for H and L : receptor specification
        self.H_receptor2chain[rem_receptor.group(1)] = rem_chain_domains2.group(1)
        self.L_receptor2chain[rem_receptor.group(1)] = rem_chain_domains3.group(1)

        # and domains; ATT: key is the same for H and L : receptor id
        list1 = self.list_of_domains_from_string( rem_chain_domains2.group(2) )
        list2 = self.list_of_domains_from_string( rem_chain_domains3.group(2) )
        self.H_receptor2domains[rem_receptor.group(1)] = list1
        self.L_receptor2domains[rem_receptor.group(1)] = list2
           
    def fill_maps_H_chain(self, file_name, imgt_labels_fp):
        line1 = imgt_labels_fp.readline(); 
        line1 = line1.strip("\n")
        rem_receptor_chain_domains = IMGT_re.re_receptor_chain_domains.match(line1)
        if rem_receptor_chain_domains:
            # chain
            self.H_receptor2chain[rem_receptor_chain_domains.group(1)] = rem_receptor_chain_domains.group(2)
            # domains
            list1 = self.list_of_domains_from_string(rem_receptor_chain_domains.group(3))
            self.H_receptor2domains[rem_receptor_chain_domains.group(1)] = list1
        else:
            raise Regexp_exception(file_name, imgt_labels_fp.current_line_number, \
                                   "FC-ALPHA\tCH2-CH3\tCH2, CH3", line1, "load_labels")

    ## note that checking on map is enough        
    def receptor_known(self, rec):        
        return rec in self.H_receptor2chain

    def load_labels(self, file_name):
        try:
            imgt_labels_fp = Line_file_handler(open(file_name, "r"))
        except IOError:
            msg = "Error: could not open file <%s>" % file_name
            logger.info(msg)
            sys.exit(msg)

        while True:
            line0 = imgt_labels_fp.readline()
            if len(line0)==0: break

            line0 = line0.rstrip("\n")
            if len(line0)==0 or re.search("comment", line0):   continue

            #entry with two lines
            if re.search("two", line0):
                self.fill_maps_HL_chains(file_name, imgt_labels_fp)

            #entry with one line        
            elif  re.search("one", line0):   
                self.fill_maps_H_chain(file_name, imgt_labels_fp)
        
        imgt_labels_fp.close()

    def __str__(self):
        return "+-+IMGT::Proteolitic fragments_maps: Heavy [2chain 2domains]: %d %d; Light [2chain 2domain]: %d %d" %\
            (len(self.H_receptor2chain),len(self.H_receptor2domains),len(self.L_receptor2chain),len(self.L_receptor2domains))

    def dump_verbose(self):
        #heavy
        dump_hash_table(self.H_receptor2chain,"H_receptor2chain") 
        dump_hash_table(self.H_receptor2domains,"H_receptor2chain") 
        #light
        dump_hash_table(self.L_receptor2chain,"H_receptor2chain") 
        dump_hash_table(self.L_receptor2domains,"H_receptor2chain") 


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class IMGT_parser::Line_file_handler
##                             \brief To record line numbers in read files.
##                             \details Allows to record the line number of the file being 
##    read. Except for open\, the usage is similar to the default file handler.
##    Example: 
##       lfh = Line_file_handler(open("\my_file.txt\"\, "\r\"))
##       lfh.readline()
##       lfh.close() 
##    }
class Line_file_handler(object):
    def __init__(self, fh):
        self.file_handler = fh
        self.current_line_number = 0

    def close(self):
        return self.file_handler.close()

    def tell(self):
        return self.file_handler.tell()

    def seek(self, line):
        return self.file_handler.seek(line)

    def readline(self):
        self.current_line_number += 1
        return self.file_handler.readline()


##\sbl_add_package_main_class{IGAg_data_manager, IMGT_parser::IMGT_PDB_parser,
##                     Parser for IMGT PDB files.,
##                     Given an IMGT file\, the parser spots blocks
##                     for receptors\, ligands\, chains\, and fills an
##                     instance of the class
##                     IMGT_file_specification. For each piece of
##                     information\, upon finding an anchor of the
##                     block\, a dedicated function parsing this block
##                     is called.
##
##                     A complex is called canonical provided that the
##                     PDB file contains one receptor\, two chains
##                     (one H and one L) and one ligand.  To encode
##                     this\, we use four binary pieces of information
##                     related to the Receptor\, the Chains\, the
##                     Ligand Types\, and the Ligand(s) Instances.
##    }
class IMGT_PDB_parser(object):

    def __init__(self, exc_handlers, plfname, flregexp, a_chains, fs_policy, v_flag = False):
        self.pdb_fname_under_processing = ""
        self.verbose_dump_flag = v_flag
        self.exception_handlers = exc_handlers
        self.forbidden_ligands_regexp = flregexp
        self.allowed_chains = a_chains
        self.proteolytic_labels_file_name = plfname
        self.file_spec_policy = fs_policy
        
    def parse_IMGT_pdb(self, fname, ig_ag_specs):

        """
        This function parses the IMGT files and fills the 
        IG_file_specification instance.
        """

        words = os.path.split(fname)
        rfname = words[len(words)-1]

        logger.info("+++IMGT_PDB_parser parsing %s" % fname)
        try:
            self._parse_IMGT_pdb(fname,ig_ag_specs)
            
            logger.info("%s canonical complexes have been extracted from file:" % len(ig_ag_specs))
            for ig_ag_spec in ig_ag_specs:
                if self.verbose_dump_flag:
                    logger.info(str(ig_ag_spec))
                else:
                    ligands_ids = ''.join([''.join(x.chain_ids) for x in ig_ag_spec.ligands_infos])
                    logger.info("    H:%s, L:%s, Ag:%s" % \
                        (ig_ag_spec.h_chain.chain_id, ig_ag_spec.l_chain.chain_id, ligands_ids))

            return True    

        # Gotta catch'em all! 
        # If they could sneak up to here, it means that they were not catched
        # only PDB_exception, IMGT_exception and Bloking exception should be allowed to do that.
        except (Regexp_exception, Numbering_exception, 
                Multiple_ligands_types_exception, Ag_with_multiple_IGs_exception, 
                Proteolytic_label_exception, Chain_description_exception, Stoichiometry_exception,
                Not_enough_chains_left_exception) as e:
            sys.exit("Error: no such exception should sneak up until here.\n%s" % e)
            #logger.info("Error: no such exception should sneak up until here.")
            #logger.info(e)
        except (IMGT_exception, Blocking_exception) as e:
            self.exception_handlers["special"].record(e)
        except PDB_exception as e:
            logger.error("PDB exception caught in file %s: %s" % \
                        (os.path.basename(self.pdb_fname_under_processing), e))
        return False
            
    ## \brief Function parse_chainid_block
    ## \details http://www.imgt.org/textes/IMGTScientificChart/SequenceDescription/IMGT3Dkeywords.html#notes
    def parse_chainid_block(self, file_name, imgt_pdb_fp, line0, proteolytic_labels, chain_info):

        #DEBUG
        #print(chainid: \n%s" % line0)

        """
        We identify the following pieces of information: (i) the chain id,
        (ii) the domain description, e.g. V-KAPPA or VH, which allows us to
        identify the type (H or L) of the chain thanks to class
        IMGT_proteolytic_frags_aka_receptors_labels, and (iii) the length of
        the CDRs
        """

        # chain id and chain description (and thus type) are retrieved from the 2 lines:
        #Exple 1
        #REMARK 410 Chain ID                1vfb_A (1VFBA)
        #REMARK 410 IMGT chain description  V-KAPPA
        
        #Exple 2
        #REMARK 410 Chain ID                1yej_H (1YEJH)
        #REMARK 410 IMGT chain description  VH-CH1
        
        # chain id
        rem_chainid = IMGT_re.re_chainid_verbose.match(line0)
        if rem_chainid:
            chainid = rem_chainid.group(2).strip()
        else:
              raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                   "REMARK 410 Chain ID  1yej_H (1YEJH)", line0, 
                                   "Chain ID block: Missing_chain_id")
        
        line = imgt_pdb_fp.readline(); 
        line = line.strip("\n")
        rem_chain_desc = IMGT_re.re_chain_description.match(line)
        if rem_chain_desc:
            chain_description = rem_chain_desc.group(1).strip()
            # infer the chain type.
            HL_type = proteolytic_labels.infer_HL_type_from_chain_description(file_name, chain_description)
            chain_info.HL_type = HL_type
            chain_info.chain_id = chainid
            chain_info.chain_description = chain_description 
        else:
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                   "REMARK 410 IMGT chain description  V-KAPPA", line, 
                                   "Chain ID block: Missing_chain_description")

        # xsm: if this is not an IG, there is no CDR length section. Therefore, the parsing will
        # keep on going until it finds another section with CDR length (another IG)
        # and will merge them together. 
        # Therefore, upon reaching a new chainid header, we discard the information obtained so far 
        # (because it was not an Ig, otherwise we would have reacehed a cdr length section) and call
        # self.parse_chainid_block() again on the current line
        # If we have reached the end of the REMARK 410 section, we return false because it means that 
        # the last chainid block was not an Ig.
        while True:
            line = imgt_pdb_fp.readline()
            line = line.rstrip("\n")
            # New chain if header found
            if IMGT_re.re_chainid_verbose.match(line):
                # start again from this new chainID header
                return self.parse_chainid_block(file_name, imgt_pdb_fp, line, proteolytic_labels, chain_info)
            # we have not reached a the cdr length section of the block before its end
            # so it is probably not a complete IG (or a Fab)
            elif len(line) == 0 or "REMARK 410" not in line: 
                return False 

            # grab the name of the variable domain
            rem_variable_domain_description = IMGT_re.re_variable_domain_description.match(line)
            if rem_variable_domain_description:
                chain_info.variable_domain_description = rem_variable_domain_description.group(1).strip()

            rem_v_gene_allele = IMGT_re.re_v_gene_allele.match(line)
            if rem_v_gene_allele:
                try:
                    chain_info.v_gene_allele = rem_v_gene_allele.group(1).strip()
                except Multiple_alleles_exception as e: 
                    self.exception_handlers["parsing"].record(e)
                
            rem_j_gene_allele = IMGT_re.re_j_gene_allele.match(line)
            if rem_j_gene_allele:
                try:
                    chain_info.j_gene_allele = rem_j_gene_allele.group(1).strip()
                except Multiple_alleles_exception as e: 
                    self.exception_handlers["parsing"].record(e)

            #linematch : lengths of the CDRs
            rem_cdrl = IMGT_re.re_cdrlengths.match(line)
            if rem_cdrl:
                chain_info.set_cdr_lengths(int(rem_cdrl.group(1)),int(rem_cdrl.group(2)),int(rem_cdrl.group(3)))
                return True
        return False


    # REMARK 410 IMGT protein name
    # REMARK 410 D1.3 mAb, anti-lysozyme C [Chicken]                               
    # REMARK 410 IMGT receptor type
    # REMARK 410 IG
    # REMARK 410 IMGT receptor description
    # REMARK 410 FV-HEAVY_KAPPA             [line1]                                       
    # REMARK 410 Species                    [line2]             
    # REMARK 410 Mus musculus (Mouse)       [line3]                                                          
    # REMARK 410 Chain ID                   [line4]             
    # REMARK 410 1vfb_A,1vfb_B              [line5]              

    def parse_receptor_block(self, file_name, imgt_pdb_fp, line0, proteolytic_labels, receptor_info):
        #DEBUG
        #print("receptor: \n%s" % line0)

        """
        We seek the line "REMARK 410 IMGT protein name", and then (i) identify
        an IMGT std label, namely the line after "REMARK 410 IMGT receptor
        description", together with the corresponding chain or chains.  At
        this stage, the information collected in not used. (These chains were
        previously used used as follows : a chain block is parsed iff the
        chain label belongs to those identified within the receptor block.)
        """

        # the line after "REMARK 410 IMGT protein name" is the protein name
        line1 = imgt_pdb_fp.readline()
        rem_pl_name = IMGT_re.re_protein_ligand_name.match(line1)
        if rem_pl_name:
            pname = rem_pl_name.group(1).strip()
            receptor_info.protein_name = pname
        #move on until 'IMGT receptor description found'
        while True:
            line1 = imgt_pdb_fp.readline()
            if len(line1.strip()) == 0: 
                raise Regexp_exception(file_name, imgt_pdb_dp.current_line_number,
                                       "#REMARK 410 ...", line1.strip(), 
                                       "Receptor block: empty_line")
            # we found it
            if re.search("REMARK 410 IMGT receptor description", line1): 
                break

        #REMARK 410 IMGT receptor description   has been found. thus:
        #REMARK 410 FAB-GAMMA-2A_KAPPA                                                
        #REMARK 410 Species
        #REMARK 410 Mus musculus (Mouse)                                              
        #REMARK 410 Chain ID
        #REMARK 410 1yej_H,1yej_L    
      
        line1 = imgt_pdb_fp.readline()
        #is this receptor a receptor indeed?
        rem_receptorlabel = IMGT_re.re_receptorlabel.match(line1)
        if (not rem_receptorlabel):
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                   "REMARK 410 FAB-GAMMA-2A_KAPPA", line1.strip(), 
                                   "Receptor block: Missing_receptor_label")
        # species header
        line2 = imgt_pdb_fp.readline().strip() #line 2
        if line2 != "REMARK 410 Species":
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                       "REMARK 410 Species", line2, 
                                       "Receptor_block: Missing_species_header")
        # species value
        species_line = imgt_pdb_fp.readline().strip() #line 3
        rem_species = IMGT_re.re_species.match(species_line)
        if not rem_species:
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                       "REMARK 410 Mus musculus", species_line, 
                                       "Receptor_block: Missing_species_values")
        receptor_info.species = rem_species.group(1).strip()

        line4 = imgt_pdb_fp.readline()
        # if processing an Ig receptor : grab the two chains
        # but before, check that the receptor is known
        receptor_label = rem_receptorlabel.group(1).strip()

        #record label
        receptor_info.receptor_label = receptor_label
        #line 4: simple check
        line4 = line4.rstrip("\n")
        if line4 != "REMARK 410 Chain ID":
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                   "REMARK 410 Chain ID", line4.strip(), 
                                   "Receptor_block: Missing_receptor_chain_id_header")

        # grab the chain ids, which may be on several lines if not an IG
        line5 = imgt_pdb_fp.readline()
        if not IMGT_re.re_chainids_stripped.match(line5):
            raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                   "REMARK 410 1yej_H,1yej_L,...", line5.strip(),
                                   "Receptor block: Missing_receptor_chain_id_values")

        while IMGT_re.re_chainids_stripped.match(line5):
            # "3ria_A,3ria_B,3ria_C,3ria_D,3ria_E"
            ids = line5.strip().split()[2]
            ids_list = ids.split(',')
            for elt in ids_list:
                # last character is the chain ID
                cur_chain_id = elt[-1]
                receptor_info.add_chain_id(elt[-1])
            line5 = imgt_pdb_fp.readline()

        # the receptor is not an Ig
        if not proteolytic_labels.receptor_known(receptor_label):
            raise Proteolytic_label_exception(file_name, receptor_label)

    # Protein, Peptide, Chemical compound   
    #if "IMGT receptor description" followed by "REMARK 410 Species" -> chemical
    # REMARK 410 ligand(s)
    # REMARK 410 6-{4-[Hydroxy-(4-Nitro-Phenoxy)-Phosphoryl]-Butyrylamino}-Hexanoic
    # REMARK 410  Acid                                                             
    # REMARK 410 IMGT receptor type
    # REMARK 410 
    # REMARK 410 IMGT receptor description
    # REMARK 410 Chemical compound                                                 
    # REMARK 410 Species
    # REMARK 410 Chain ID
    # REMARK 410 1yej_1    
    ## Function parse_ligand_block
    def parse_ligand_block(self, file_name, imgt_pdb_fp, ligand_info):
        """
         Upon matching \"\# REMARK 410 ligand(s)\", we identify (i) the
        IMGT std label, (ii) the chain id.  The possible ligand types
        are 
        Carbohydrate, Chemical, DNA, IMGT_no_ligand_label, Ion,
        Peptide,Protein, RNA
        """

        # we just found "REMARK 410 ligand(s)": the next line contains the name/some interesting info
        line = imgt_pdb_fp.readline()
        #DEBUG
        #print("ligand: \n%s" % line)

        rem_pl_name = IMGT_re.re_protein_ligand_name.match(line)
        if rem_pl_name:
            info = rem_pl_name.group(1).strip()
            ligand_info.ligand_info = info
            
        # seek the receptor description
        while True:
            line = imgt_pdb_fp.readline()
            if len(line.strip()) == 0: break  #EOF

            #if match, the line after the following anchor contains the IMGT standard description
            if re.search("REMARK 410 IMGT receptor description",line):
                line = imgt_pdb_fp.readline()
                rem_any_desc = IMGT_re.re_410_any_string.match(line)
                if rem_any_desc:
                    ligand_label = rem_any_desc.group(1).strip()
                    if ligand_label == "Species": 
                        ligand_label="IMGT_no_ligand_label"
                    ligand_info.ligand_type = ligand_label
                    break
                else:
                    raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                           "REMARK 410 Glucid", line.strip(), 
                                           "Ligand block: Missing_ligand_receptor_description_header")

        # seek the chains, possibly on several lines
        while True:
            ids_list = []
            line = imgt_pdb_fp.readline()
            if len(line) == 0: 
                break  # EOF

            # special case to be reported
            if line.strip() == "REMARK 410 _":
                raise Regexp_exception(file_name, imgt_pdb_fp.current_line_number,
                                       "REMARK 410 3ria_A,3ria_B,3ria_C,...", line, 
                                       "Ligand block: Missing_ligand_chain_ids_values")

            # record associated chain id
            while IMGT_re.re_chainid_stripped.match(line):
                # "3ria_A,3ria_B,3ria_C,3ria_D,3ria_E"
                ids = line.strip().split()[2]
                ids_list = ids.split(',')
                for elt in ids_list:
                    # last character is the chain ID
                    ligand_info.add_chain_id(elt[-1])
                line = imgt_pdb_fp.readline()
            if line.strip() == "REMARK 410":
                return # end of block

    # parse and possibly raise exceptions
    def _parse_IMGT_pdb(self, fname, ig_ag_specs):       
        # static variable recording the file processed : used for dumps
        words = os.path.split(fname)
        self.pdb_fname_under_processing = words[len(words)-1]

        # dictionary of labels used in here
        proteolytic_labels = IMGT_proteolytic_frags_aka_receptors_labels()
        proteolytic_labels.load_labels(self.proteolytic_labels_file_name)
        
        chain_renumbering = {}
        renumbering = IMGT_renumbering.IMGT_renumbering(fname)
        # fill the renumbering dictionnary
        renumbering.fill_renumbering_maps_variable_domains(chain_renumbering)

        # IMGT_file__spec to be filled
        file_spec = IMGT_DS.IMGT_file_specification(fname)
    
        try:
            imgt_pdb_fp = Line_file_handler(open(fname, "r"))
        except IOError:
            sys.exit("Error: could not open file <%s>" % fname)

        while True:
            line = imgt_pdb_fp.readline()
            # print("Line %s: %s" % (imgt_pdb_fp.current_line_number, line.strip()))
            if len(line.strip()) == 0: 
                break  #EOF
        
            # REMARK   2 RESOLUTION. 1.8  ANGSTROMS. 
            if re.search("REMARK\s+2\s+RESOLUTION\.",line):
                rem_resolution = IMGT_re.re_resolution.search(line)
                if rem_resolution:
                    file_spec.resolution = float(rem_resolution.group(1))
                    continue
                else: 
                    logger.info("Warning: Problem with resolution regex line %d. Found: <%s>" % \
                                (imgt_pdb_fp.current_line_number, line.strip()))
                
            #  REMARK 410 IMGT protein name
            # -> process protein / receptor block
            if re.search("REMARK 410 IMGT protein name", line):
                receptor_info = IMGT_DS.IMGT_receptor()
                try:
                    self.parse_receptor_block(fname, imgt_pdb_fp, line, proteolytic_labels, receptor_info)
                    # DEBUG
                    # print("Allowed chains (parser) %s" % self.allowed_chains)
                    if (not self.allowed_chains) or receptor_info.chain_ids.intersection(self.allowed_chains):
                        # DEBUG
                        # print("receptor: %s" % receptor_info.chain_ids)
                        file_spec.add_receptor_info(receptor_info)
                except (Proteolytic_label_exception) as e:
                    # if the receptor is not an Ig, we set it as a ligand
                    if not re.match(self.forbidden_ligands_regexp, receptor_info.protein_name.lower()):
                        if (not self.allowed_chains) or receptor_info.chain_ids.intersection(self.allowed_chains):
                            # DEBUG
                            # print("receptor to ligand: %s" % receptor_info.chain_ids)
                            file_spec.add_ligand_info(receptor_info.to_ligand())
                    # DEBUG
                    # else:
                        # print("Forbidden ligand: %s %s %s" % (os.path.basename(fname), receptor_info.chain_ids, receptor_info.protein_name))
                    self.exception_handlers["parsing"].record(e)
                except (IMGT_exception) as e :
                    self.exception_handlers["special"].record(e)
                except (Regexp_exception) as e:
                    self.exception_handlers["parsing"].record(e)

            # REMARK 410 Chain ID                1vfb_A (1VFBA)
            # -> process chain block
            rem_chainid = IMGT_re.re_chainid_verbose.match(line)
            if rem_chainid:
                chain_info = IMGT_DS.IMGT_chain(fname)
                try:
                    if self.parse_chainid_block(fname, imgt_pdb_fp, line, proteolytic_labels, chain_info):
                        if (not self.allowed_chains) or chain_info.chain_id in self.allowed_chains:
                            file_spec.add_chain_info(chain_info)
                except  IMGT_exception as e :
                    self.exception_handlers["special"].record(e)
                except (Regexp_exception, Chain_description_exception) as e:
                    self.exception_handlers["parsing"].record(e)
                    
            # REMARK 410 ligand(s)
            # -> process ligand block    
            if re.search("REMARK 410 ligand\(s\)", line):
                ligand_info = IMGT_DS.IMGT_ligand()
                try:
                    self.parse_ligand_block(fname, imgt_pdb_fp, ligand_info)
                    if not re.match(self.forbidden_ligands_regexp, ligand_info.ligand_info.lower()):
                        if (not self.allowed_chains) or ligand_info.chain_ids.intersection(self.allowed_chains):
                            # DEBUG
                            # print("ligand: %s" % ligand_info.chain_ids)
                            file_spec.add_ligand_info(ligand_info)
                    # DEBUG
                    # else:
                    #    print("Forbidden ligand: %s %s %s" % (os.path.basename(fname), ligand_info.chain_ids, ligand_info.ligand_info))
                except  IMGT_exception as e :
                    self.exception_handlers["special"].record(e)
                except Regexp_exception as e:
                    self.exception_handlers["parsing"].record(e)

            # catch atom and update CDRs status if necessary
            if re.search("^ATOM", line) or re.search("^HETATM", line):
                atom_record = PDB.get_record_from_pdbline(line)
                sn_str = atom_record["res_seqnum_ic"].strip()
                modifier = ""
                cid = atom_record["chain_id"]
                if cid:
                    found_chain = file_spec.get_chain_by_chain_id(cid)
                    # this chain belongs to an Ig
                    if found_chain :
                        # get the right renumbering
                        #try:
                        if cid in chain_renumbering and sn_str in chain_renumbering[cid]:
                            sn_str_renum = chain_renumbering[cid][sn_str]
                            # we are only interested in the V-domain and the modifier is separated by a dot 
                            if sn_str_renum[-1] == "V":
                                sn_str_renum = sn_str_renum[:-1]
                                if "." in sn_str_renum:
                                    modifier = sn_str_renum[-1]
                                    sn_str_renum = sn_str_renum[:-2]
                                try:
                                    sn = int(sn_str_renum)                                                                 
                                except ValueError:
                                    raise IMGT_exception("Bad renumbering in chain %s, residue number %s" % (cid, sn_str_renum),
                                                         self.pdb_fname_under_processing)
                                found_chain.update_cdrs_state(sn, modifier)
                                try:
                                    int_sn_str = int(sn_str)
                                except ValueError:
                                    int_sn_str = int(sn_str[:-1])
                                found_chain.update_cdr_bounds_pdb_numbering(int_sn_str, sn)
                                found_chain.update_v_region_bounds_pdb_numbering(int_sn_str, sn)
                        # nothing to do for non-Ig chains
                        # except KeyError:
                        #    print("bah %s: %s"% (cid, sn_str_renum))
                        #    pass
                    else:
                        found_lig = file_spec.get_ligand_by_chain_id(cid)
                        if found_lig:
                            found_lig.increment_atom_number(cid)
        # The parsing is over, and at that point, file_spec may not be canonical (a canonical IG has one receptor
        # formed by one H and ne L chain, and has one Ag).

        try:
            fpp = Post_processing.File_specification_processor(file_spec, self.exception_handlers)
            # set the policy for multiple chain/type ligands and Ag with multiple IGs
            fpp.file_specification_policy = Post_processing.File_specification_processor.File_specification_policy(
                *self.file_spec_policy)
            ig_ag_specs.extend(fpp.get_canonical_specifications())
        except (Stoichiometry_exception, Not_enough_chains_left_exception) as e:
            self.exception_handlers["post_processing"].record(e)
            raise Blocking_exception(e, "Final catch")


##\sbl_add_package_internal_class{IGAg_data_manager,
##                             \class  IMGT_parser::IMGT_filter 
##                             \brief Filter to select files based on receptor type and/or ligand type and/or resolution. 
##                             \details Allows the user to filter files\, based on names of the IG receptor\, ligand\, 
##    on resolution\, as well as the 
##
##    See filter.txt file for one example.
##    }
class IMGT_filter(object):

    def __init__(self):
        self.filter_loaded = False
        self.filter_config_dict=dict()        

    ##Load filter
    def load_filter_config(self,fname):
        self.filter_loaded = True
        re_filter_receptor=re.compile("(SELECT-RECEPTOR)(\W)(\S*)")
        re_filter_ligand=re.compile("(SELECT-LIGAND)(\W)(\w*)")
        re_filter_reso_min=re.compile("(SELECT-RESOLUTION-MIN)(\W)(\d*)")
        re_filter_reso_max=re.compile("(SELECT-RESOLUTION-MAX)(\W)(\d*)")

        with open(fname, "r") as filter_config_fp:
            while True:
                line = filter_config_fp.readline()

                if len(line) == 0: break  #EOF
                if re.match("^#",line): continue # skip comment

                # receptor
                rem_filter_receptor=re_filter_receptor.search(line)
                if rem_filter_receptor:

                    self.filter_config_dict[rem_filter_receptor.group(1)]=rem_filter_receptor.group(3)
                # ligand
                rem_filter_ligand=re_filter_ligand.match(line)
                if rem_filter_ligand:

                    self.filter_config_dict[rem_filter_ligand.group(1)]=rem_filter_ligand.group(3)
                # resolution:min
                rem_filter_reso_min=re_filter_reso_min.match(line)
                if rem_filter_reso_min:
                    self.filter_config_dict[rem_filter_reso_min.group(1)] = float(rem_filter_reso_min.group(3))

                # resolution:max
                rem_filter_reso_max=re_filter_reso_max.match(line)
                if rem_filter_reso_max:
                    self.filter_config_dict[rem_filter_reso_max.group(1)] = float(rem_filter_reso_max.group(3))    

    def filter_file(self,ig_ag_spec):
        # no filter: process all files
         if not self.filter_loaded: 
             return True

         # do check if we process it
         else:         
            rfound = True; lfound = True; res_min = True; res_max = True

            # filter by receptor name
            if "SELECT-RECEPTOR" in self.filter_config_dict:
                rfound = False
                for rec in ig_ag_spec.receptors_infos:
                    if rec.receptor_label.lower() == self.filter_config_dict["SELECT-RECEPTOR"].lower():
                        rfound = True
                # wild card
                if self.filter_config_dict   ["SELECT-RECEPTOR"] == "any":
                    rfound = True

            # filter by ligand name        
            if "SELECT-LIGAND" in self.filter_config_dict:
                lfound = False
                for ligand in ig_ag_spec.ligands_infos:
                    if ligand.ligand_type.lower() == self.filter_config_dict["SELECT-LIGAND"].lower():
                        lfound = True
                # wild card
                if self.filter_config_dict   ["SELECT-LIGAND"] == "any":
                    lfound = True

            # filter by resolution : min and max
            if "SELECT-RESOLUTION-MIN" in self.filter_config_dict:
                res_min = False
                if (ig_ag_spec.resolution > 0) and (ig_ag_spec.resolution >= self.filter_config_dict["SELECT-RESOLUTION-MIN"]):
                    res_min = True
                    
            if "SELECT-RESOLUTION-MAX" in self.filter_config_dict:
                res_max = False
                if (ig_ag_spec.resolution > 0) and (ig_ag_spec.resolution <= self.filter_config_dict["SELECT-RESOLUTION-MAX"]):
                    res_max = True
                    
         return rfound and lfound and res_min and res_max


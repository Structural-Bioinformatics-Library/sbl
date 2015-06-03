#  file Post_processing.py
from __future__ import print_function

import os.path
import sys
import shutil

import IMGT_DS
from Exception_handling import *
from HL_chain_enum import HL_enum
import Intervor_handler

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

# Use PALSE if available
IS_PALSE_FOUND = False
try:
    import PALSE
    IS_PALSE_FOUND = True
except ImportError:
    err_msg = "WARNING: Could not find the PALSE module. Check that it is part of the" + \
              " $PYTHONPATH environment variable.\nThe analysis will go on" + \
              " without partners inference."
    logger.warning(err_msg)
    print(err_msg, file=sys.stderr)

# For Partners_inferencer
# minimum number of contacts considered to be significant
# between IG (L + H) and Ag. Beware small Ags!
CONTACT_NB_CUTOFF = 1
# between L and H chains for IGs
L_H_NB_CONTACT_CUTOFF = 1


##\sbl_add_package_internal_class{IGAg_data_manager, 
##                             \class Post_processing::File_specification_processor
##                             \brief Performs checks and \, if necessary \, splits an IMGT_file_specification in several IMGT_IG_Ag_specifications.
##                             \details Given a file specification\, the folllowing steps are followed:
##                       Check if the file specification is canonical:
##                           - if yes check if all chains are well-numbered
##                                - if yes\, build and return the corresponding IG_Ag_specification
##                                - if no raise Not_enough_chains_left_exception
##                           - if not find the complexes using Partners_inferencer
##                           -  if it is not possible raise a Stoichiometry_exception
##                     }
class File_specification_processor(object):

    def __init__(self, file_spec, exc_handlers):
        self.file_specification = file_spec
        self.exception_handlers = exc_handlers
        self.partners_inferencer = Partners_inferencer(file_spec, exc_handlers)

    ## \brief Returns a list of canonical IMGT_IG_Ag_specifications from the IMGT_file_specification. Raises exception if impossible
    ## \throws Not_enough_chains_left_exception
    ## \throws Stoichiometry_exception
    def get_canonical_specifications(self):
        # one canonical complex has been found (Yay)
        if self.file_specification.is_canonical():
            # Convert in IMGT_IG_Ag_specification
            try:
                IG_Ag_spec = self.file_specification.to_IMGT_IG_Ag_specification()
            except Stoichiometry_exception as e:
                self.exception_handlers["post_processing"].record(e)
            # no need to go further if there is a numbering issue or missing residues
            # we check missing residues before because missing residues => bad numbering
            # but the converse is not true
            try:
                IG_Ag_spec.check_chains_cdrs()
            except Missing_Vregion_residues_exception as e:
                self.exception_handlers["post_processing"].record(e)
                # if the file is canonical but one chain has missing residues,
                # we virtually remove it and therefore, it is no longer canonical
                raise Not_enough_chains_left_exception(self.file_specification)
            try:
                IG_Ag_spec.check_chains_cdrs_numbering()
            except Numbering_exception as e:
                self.exception_handlers["post_processing"].record(e)
                # if the file is canonical but one chain is badly numbered,
                # we virtually remove it and therefore, it is no longer canonical
                raise Not_enough_chains_left_exception(self.file_specification)
            # Paranoid: if there is one ligand (since the file is canonical),
            # their should be one ligand and one ligand type
            try:
                IG_Ag_spec.check_ligand_chains_number()
            except Multiple_ligands_chains_exception as e:
                self.exception_handlers["post_processing"].record(e)
            try:
                IG_Ag_spec.check_ligand_types_number()
                return [IG_Ag_spec]
            except Multiple_ligands_types_exception as e:
                self.exception_handlers["post_processing"].record(e)
            # only one complex was found but it had several ligand types
            # therefore, we return nothing
            return []

        # Non canonical specification. Infer canonical complexes
        if self.file_specification.can_be_split() and IS_PALSE_FOUND:
                self.exception_handlers["post_processing"].record(
                    Stoichiometry_exception(self.file_specification))
                return self._split_file_specification()
                
        # No can do: abort for this file
        raise Stoichiometry_exception(self.file_specification)
        
    ## Return a list of canonical IMGT_IG_Ag_specificaitons from a non-canonical IMGT_file_specification
    def _split_file_specification(self):
        # inferencer to get the complexes in contact
        # inferencer = Partners_inferencer(self.file_specification, 
        #                                  self.exception_handlers)

        complexes = []
        IG_Ag_specs = []

        # complexes = [
        #   [H1, L1, [Ag1a, Ag1b, ...]], 
        #   [H2, L2, [Ag2a, Ag2b, ...]], 
        #   ...]
        self.partners_inferencer.infer_complexes(complexes)

        # build canonical IMGT_IG_Ag_specifications
        for compx in complexes:
            # get chains by their chain IDs
            h_chain = self.file_specification.get_chain_by_chain_id(compx[0])
            l_chain = self.file_specification.get_chain_by_chain_id(compx[1])

            # make a new IMGT_IG_Ag_specification
            ig_ag_spec = IMGT_DS.IMGT_IG_Ag_specification(self.file_specification.file_name)
            ig_ag_spec.resolution = self.file_specification.resolution

            # fill with chains
            ig_ag_spec.h_chain = h_chain
            ig_ag_spec.l_chain = l_chain

            # several cases here:
            # 1) the original ligand has one chain
            # 2) the original ligand has several chains and all are in the infered complex
            # 3) the orignal ligand has several chains and only some are in the infered complex
            # 4) Same stuff with several ligands in the original complex
            # To cope with this, we do the following for all Ag chains in the infered complex:
            #    - take all rebuilt ligands and check if one of them has its chains in the same 
            #      original ligand as the current chain
            #    - if yes, add the current chain to the rebuilt ligand
            #    - if not, build a new ligand with the current chain
            # We should thus get a list of ligands in the complex with the same properties 
            # as the original ones except that some chains may have been removed from them since 
            # not in contact
            rebuilt_ligands = []
            for ag_chain in compx[2]:
                found = False
                # ligands rebuilt so far for this rebuilt complex
                for l in rebuilt_ligands:
                    # get the original ligand for the current chain
                    orig_ligand = self.file_specification.get_ligand_by_chain_id(ag_chain)
                    # if the first chain from the rebuilt ligand and the current chain
                    # come from the same ligand in the original complex (checking the 
                    # first chain is enough since by construction, the following chains
                    # also satisfy this condition)
                    if l.chain_ids[0] in orig_ligand.chain_ids:
                        # add it to the rebuilt ligand
                        l.add_chain_id(ag_chain)
                        l.set_atom_number(ag_chain, orig_ligand.get_atom_number(ag_chain))
                        found  = True
                        break # for l in rebuilt_ligands
                # build a new ligand
                if not found:
                    new_ligand = IMGT_DS.IMGT_ligand()
                    # info from the original complex
                    orig_ligand = self.file_specification.get_ligand_by_chain_id(ag_chain)
                    new_ligand.add_chain_id(ag_chain)
                    new_ligand.ligand_type = orig_ligand.ligand_type
                    new_ligand.ligand_info = orig_ligand.ligand_info
                    new_ligand.set_atom_number(ag_chain, orig_ligand.get_atom_number(ag_chain))
                    # add to rebuilt ig_ag
                    ig_ag_spec.add_ligand_info(new_ligand)
            
            # find a receptor with the right chains
            receptor_found = False
            for receptor in self.file_specification.receptors_infos:
                if h_chain.chain_id in receptor.chain_ids and \
                l_chain.chain_id in receptor.chain_ids:
                    receptor_found = True
                    ig_ag_spec.receptor_info = receptor
                    break

            # if not, build a new one
            if not receptor_found:
              new_receptor = IMGT_DS.IMGT_receptor()
              new_receptor.add_chain_id(h_chain.chain_id)
              new_receptor.add_chain_id(l_chain.chain_id)
              new_receptor.protein_name = "Rebuilt artificial receptor"
              new_receptor.receptor_label = "Rebuilt_artificial_receptor"
              new_receptor.species = "Rebuilt_artificial_receptor"
              # set as the receptor of the IMGT_IG_Ag_specification
              ig_ag_spec.receptor_info = new_receptor

            # if several ligands, record for the report
            try:
                ig_ag_spec.check_ligand_chains_number()
            except Multiple_ligands_chains_exception as e:
                self.exception_handlers["post_processing"].record(e)

            # add the IMGT_IG_Ag_specification to the list to be returned
            # except if several ligands with distinct types are present
            try:
                ig_ag_spec.check_ligand_types_number()
                IG_Ag_specs.append(ig_ag_spec)
            except Multiple_ligands_types_exception as e:
                self.exception_handlers["post_processing"].record(e)
        
        return IG_Ag_specs

    def __str__(self):
        return "File_specification_processor:\n%s" % self.file_specification

    def __repr__(self):
        return "File_specification_processor:(file_specification=%r, exception_handlers=%r)" % \
            (self.file_specification, self.exception_handlers)


##\sbl_add_package_main_class{IGAg_data_manager, Post_processing::Partners_inferencer, 
##                            Computes contacts between all chains in an IMGT_file_specification to infer which L and H chains are partners and to which Ag(s) they are bound., 
##    Given a file specification\, runs intervor-bif and parses the
##    resulting file to obtain the number of atoms at the interface of
##    every pair of molecules.
##    Then\, HL pairs are sorted by decreasing order of atoms at the
##    interface and selected going down this list until no H or L chain
##    remains.
##    Finally\, complexes are formed between HL pairs and Ag
##    chain if they are in contact.}
class  Partners_inferencer(object):

    def __init__(self, spec, exc_handlers):
        self.h_chain_ids = set()
        self.l_chain_ids = set()
        self.ag_chain_ids = set()
        self.ig_ag_spec = spec
        self.file_name = self.ig_ag_spec.file_name
        self.exception_handlers = exc_handlers
        self.temp_dir_name = "temp_intervor/complex_inference_" + \
                            os.path.splitext(os.path.basename(self.file_name))[0]
        self.intervor_exec_name = "sbl-bif-chains-atomic.exe"

        # Retrieve all complete, correctly numbered H chains
        for chain in self.ig_ag_spec.heavy_chains_infos:
            chain_is_ok = True
            try:
                chain.check_cdrs_state()
            except Missing_Vregion_residues_exception as e:
                self.exception_handlers["post_processing"].record(e)
                chain_is_ok = False
            try:
                chain.check_cdrs_numbering_state()
            except Numbering_exception as e:
                self.exception_handlers["post_processing"].record(e)
                chain_is_ok = False
            if chain_is_ok:
                self.h_chain_ids.add(chain.chain_id)
                
        # Retrieve all complete, correctly numbered L chains
        for chain in self.ig_ag_spec.light_chains_infos:
            chain_is_ok = True
            try:
                chain.check_cdrs_state()
            except Missing_Vregion_residues_exception as e:
                self.exception_handlers["post_processing"].record(e)
                chain_is_ok = False
            try:
                chain.check_cdrs_numbering_state()
            except Numbering_exception as e:
                self.exception_handlers["post_processing"].record(e)
                chain_is_ok = False
            if chain_is_ok:
                self.l_chain_ids.add(chain.chain_id)

        # Retrieve ligand chain(s)
        for ligand in self.ig_ag_spec.ligands_infos:
            for chain_id in ligand.chain_ids:
                self.ag_chain_ids.add(chain_id)

    ## \brief Check that, after renumbering checks, enough chains are remaning for the inference to be performed.
    # \throws Not_enough_chains_left_exception
    def check_chains_number(self):
        if not (self.h_chain_ids and self.l_chain_ids and self.ag_chain_ids):
            raise Not_enough_chains_left_exception(self.ig_ag_spec)

    ## \brief Return a list of complexes inferred from the IMGT_file_specification Structure:
    ##\details  [
    ##   [H1, L1, [Ag1a, Ag1b, ...]], 
    ##   [H2, L2, [Ag2a, Ag2b, ...]], 
    ##   ...]
    def infer_complexes(self, complexes):       
        # number of contacts between each L and and each H chains 
        # (not defined means no contact)
        lh_contact_count = {}
        # number of contacts between each Ag chain and each H or L chain
        ag_contact_count = {}

        # check that we have enough data
        self.check_chains_number()
        # prepare and run Intervor
        intervor = Intervor_handler.Intervor_handler()
        chains_to_load = self.h_chain_ids | self.l_chain_ids | self.ag_chain_ids
        chains_to_load_str = "".join(chains_to_load)
        intervor_options = "-l -v -p 4 --load-chains %s" % chains_to_load_str

        # prepare output directory
        if not os.path.isdir(self.temp_dir_name):
            os.makedirs(self.temp_dir_name)

        # if intervor cannot run (e.g. missing env variable) just leave.
        # <complexes> will be empty and the analysis will carry on for other 
        # files
        if not intervor.run(self.file_name, self.intervor_exec_name, 
                                     intervor_options, self.temp_dir_name):
            # clean up
            shutil.rmtree(self.temp_dir_name, ignore_errors=True)
            return
        # infer complexes from Intervor's ouptut
        # parse information with PALSE
        self._get_info_from_xml(self.temp_dir_name, lh_contact_count, 
                                                ag_contact_count)
        # clean up
        shutil.rmtree(self.temp_dir_name, ignore_errors=True)
        # find H/L/Ag(s) contacts
        inferred_complexes =  self._find_3_parts_complexes(lh_contact_count, 
                                                           ag_contact_count)
        # Structure the output
        # complexes = [
        #   [H1, L1, [Ag1a, Ag1b, ...]], 
        #   [H2, L2, [Ag2a, Ag2b, ...]], 
        #   ...]
        for comp in inferred_complexes:
            temp = ["","",[]]
            # H and L chain
            for i in [0,1]:
                if comp[i] in self.h_chain_ids:
                    temp[0] = comp[i]
                elif comp[i] in self.l_chain_ids:
                    temp[1] = comp[i]
                
            # Ag chains
            temp[2] = comp[2:]
            if temp[0] != "" and temp[1] != "" and \
               temp[2]:
                complexes.append(temp)

    ## \brief Parse Intervor's results.
    ## \details Return two dictionnary, one counting the number of contacts between all H 
    ## and L chains, one counting the number of contacts between all Ag and H or 
    ## L chains.
    def _get_info_from_xml(self, dir_name, lh_contact_dict, ag_contact_dict):
        interface_db = PALSE.PALSE_xml_DB()
        all_chains = self.l_chain_ids | self.h_chain_ids | self.ag_chain_ids

        # Get file (and prevent messy output in the shell)
        try:
            sys.stdout = open("IGAg_data_manager_intervor_bif_log.txt", "a")
        except IOError:
            sys.exit("Could not open IGAg_data_manager_intervor_bif_log.txt")
           
        interface_db.load_from_directory(dir_name, "sbl-bif-chains-atomic__interfaces_graph.xml")
        sys.stdout.close()
        sys.stdout = sys.__stdout__
        
        try:
            contacts = interface_db.get_all_elements_from_database(
                "interfaces_graph/edge_property/property_base")[0]
        except IndexError:
            raise IMGT_exception("Error during partners inference: " + \
                                 "empty graph from sbl-intervor-bif", 
                                 self.file_name)

        # fill the dictionnaries
        for contact in contacts:
            pair =  contact.find("property_value").text
            p1_id = pair[0]
            p2_id = pair[1]
            value = int(contact.find("property_base/property_value").text)

            if not(p1_id in all_chains and p2_id in all_chains):
                continue
            key = (p1_id, p2_id)

            p1_is_ag = p1_id in self.ag_chain_ids
            p2_is_ag = p2_id in self.ag_chain_ids
            # (L or H) vs Ag contact. != -> xor
            if p1_is_ag != p2_is_ag:
                ag_contact_dict[key] = value
            # L vs H contact
            elif not (p1_is_ag or p2_is_ag):
                if value >= L_H_NB_CONTACT_CUTOFF:
                    lh_contact_dict[key] = value
            # Ag vs Ag contact we do not care
            # else: pass

    def _get_nb_ag_contacts(self, lh, ag, ag_contact_dict):
        key1 = tuple(sorted([lh[0], ag]))
        key2 = tuple(sorted([lh[1], ag]))
        h_contacts = 0
        l_contacts = 0
        if key1 in ag_contact_dict:
            h_contacts = ag_contact_dict[key1]
        if key2 in ag_contact_dict:
            l_contacts = ag_contact_dict[key2]
        nb_igag_contacts = h_contacts + l_contacts
        return nb_igag_contacts

    def _get_lh_partners(self, lh_contact_dict):
        # convert the dictionary to a list, remove pairs with 
        # nb_contact < CONTACT_NB_CUTOFF (non-specific contacts)
        lh_contact_list = []
        for elt in lh_contact_dict.items():
            if elt[1] >= CONTACT_NB_CUTOFF:
                lh_contact_list.append(elt)
        # reverse-sort by number of contacts
        lh_contact_list.sort(key = lambda x: x[1], reverse=True)       
        # chains already included in a LH complex
        taken = set()
        # pairs of LH with highest number of contacts
        best_lh = []
        # take the best LH pairs (highest number of contacts)from the 
        # reverse-sorted list) so that no chain appears in two LH pairs
        for cont in lh_contact_list:
            if not (cont[0][0] in taken or cont[0][1] in taken):
                best_lh.append(sorted(list(cont[0])))
                taken.add(cont[0][0])
                taken.add(cont[0][1])
        return best_lh   


    ## \brief Infer which chains form a complex based on the number of contacts between pairs of chains. 
    ## \details A complex must have exactly one H chain, one L chain, and
    ## one or more Ags.
    ## Returns a list of complexes. A complex is a list were the two first elements
    ## are H and L chains (unordered) and the remaining elements are the Ag chains.
    def _find_3_parts_complexes(self, lh_contact_dict, ag_contact_dict):
        # list of comnplexes
        result = []
        best_lh = self._get_lh_partners(lh_contact_dict)
        for ag in self.ag_chain_ids:
            ag_multiplicity = 0
            # max_val = 0
            # max_indx = -1
            # res = []
            chains_in_contact = []
            for lh in best_lh:
                nb_igag_contacts = self._get_nb_ag_contacts(lh, ag, ag_contact_dict)
                if nb_igag_contacts >= CONTACT_NB_CUTOFF:
                    ag_multiplicity += 1
                    chains_in_contact.append(lh[0:2])
                    lh.append(ag)

            # Issue an exception if an Ag is in contact with several IGs
            if ag_multiplicity > 1:
                self.exception_handlers["post_processing"].record(
                    Ag_with_multiple_IGs_exception(self.file_name, ag, chains_in_contact))

        # if there is an Ag with the H and L chains
        for elt in best_lh:
            if len(elt) > 2:
                result.append(elt)
                
        return result

    ## Dump number of atoms at the interfaces for statistics.
    def dump_lh(self, lh):
        lh_fh = open("lh_nb_atoms.txt", "a")
        for key in lh:
            lh_fh.write("%s\n" % lh[key])
        lh_fh.close()
        
    def __str__(self):
        return ("Partners_inferencer:\n" + 
        "h chains: %s\n" % self.h_chain_ids + 
        "l chains: %s\n" % self.l_chain_ids +
        "ag chains: %s\n" % self.ag_chain_ids +
        "IG_ag_specfication: %s\n" % self.ig_ag_spec)

    def __repr__(self):
        return ("Partners_inferencer(h_chain_ids=%r, l_chain_ids=%r, ag_chain_ids=%r, " % \
               (self.h_chain_ids,  self.l_chain_ids,  self.ag_chain_ids) + 
               "ig_ag_spec=%r, file_name=%r, exception_handlers=%r)" % \
               (self.ig_ag_spec, self.file_name, self.exception_handlers))


"""
def _infer_partners_macpi_mipa_policy(lh_chains, ag_chains, 
                                      ag_contact_dict, complexes):
# for each IG, add all Ags in contact with it, even if the Ag was in
# contacts with other IGs.
    for lh in lh_chains:
        for ag in ag_chains:
            nb_igag_contacts = self._get_nb_ag_contacts(lh, ag, ag_contact_dict)
            if nb_igag_contacts >= CONTACT_NB_CUTOFF:
                if lh not in complexes:
                    complexes[lh] = set()
                complexes[lh].add(ag)

def _infer_partners_not_macpi_mipa_policy(lh_chains, ag_chains, 
                                      ag_contact_dict, complexes):
# for each IG, only add the Ag with highest number of contacts, even
# if it was selected by other IGs
    for lh in lh_chains:
        max_contacts = 0
        max_contact_ags = []
        for ag in ag_chains:
            nb_igag_contacts = self._get_nb_ag_contacts(lh, ag, ag_contact_dict)
            if nb_igag_contacts >= CONTACT_NB_CUTOFF:
                if nb_igag_contacts > max_contacts:
                    max_contacts = nb_igag_contacts
                    max_contact_ags = [ag]
                elif nb_igag_contacts == max_contacts:
                    max_contact_ags.append(ag)
        if len(max_contact_ags > 1):
            msg = "Warning: Partners_inferencer::_infer_partners_not_macpi_mipa_policy(): " + \
                  "tie between several Ag (%s), first one taken" % ", ".join(max_contact_ags)
            print(msg)
            logger.warning(msg)
        # there must be at least one Ag
        if lh not in complexes and max_contacts_ag:
            complexes[lh] = set()
        complexes[lh].add(max_contact_ag[0])

def _infer_partners_macpi_not_mipa_policy(lh_chains, ag_chains, 
                                          ag_contact_dict, complexes):
# for each Ag, only add the IG with highest number of contacts, even
# if it was selected by other Ags
    for ag in ag_chains:
        max_contacts = 0
        max_contact_lh = []
        for lh in lh_chains:
            nb_igag_contacts = self._get_nb_ag_contacts(lh, ag, ag_contact_dict)
            if nb_igag_contacts >= CONTACT_NB_CUTOFF:
                if nb_igag_contacts > max_contacts:
                    max_contacts = nb_igag_contacts
                    max_contact_lh = [lh]
                elif nb_igag_contacts == max_contacts:
                    max_contact_lh.append(lh)
        if len(max_contact_lh > 1):
            msg = "Warning: Partners_inferencer::_infer_partners_macpi_not_mipa_policy(): " + \
                  "tie between several IG (%s), first one taken" % ", ".join(max_contact_lh)
            print(msg)
            logger.warning(msg)
        if max_contact_lh[0] not in complexes:
            complexes[max_contact_lh[0]] = set()
        complexes[max_contact_lh[0]].add(ag)
            
def _infer_partners_not_macpi_not_mipa_policy(lh_chains, ag_chains, 
                                              ag_contact_dict, complexes):
# Only put together IG and Ags which are mutual partners with the
# maximum number of contacts
    max_lh_for_ag = {}
    max_ag_for_lh = {}
    # get the best Ag/IG for all IG/Ag
    for lh in lh_chains:
        for ag in ag_chains:
            nb_igag_contacts = self._get_nb_ag_contacts(lh, ag, ag_contact_dict)
            if nb_igag_contacts >= CONTACT_NB_CUTOFF:
                if (not lh in max_ag_for_lh) or (nb_igag_contacts > max_ag_for_lh[lh][1]):
                    max_ag_for_lh[lh] = (ag, nb_igag_contacts)
                if (not ag in max_lh_for_ag) or (nb_igag_contacts > max_lh_for_ag[ag][1]):
                    max_lh_for_ag[ag] = (lh, nb_igag_contacts)
    # given the best Ag for an IG, check that the IG is best for the Ag
    for lh in lh_chains:
        for ag in ag_chains:
            if max_lh_for_ag[lh] == max_lh_for_lh[ag]:
                complexes[lh] = set([ag])
            else:
                msg = "Warning: Partners_inferencer::_infer_partners_not_macpi_not_mipa_policy(): " + \
                      "the configuration cannot be solved."
                print(msg)
                logger.warning(msg)
"""

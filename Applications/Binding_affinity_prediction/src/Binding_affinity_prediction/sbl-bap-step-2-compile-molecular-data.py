#\sbl_add_program_to_Applications{sbl-bap-step-2-compile-molecular-data.py, SIMON PUT YOUR SHORT, Binding_affinity_prediction}

#!/usr/bin/python
from __future__ import division

import sys
import os
import optparse
import itertools

from SBL import Binding_affinity_utils as ba_utils
import Protein_complex_analysis_molecular_data_structures as pcamds

from xml.etree.ElementTree import ParseError

class SBL_results_compiler(object):

    # experimental
    # possible_contact_type_classes = ["polar_charged", "mixed", "non_polar"]
    possible_contact_type_classes = ["all"]
    # possible_contact_location_classes = ["bicolor", "buried", "nis"]
    possible_contact_location_classes = ["all"]
    possible_contact_classes = [x for x in itertools.product(possible_contact_type_classes, possible_contact_location_classes)]

    def __init__(self, eifp=None, bo=False, ofn="affinity_dataset.txt", verb=False):
        self._entries_info_fpath = eifp
        self._bound_only         = bo
        self._out_fname          = ofn
        self._verbose            = verb
        self._data_directory     = None
        #
        self._eisen_solvation_threshold_for_polar = 0
        self._entry_infos = dict()
        #
        # what should be given in an auxiliairy data file
        # self._all_kd = {}
        self._all_delta_g = {}
        self._all_irmsd = {}
        self._all_nb_atoms_ligand = {}
        #
        # what will be computed
        self._reinitialize()
        self._get_contacts_area = False

    def parse_command_line(self):
        parser = optparse.OptionParser(description=("Compile data and compute relevant properties from "
                                                    "the output of run_sbl_applications_for_affinity.py"))
        parser.add_option("-v", "--verbose", dest="verbose", action="store_true",
                          help="Toggle verbose output", default=False)



        
        group_inputs = optparse.OptionGroup(parser, "Input Data")
        group_inputs.add_option("-f", "--entries-info-file-path", dest="entries_info_fpath", action="store", type=str,
                                help="Path to the XML file containing the affinity data (and optionally irmsd datas well)")

        group_inputs.add_option("-d", "--data-directory", dest="data_directory", action="store", type=str,
                                help="Path to the directory containing the data")
        
        parser.add_option_group(group_inputs)



        
        group_filters = optparse.OptionGroup(parser, "Input Filters")     
        group_filters.add_option("-b", "--bound-only", dest="bound_only", action="store_true",
                                 help="Do not fetch information about the unbound partners")
        group_filters.add_option("-x", "--exclude", dest="excluded", action="store",type=str,
                                 help="IDs of the complexes to be excluded, comma separated", default="")
        group_filters.add_option("-c", "--contacts-area", dest="get_contacts_area", action="store_true", default = False,
                                 help="Force the use of contact area values computed from step 1")        
        parser.add_option_group(group_filters)


        group_outputs = optparse.OptionGroup(parser, "Output Data")     
        group_outputs.add_option("-o", "--output-file-name", dest="out_fname", action="store", type=str,
                                 help="Name of the output file", default="affinity_dataset.xml")
        parser.add_option_group(group_outputs)
        
        
        (options, args) = parser.parse_args()

        if not options.entries_info_fpath:
            parser.error("option -f/--entries-info-file-path is required")
        if not options.data_directory:
            parser.error("option -d/--data-directory is required")
            
        self._entries_info_fpath = options.entries_info_fpath
        self._bound_only = options.bound_only
        self._out_fname = options.out_fname
        self._verbose = options.verbose
        self._data_directory = os.path.abspath(options.data_directory)
        self._excluded = set(options.excluded.split(","))
        self._get_contacts_area = options.get_contacts_area

    def _reinitialize(self):
        self._current_bound_pdb_id = None
        self._current_bound_chain_ids = None
        self._current_prop_atoms_matched = None
        self._current_ivwipl = None
        self._current_sum_atoms_at_interface_so_1_volume_differences = None
        self._current_sum_atoms_at_interface_so_gt_1_volume_differences = None
        self._current_sum_atoms_not_at_interface_buried_volume_differences = None
        self._current_sum_atoms_not_at_interface_not_buried_volume_differences = None
        self._current_bound_nis_polar_percent = None
        self._current_bound_nis_charged_percent = None
        self._current_nis_polar_diff_percent = None
        self._current_nis_charged_diff_percent = None
        self._current_bound_solvent_interaction = None
        self._current_bound_polar_surface = None
        #
        # experimental
        self._contact_ivwipl = {}
        self._contact_solvent_interaction = {}
        self._contact_polar_surface = {}


    ## Reads the information from the affinity_benchmark.xml file. Namely,
    ## K_D, Delta_G and IRMSD for each entry
    def _fill_entry_infos(self):
        path, fname = os.path.split(self._entries_info_fpath)
        db = ba_utils.prepare_PALSE_database(path, fname)
        entries = db.get_all_elements_from_database("entry")[0]
        for entry in entries:
            # some values are only known approximately, remove the
            # xml-sanitized "<" (= "*lt*") sign for them
            # kd = float(entry.find("Kd_-M-").text.replace("*lt*", ""))
            delta_g = float(entry.find("dG").text)
            if self._bound_only:
                irmsd = None
            else:
                # the IRMSD is not necessarily given
                try:
                    irmsd = float(entry.find("I-RMSD").text)
                except ParseError:
                    irmsd = None
            pdb_id_and_chains = "%s_%s_%s" % (entry.find("complex_pdb").text,
                                              entry.find("chainsA").text,
                                              entry.find("chainsB").text)
            nb_atoms_ligand_elt = entry.find("nb_atoms_ligand")
            if nb_atoms_ligand_elt is not None:
                nb_atoms_ligand = int(nb_atoms_ligand_elt.text)
            else:
                nb_atoms_ligand = None
                # DEBUG
                # print("None")
            self._all_delta_g[pdb_id_and_chains] = delta_g
            self._all_irmsd[pdb_id_and_chains] = irmsd
            self._all_nb_atoms_ligand[pdb_id_and_chains] = nb_atoms_ligand


    ## Map the info found in affinity_benchmark.xml to the computed
    ## results. It is also a sanity check to see whether the chains
    ## processed match those in the file
    def _get_entry_info_from_xml_file(self, p_res_dir):
        # the directory name should be like
        # <PDB_ID>_<RECEPTOR_CHAIN>_<LIGAND_CHAIN>. If no entry this
        # identifier, it could be that <RECEPTOR_CHAIN> and
        # <LIGAND_CHAIN> have been exchanged so we try to swap
        # them. If it fails we exit.
        if p_res_dir in self._all_delta_g:
            assert(p_res_dir in self._all_irmsd)
            key = p_res_dir
        else:
            m_elts = p_res_dir.split("_")
            m_swapped_chains_res_dir = "%s_%s_%s" %(m_elts[0], m_elts[2], m_elts[1])
            if m_swapped_chains_res_dir in self._all_delta_g:
                assert(m_swapped_chains_res_dir in self._all_irmsd)
                key = m_swapped_chains_res_dir
            else:
                sys.exit("Directory %s was not found in the entry infos file\n" % p_res_dir)
        # kd = self._all_kd[key]
        delta_g = self._all_delta_g[key]
        irmsd = self._all_irmsd[key]
        nb_atoms_ligand = self._all_nb_atoms_ligand[key]
        # return (kd, delta_g, irmsd)
        return (delta_g, irmsd, nb_atoms_ligand)

    ## Count the number of non-buried residues at interface by type.
    def _update_nis_number(self, p_nis_container, p_residue):
        assert(p_residue.residue_type is not None)
        assert(p_residue.is_at_interface is not None)
        assert(p_residue.is_buried is not None)
        #
        m_residue_type = p_residue.residue_type
        if not p_residue.is_at_interface and not p_residue.is_buried:
            if m_residue_type not in p_nis_container:
                p_nis_container[m_residue_type] = 0
            p_nis_container[m_residue_type] += 1
    
    ## Compute the shelling order divided by atom volume for an interface
    ## atom possibly limited to particular shelling orders
    def _update_ivwipl(self, p_atom, lower_so=None, upper_so=None):
        assert(p_atom.is_at_interface is not None)
        assert(p_atom.volume is not None)
        assert(p_atom.volume != 0)
        #
        if p_atom.is_at_interface:
            assert(p_atom.shelling_order is not None)
            #
            if (lower_so is None or p_atom.shelling_order >= lower_so) and \
               (upper_so is None or p_atom.shelling_order <= upper_so):
                return p_atom.shelling_order / p_atom.volume
            else:
                return 0
        else:
            return 0

    ## Get the surface contributed by an atom of a certain polarity
    def _update_polar_surface(self, p_atom, p_threshold):
        assert(p_atom.solvation is not None)
        assert(p_atom.sasa is not None)
        #
        if p_atom.solvation < p_threshold:
            return p_atom.sasa 
        else:
            return 0

    ## Check that a residue is at the surface
    def _update_surface_residues(self, p_residue):
        assert(p_residue.is_buried is not None)
        assert(p_residue.is_at_interface is not None)
        #
        if (not p_residue.is_buried) and (not p_residue.is_at_interface):
            return 1
        else:
            return 0
        

    # A bit clunky but I have to check the remainder of the pipeline
    # before changing the order of the columns
    def _init(self):
        if self._entries_info_fpath is None:
            sys.exit("SBL_results_compiler Error: No entry info file specified.")
        self._fill_entry_infos()

    # experimental
    def _get_contact_class(self, contact, res1, res2):
        # Defining the contact types: we reduce the 6 possible
        # polar/non-polar/charged pairs into 3 by grouping charged
        # and polar together
        contact_type = contact.contact_type
        is_bicolor = contact.crosses_interface
        contact_type_class = "all"
        """
        contact_type_class = None
        pol_char = ["polar", "charged"]
        if contact_type[0] in pol_char:
            if contact_type[1] in pol_char:
                # polar / charged only
                contact_type_class = "polar_charged"
            else:
                # mixture
                contact_type_class = "mixed"
        else:
            if contact_type[1] in pol_char:
                # mixed
                contact_type_class = "mixed"
            else:
                # non-polar only
                contact_type_class = "non_polar"
        """
        #
        # Defining the contact locations: we reduce the 7 possible
        # interface, NIS, buried pairs (+1 for bicolor edge) into
        # 3 by grouping them into: bicolor, internal (interface or
        # buried) and surface
        contact_location_class = "all"
        """
        contact_location_class = None
        if is_bicolor:
            contact_location_class = "bicolor"
        elif res1.is_at_interface and res2.is_at_interface or \
             res1.is_at_interface and res2.is_buried or \
             res1.is_buried and res2.is_at_interface or \
             res1.is_buried and res2.is_buried:
            contact_location_class = "buried"
        else:
            assert(not (res1.is_buried and res2.is_buried))
            contact_location_class = "nis"
        """
        #
        # Contact class: both previous type and location classes
        return (contact_type_class, contact_location_class)

    # experimental
    def _compile_bound_with_contacts(self, cdc):
        res_contacts = cdc.bound_file_data.residue_contacts
        #
        contact_ivwipl = {}
        contact_solvent_interaction = {}
        contact_polar_surface = {}
        #
        total_contact_area = {}
        # contact area  when at least one residue is at interface
        ivwipl_contact_area = {}
        #
        for key in SBL_results_compiler.possible_contact_classes:
            total_contact_area[key] = 0
            ivwipl_contact_area[key] = 0
            contact_ivwipl[key] = 0
            contact_solvent_interaction[key] = 0
            contact_polar_surface[key] = 0


        for res_pair_key in res_contacts:
            res1_key, res2_key = res_pair_key
            # pdb_id and chain_id
            chain1_key = res1_key[0:2]
            chain2_key = res2_key[0:2]
            res1 = cdc.bound_file_data.chains[chain1_key].residues[res1_key]
            res2 = cdc.bound_file_data.chains[chain2_key].residues[res2_key]
            contact_area = res_contacts[res_pair_key].area
            nb_atoms1 = len(res1.atoms)
            nb_atoms2 = len(res2.atoms)
            contact_class = self._get_contact_class(res_contacts[res_pair_key], res1, res2)
            #
            total_contact_area[contact_class] += contact_area
            #
            res1_ivwipl = 0
            res1_solvent_interaction = 0
            res1_polar_surface = 0
            for atom_key in res1.atoms:
                atom1 = res1.atoms[atom_key]
                assert((atom1.is_at_interface == False and atom1.shelling_order is None) or \
                       (atom1.is_at_interface == True and atom1.shelling_order is not None))
                assert((atom1.sasa == 0 and atom1.is_buried == True) or \
                       (atom1.sasa != 0 and atom1.is_buried == False))
                assert(atom1.is_at_interface is not None)
                #
                res1_ivwipl += self._update_ivwipl(atom1)
                res1_solvent_interaction += atom1.sasa * atom1.solvation
                res1_polar_surface += self._update_polar_surface(atom1, self._eisen_solvation_threshold_for_polar)

            res2_ivwipl = 0
            res2_solvent_interaction = 0
            res2_polar_surface = 0
            for atom_key in res2.atoms:
                atom2 = res2.atoms[atom_key]
                assert((atom2.is_at_interface == False and atom2.shelling_order is None) or \
                       (atom2.is_at_interface == True and atom2.shelling_order is not None))
                assert((atom2.sasa == 0 and atom2.is_buried == True) or \
                       (atom2.sasa != 0 and atom2.is_buried == False))
                assert(atom2.is_at_interface is not None)
                #
                res2_ivwipl += self._update_ivwipl(atom2)
                res2_solvent_interaction += atom2.sasa * atom2.solvation
                res2_polar_surface += self._update_polar_surface(atom2, self._eisen_solvation_threshold_for_polar)

            # average atomic ivwipl of each residue averaged
            if contact_class not in contact_ivwipl:
                contact_ivwipl[contact_class] = 0
            if res1_ivwipl != 0 and res2_ivwipl != 0:
                contact_ivwipl[contact_class] += (res1_ivwipl / nb_atoms1 + res2_ivwipl / nb_atoms2) / 2
                ivwipl_contact_area[contact_class] += contact_area
            #    
            # total solvation values of each residue averaged
            if contact_class not in contact_solvent_interaction:
                contact_solvent_interaction[contact_class] = 0
            contact_solvent_interaction[contact_class] += (res1_solvent_interaction + res2_solvent_interaction) / 2
            #
            if contact_class not in contact_polar_surface:
                contact_polar_surface[contact_class] = 0
            contact_polar_surface[contact_class] += (res1_polar_surface + res2_polar_surface) / 2
        #
        for key in SBL_results_compiler.possible_contact_classes:
            self._contact_ivwipl[key] = ba_utils.safediv(contact_ivwipl[key], ivwipl_contact_area[key])
            self._contact_solvent_interaction[key] = ba_utils.safediv(contact_solvent_interaction[key], total_contact_area[key])
            self._contact_polar_surface[key] = ba_utils.safediv(contact_polar_surface[key], total_contact_area[key])
    
    # unbound structure only are needed: ivwipl, nis, solvation,
    # polar_surf
    def _compile_bound(self, cdc):
        nis_bound_no_matchings = {}
        ivwipl = 0
        bound_solvent_interaction = 0
        bound_polar_surface = 0
        nb_atoms = 0
        nb_bound_surface_residues = 0

        for chain_key in cdc.bound_file_data.chains:
            bound_chain = cdc.bound_file_data.chains[chain_key]
            #
            for residue_key in bound_chain.residues:
                bound_residue = cdc.bound_file_data.chains[chain_key].residues[residue_key]
                assert((bound_residue.sasa == 0 and bound_residue.is_buried == True) or \
                       (bound_residue.sasa != 0 and bound_residue.is_buried == False))
                #
                self._update_nis_number(nis_bound_no_matchings, bound_residue)
                nb_bound_surface_residues += self._update_surface_residues(bound_residue)
                #
                for atom_key in bound_residue.atoms:
                    bound_atom = cdc.bound_file_data.chains[chain_key].residues[residue_key].atoms[atom_key]
                    assert((bound_atom.is_at_interface == False and bound_atom.shelling_order is None) or \
                           (bound_atom.is_at_interface == True and bound_atom.shelling_order is not None))
                    assert((bound_atom.sasa == 0 and bound_atom.is_buried == True) or \
                           (bound_atom.sasa != 0 and bound_atom.is_buried == False))
                    assert(bound_atom.is_at_interface is not None)
                    #
                    nb_atoms += 1
                    #
                    ivwipl += self._update_ivwipl(bound_atom)
                    #
                    bound_solvent_interaction += bound_atom.sasa * bound_atom.solvation
                    bound_polar_surface += self._update_polar_surface(bound_atom, self._eisen_solvation_threshold_for_polar)

        bound_nis_polar_percent = nis_bound_no_matchings["polar"] / nb_bound_surface_residues
        bound_nis_charged_percent = nis_bound_no_matchings["charged"] / nb_bound_surface_residues

        self._current_ivwipl = ivwipl
        self._current_bound_solvent_interaction = bound_solvent_interaction
        self._current_bound_polar_surface = bound_polar_surface
        self._current_bound_nis_polar_percent = bound_nis_polar_percent
        self._current_bound_nis_charged_percent = bound_nis_charged_percent
        self._current_nb_atoms = nb_atoms

        # experimental
        # self._compile_bound_with_contacts(cdc)

    # matching necessary between bound and unbound structures:
    # prop_atoms_matched, s_diff_vol, nis_diff, residue volume
    # variations
    def _compile_unbound(self, cdc):
        nb_atoms_matched = 0
        #
        sum_atoms_at_interface_so_1_volume_differences = 0
        sum_atoms_at_interface_so_gt_1_volume_differences = 0
        sum_atoms_not_at_interface_buried_volume_differences = 0
        sum_atoms_not_at_interface_not_buried_volume_differences = 0
        #
        nis_bound_nb = dict()
        nis_unbound_nb = dict()

        for chain_key in cdc.bound_file_data.chains:
            bound_chain = cdc.bound_file_data.chains[chain_key]
            assert(chain_key in cdc.chain_matchings)
            #
            unbound_chain_key = cdc.chain_matchings[chain_key]
            unbound_pdb_id = unbound_chain_key[0]
            unbound_chain = cdc.unbound_files_data[unbound_pdb_id].chains[unbound_chain_key]
            #
            for residue_key in bound_chain.residues:
                bound_residue = cdc.bound_file_data.chains[chain_key].residues[residue_key]
                assert((bound_residue.sasa == 0 and bound_residue.is_buried == True) or \
                       (bound_residue.sasa != 0 and bound_residue.is_buried == False))
                #
                if residue_key not in cdc.residue_matchings:
                    if self._verbose:
                        print("Residue not found in matchings: %s %s %s %s" % residue_key)
                    continue
                unbound_residue_key = cdc.residue_matchings[residue_key]
                unbound_residue = unbound_chain.residues[unbound_residue_key]
                assert((unbound_residue.sasa == 0 and unbound_residue.is_buried == True) or \
                       (unbound_residue.sasa != 0 and unbound_residue.is_buried == False))
                #
                self._update_nis_number(nis_bound_nb, bound_residue)
                self._update_nis_number(nis_unbound_nb, unbound_residue)
                #
                for atom_key in bound_residue.atoms:
                    bound_atom = cdc.bound_file_data.chains[chain_key].residues[residue_key].atoms[atom_key]
                    assert((bound_atom.is_at_interface == False and bound_atom.shelling_order is None) or \
                           (bound_atom.is_at_interface == True and bound_atom.shelling_order is not None))
                    assert((bound_atom.sasa == 0 and bound_atom.is_buried == True) or \
                           (bound_atom.sasa != 0 and bound_atom.is_buried == False))
                    #
                    if not atom_key in cdc.atom_matchings:
                        if self._verbose:
                            print("Atom not found in matchings: %s %s" % atom_key)
                        continue
                    nb_atoms_matched += 1
                    #
                    unbound_atom_key = cdc.atom_matchings[atom_key]
                    unbound_atom = unbound_residue.atoms[unbound_atom_key]
                    assert((unbound_atom.is_at_interface == False and unbound_atom.shelling_order is None) or \
                           (unbound_atom.is_at_interface == True and unbound_atom.shelling_order is not None))
                    assert((unbound_atom.sasa == 0 and unbound_atom.is_buried == True) or \
                           (unbound_atom.sasa != 0 and unbound_atom.is_buried == False))
                    #
                    assert(bound_atom.volume is not None)
                    assert(bound_atom.volume != 0)
                    assert(unbound_atom.volume is not None)
                    assert(unbound_atom.volume != 0)
                    #
                    volume_difference = bound_atom.volume - unbound_atom.volume
                    if bound_atom.is_at_interface:
                        assert(bound_atom.shelling_order is not None)
                        #
                        if bound_atom.shelling_order == 1:
                            sum_atoms_at_interface_so_1_volume_differences += volume_difference
                        else:
                            sum_atoms_at_interface_so_gt_1_volume_differences += volume_difference
                    else:
                        assert(bound_atom.is_buried is not None)
                        #
                        if bound_atom.is_buried:
                            sum_atoms_not_at_interface_buried_volume_differences += volume_difference
                        else:
                            sum_atoms_not_at_interface_not_buried_volume_differences += volume_difference

        prop_atoms_matched = nb_atoms_matched / self._current_nb_atoms

        bound_nb_residues_surface = sum(nis_bound_nb.values())
        unbound_nb_residues_surface = sum(nis_unbound_nb.values())
        #
        nis_polar_diff_percent = nis_bound_nb["polar"] / bound_nb_residues_surface - \
                                 nis_unbound_nb["polar"] / unbound_nb_residues_surface
        nis_charged_diff_percent = nis_bound_nb["charged"] / bound_nb_residues_surface - \
                                   nis_unbound_nb["charged"] / unbound_nb_residues_surface        

        self._current_sum_atoms_at_interface_so_1_volume_differences = sum_atoms_at_interface_so_1_volume_differences
        self._current_sum_atoms_at_interface_so_gt_1_volume_differences = sum_atoms_at_interface_so_gt_1_volume_differences
        self._current_sum_atoms_not_at_interface_buried_volume_differences = sum_atoms_not_at_interface_buried_volume_differences
        self._current_sum_atoms_not_at_interface_not_buried_volume_differences = sum_atoms_not_at_interface_not_buried_volume_differences
        self._current_prop_atoms_matched = prop_atoms_matched
        self._current_nis_polar_diff_percent = nis_polar_diff_percent
        self._current_nis_charged_diff_percent = nis_charged_diff_percent

    def _print_current_data(self, fh, res_dir, bound_pdb_id, bound_chain_ids):
        fh.write("<entry>\n")
        # delta_g, irmsd = self._get_entry_info_from_xml_file(res_dir)
        delta_g, irmsd, nb_atoms_ligand = self._get_entry_info_from_xml_file(res_dir)
        #
        # A bit clunky but I have to check the remainder of the pipeline
        # before changing the order of the columns
        fh.write('<pdb_id type="info">' + bound_pdb_id + '</pdb_id>\n')
        fh.write('<chain_ids type="info">' + bound_chain_ids + '</chain_ids>\n')
        # fh.write('<nb_atoms_ligand type="feature">' + str(nb_atoms_ligand) + '</nb_atoms_ligand>\n')
        # fh.write('<kd>' + kd + '</kd>\n')
        fh.write('<delta_g type="dep_var">' + str(delta_g) + '</delta_g>\n')
        fh.write('<ivwipl type="feature">' + str(self._current_ivwipl) + '</ivwipl>\n')
        fh.write('<nis_polar type="feature">' + str(self._current_bound_nis_polar_percent) + '</nis_polar>\n')
        fh.write('<nis_charged type="feature">' + str(self._current_bound_nis_charged_percent) + '</nis_charged>\n')
        fh.write('<solvation_eisen type="feature">' + str(self._current_bound_solvent_interaction) + '</solvation_eisen>\n')
        fh.write('<polar_surf_area type="feature">' + str(self._current_bound_polar_surface) + '</polar_surf_area>\n')
        #
        # Contact classes: experimental
        # for key in SBL_results_compiler.possible_contact_classes:
        #     tag_name = 'contact_ivwipl_%s_%s' % key
        #     fh.write('<%s type="feature">' % tag_name  + str(self._contact_ivwipl[key]) + '</%s>\n' % tag_name)
        # for key in SBL_results_compiler.possible_contact_classes:
        #     tag_name = 'contact_solvation_eisen_%s_%s' % key
        #     fh.write('<%s type="feature">' % tag_name + str(self._contact_solvent_interaction[key]) + '</%s>\n' % tag_name)
        # for key in SBL_results_compiler.possible_contact_classes:
        #     tag_name = 'contact_polar_surface_%s_%s' % key
        #     fh.write('<%s type="feature">' % tag_name + str(self._contact_polar_surface[key]) + '</%s>\n' % tag_name)
        #
        if not self._bound_only:
            fh.write('<prop_atoms_matched type="info">' +
                     str(self._current_prop_atoms_matched) + '</prop_atoms_matched>\n')
            fh.write('<irmsd type="info">' + str(irmsd) + '</irmsd>\n')
            fh.write('<s_diff_vol_so1 type="feature">' +
                     str(self._current_sum_atoms_at_interface_so_1_volume_differences) +
                     '</s_diff_vol_so1>\n')
            fh.write('<s_diff_vol_sogt1 type="feature">' +
                     str(self._current_sum_atoms_at_interface_so_gt_1_volume_differences) +
                     '</s_diff_vol_sogt1>\n')
            fh.write('<s_diff_vol_not_int_bur type="feature">' +
                     str(self._current_sum_atoms_not_at_interface_buried_volume_differences) +
                     '</s_diff_vol_not_int_bur>\n')
            fh.write('<s_diff_vol_not_int_surf type="feature">' +
                     str(self._current_sum_atoms_not_at_interface_not_buried_volume_differences) +
                     '</s_diff_vol_not_int_surf>\n')
            fh.write('<nis_polar_diff type="feature">' + str(self._current_nis_polar_diff_percent) + '</nis_polar_diff>\n')
            fh.write('<nis_charged_diff type="feature">' +
                     str(self._current_nis_charged_diff_percent) + '</nis_charged_diff>\n')
        fh.write('</entry>\n')
       
    def run(self):
        self._init()

        fh = open(self._out_fname, "w")
        fh.write("<?xml version=\"1.0\"?>\n")
        fh.write("<affinity_data>\n")

        data_dir = os.path.abspath(self._data_directory)
        # DEBUG
        # for res_dir in sorted(os.listdir(data_dir))[0:3]:
        for res_dir in sorted(os.listdir(data_dir)):
            abs_res_dir = os.path.join(data_dir, res_dir)
            if not os.path.isdir(abs_res_dir):
                continue
            # bound_pdb_id = res_dir[0:4]
            # bound_chain_ids = res_dir[5:]
            dir_elts = res_dir.split("_")
            bound_pdb_id = "_".join(dir_elts[0:-2])
            bound_chain_ids = "_".join(dir_elts[-2:])
            #
            if (bound_pdb_id in self._excluded):
                continue
            if self._verbose:
                print("Processing %s" % res_dir)
            #
            cdc = pcamds.Complex_data_collector(abs_res_dir, bdo=self._bound_only)
            cdc.fetch_data(self._get_contacts_area)

            self._compile_bound(cdc)
            if not self._bound_only:
                self._compile_unbound(cdc)

            self._print_current_data(fh, res_dir, bound_pdb_id, bound_chain_ids)
            # probably paranoid: to make sure values do net get carried
            # from one entry to another if something goes wrong
            # happens in between
            self._reinitialize()
        fh.write("</affinity_data>\n")
        fh.close()


if __name__ == "__main__":
    rc = SBL_results_compiler()
    rc.parse_command_line()
    rc.run()

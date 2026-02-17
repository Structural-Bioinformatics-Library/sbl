import os
import pdb
import subprocess

# from Bio.PDB.PDBParser import PDBParser
# from Bio.PDB.Polypeptide import PPBuilder
import textwrap

import numpy as np
from Bio.PDB import *
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.Polypeptide import is_aa

from SBL.PALSE import *

# i################################################################################
# Class reconstructing the signature of an ABW interface
# todo: partner with > 1 chains
# todo: pass range of interest, instead of the whole sequence
"""
Example 1: Consider the following two calls:
sbl-intervor-ABW-atomic.exe -f data/2ajf.pdb -P A -P E
sbl-intervor-ABW-atomic-interface-string.py -f data/2ajf.pdb -p A -q E

The first call generated the interface, stored within sbl-intervor-ABW-atomic__AB__interfaces.xml
The second one generates
list of interface a.a.: 2ajf_A_interface_resids.txt  2ajf_E_interface_resids.txt
interface code:       : 2ajf_A_interface_code.txt    2ajf_E_interface_code.txt
vmd-1vfb.vmd

Example 2:  same two calls for an antibody - antigen complex
sbl-intervor-ABW-atomic.exe -f data/1vfb.pdb -P AB -P C
sbl-intervor-ABW-atomic-interface-string.py -f data/1vfb.pdb -p AB -q C

1vfb_A_interface_code.txt    1vfb_B_interface_code.txt    1vfb_C_interface_code.txt
1vfb_A_interface_resids.txt  1vfb_B_interface_resids.txt  1vfb_C_interface_resids.txt
vmd-1vfb.vmd

The class constructor runs in three main steps:
Step 1. collect chains and resids for chains of the partners from the PDB file
Step 2. collect the resids of aa at the ABS interface
Step 3. dump the string
Step 4. also dump a vmd-pdbid.vmd file containing one selection for each chain contributing to the interface

"""

# string of resid + insertion code if != ""
def resid_with_ins_code(pair):
    (r,c) = pair
    s = ("%s%s" % (str(r), c if c!=' ' else ''))
    return s

# i################################################################################
class Intervor_interface_signature_dumper:

    def __init__(
        self,
        ifname_pdb,
        dir_xml,
        partner_A_chains=None,
        partner_B_chains=None,
        abw_mode="ABW",
        verbose=0,
        odir=None,
    ):

        self.ifname_pdb = ifname_pdb
        self.dir_xml = dir_xml
        self.verbose = verbose
        self.odir = odir
        self.abw_mode = abw_mode

        aux = os.path.split(self.ifname_pdb)
        # Remove .pdb, .cif, or .mmcif extension
        self.pdbid = re.sub(r"\.(pdb|cif|mmcif)$", "", aux[1], flags=re.IGNORECASE)

        # Partners may be provided explicitly or discovered from the XML file
        self.partner_A_chains_str = None
        self.partner_A_chains = None
        self.partner_B_chains_str = None
        self.partner_B_chains = None

        if partner_A_chains is not None and partner_B_chains is not None:
            re_chains = re.compile("([A-Z1-9]+)") # NB: some pdb uses integers instead of letters as chainid
            remA = re_chains.search(partner_A_chains)
            if remA:
                self.partner_A_chains_str = partner_A_chains  # "AB"
                self.partner_A_chains = list(remA.group(1))  # ['A', 'B']

            remB = re_chains.search(partner_B_chains)
            if remB:
                self.partner_B_chains_str = partner_B_chains
                self.partner_B_chains = list(remB.group(1))

            if not self.partner_A_chains or not self.partner_B_chains:
                sys.exit(
                    "Problems with chains spec for partners: %s %s"
                    % (partner_A_chains, partner_B_chains)
                )

        self.chainid_to_pdbchain = {}
        self.chain_to_residic = {} # all (resid, ic) of that chain
        self.chain_to_iresidic = {}# only residues at the interface

    # Step 1: for each chain, collect its a.a. PRESENT IN THE STRUCTURE
    # NB: can be done in 2 ways
    def collect_chains(self, chain_spec):
        # https://github.com/biopython3/biopython/tree/master/Bio/PDB
        # Use appropriate parser based on file extension
        ext = os.path.splitext(self.ifname_pdb)[1].lower()
        if ext in ('.cif', '.mmcif'):
            p = MMCIFParser(QUIET=True)
        else:
            p = PDBParser(QUIET=True)
        structure = p.get_structure("my-name", self.ifname_pdb)
        # toto:check there is a single model
        model = structure[0]
        pdbchain = model[chain_spec]
        # save that chain
        # class 'Bio.PDB.Chain.Chain'>
        self.chainid_to_pdbchain[chain_spec] = pdbchain

        # collect all pairs (resid, insection code) for that chain
        residic_all = [] # collect all pairs (resid, insertion code)
        #for residue in pdbchain:
        #    if len(residue):  # residue has at least one atom
        seen = set()
        #for atom in pdbchain.get_atoms():
        #    residue = atom.get_parent()

        for residue in pdbchain:
            #if len(residue)==0:  # ensure it has atoms
            #    continue
            assert(len(residue)>0)
            if not is_aa(residue, standard=True):
                print(f"Skipping non std residue {resname}")
                continue

            hetflag, resseq, icode = residue.get_id()
            p = (resseq, icode)
            resname = residue.get_resname()

            if p in seen:
                continue

            seen.add(p)
            residic_all.append(p)

        self.chain_to_residic[chain_spec] = residic_all
        #print(residic_all)

    # Step 2: collect all interface particles, in 3 steps
    # a. collect particles defined in the 3 sections of the xml file ie particles / contacts / frontier
    # b. filter by chain id -- focus on a given chain
    # c. keep those particles involved in contacts only
    def get_resids_at_interface(self, chain_spec):
        # Record the res_id from the RBD interface
        database = PALSE_xml_DB()

        # Match any interfaces.xml file in the directory
        regex_string_for_interface_file = r".*interfaces.xml"
        if self.verbose in [1, 3]:
            print(regex_string_for_interface_file)
        database.load_from_directory(self.dir_xml, regex_string_for_interface_file)

        if len(database.database) == 0:
            print("WARNING: no XML interface files found in '%s' matching '%s'" % (self.dir_xml, regex_string_for_interface_file))
            self.chain_to_iresidic[chain_spec] = []
            return

        # Particles defined in the "particles" section
        # particles/atoms involved at the AB interface
        try:
            particles_ab = database.get_all_elements_from_database("AB_interface_output/AB_interface_details/connected_component/particles/particle")[0]
            if self.verbose in [1, 3]:
                print("AB", len(particles_ab))
        except:
            if self.verbose in [1, 3]:
                print("AB is empty")
            particles_ab = []
        try:
            # particles/atoms involved at the ABW interface
            particles_aw_bw = database.get_all_elements_from_database(
                "AW-BW_interface_output/AW-BW_interface_details/connected_component/particles/particle")[0]
            if self.verbose in [1, 3]:
                print("AW-BW", len(particles_aw_bw))
        except:
            if self.verbose in [1, 3]:
                print("AW-BW is empty")
            particles_aw_bw = []

        # Particles defined in the "contacts" section
        particles_contact_ab, particles_contact_aw_bw = [], []
        for particle_type in ["particle_1", "particle_2"]:
            try:
                particles_contact_ab += database.get_all_elements_from_database(f"AB_interface_output/AB_interface_details/connected_component/contacts/contact/{particle_type}")[0]
            except:
                pass

            try:
                particles_contact_aw_bw += database.get_all_elements_from_database(
                    "AW-BW_interface_output/AW-BW_interface_details/connected_component/contacts/contact/%s"
                    % particle_type
                )[0]
            except:
                pass

        particles_ab = particles_ab + particles_contact_ab
        particles_aw_bw = particles_aw_bw + particles_contact_aw_bw

        # Particles defined in the "frontier" section

        for particle_type in ["particle_1", "particle_2", "particle_3"]:
            try:
                particles_ab = (
                    particles_ab
                    + database.get_all_elements_from_database(
                        "AB_interface_output/AB_interface_details/connected_component/frontier/contact_order_3/%s"
                        % particle_type
                    )[0]
                )
            except:
                pass
            try:
                particles_aw_bw = (
                    particles_aw_bw
                    + database.get_all_elements_from_database(
                        "AW-BW_interface_output/AW-BW_interface_details/connected_component/frontier/contact_order_3/%s"
                        % particle_type
                    )[0]
                )
            except:
                pass

        # we may proceed with the AB, or the AW-BW, or the ABW=AB+AW-BW interface
        # particles_contact records all the particles involved in a contact, to filter those who aren't
        if self.abw_mode == "AB":
            particles = particles_ab
            particles_contact = particles_contact_ab
        elif self.abw_mode == "AW-BW":
            particles = particles_aw_bw
            particles_contact = particles_contact_aw_bw
        else:
            particles = list(set(particles_ab + particles_aw_bw))
            particles_contact = list(
                set(particles_contact_ab + particles_contact_aw_bw)
            )

        # filter the particles that are part of the chain
        filtered_by_chain = database.filter_elements_by_data_values_equal_to(particles, "chain_identifier", chain_spec)

        # filter the particles, to keep only those involved in a contact
        list_particles_id_contact = set([particle.get("object_id_reference") for particle in particles_contact])  # list containing the object_id of each particle involved in a contact
        filtered_by_contact = []
        for particle in filtered_by_chain:
            if particle.get("object_id") in list_particles_id_contact:
                if database.get_all_data_values_from_elements([particle], "is_atom", int)[0][0]:  # A boolean to check if it's an atom
                    if (database.get_all_data_values_from_elements([particle], "residue_name")[0][0] != "HOH"):  # Check if it's not water
                        filtered_by_contact.append(particle)

        # grab all resids
        resids = database.get_all_data_values_from_elements(filtered_by_contact, "residue_sequence_number", int)
        ins_codes = database.get_all_data_values_from_elements(filtered_by_contact, "insertion_code", int)
        ins_codes = [chr(p[0]) for p in ins_codes] # list of insertion codes
        resids = PALSE_DS_manipulator.convert_listoflists_to_list(resids) # list of resids

        # NEW
        # sort by increasing resid
        pairs = list(zip(resids, ins_codes)) # map resid to its insertion code
        pairs.sort(key=lambda x: x[0])
        iresids_tmp = [ (p[0], p[1]) for p in pairs ]

        iresids = [] # interface resids
        seen = set()
        for p in iresids_tmp:
            (r,c) = p
            if p in seen:
                continue
            seen.add( p )
            iresids.append(p)

        msg = "Interface %s for chain(s) %s contains %s residues:" % (self.abw_mode, chain_spec, len(iresids))
        self.chain_to_iresidic[chain_spec] = iresids
        out = " ".join(resid_with_ins_code(e) for e in iresids) + "\n"

        # OLD
        #resids_set = set(resids)
        #resids_list = sorted(list(set(resids)))
        #msg = "Interface %s for chain(s) %s contains %s residues:" % (self.abw_mode, chain_spec, len(resids_list))
        #self.chain_to_iresidic[chain_spec] = resids_set
        #out = " ".join(str(e) for e in resids_list)

        if self.odir:
            ofn = "%s/%s_%s_interface_resids.txt" % (self.odir, self.pdbid, chain_spec)
        else:
            ofn = "%s_%s_interface_resids.txt" % (self.pdbid, chain_spec)
        ofp = open(ofn, "w")
        ofp.write(out)
        ofp.close()

    # Step 3: dump interface string
    def interface_string_for_chain(self, chain_spec, width: int = 50):
        # Biopython PDB chain
        pdbchain = self.chainid_to_pdbchain[chain_spec]

        #resids_min_max = self.chainid_min_max_resids[chain_spec]
        residic = self.chain_to_residic[chain_spec] # pairs (resid, insertion_code)
        min_max = (residic[0][0], residic[0][0] + len(residic)-1)


        iresidic = self.chain_to_iresidic[chain_spec] # pairs (resid, insertion_code)
        iresidic_set = set(iresidic)
        # iresids = [p[0] for p in iresidic] # resids only

        if self.verbose in [2, 3]:
            print("\n+++Dumping interface string for chain", chain_spec)
            #print("--Min-max resids for string", chain_spec, resids_min_max)
            print("--Min-max resids for string", chain_spec, min_max)
            print("--Chain", chain_spec, "has", len(list(iresidic)), "interface a.a.:",  sorted(iresidic))
            print("--Interface code (wrapped at", width, "):")

        # Build the full code string as a list of characters first
        chars = []
        #for resid in range(resids_min_max[0], resids_min_max[1] + 1):
        print(f"== About to process {len(iresidic)} amino acids at the interface")

        for res in residic:
            if res in iresidic_set: # must be an interface residue
                residue = pdbchain[(' ', res[0], res[1])]
                aa3 = residue.get_resname()
                try:
                    aa1 = Polypeptide.index_to_one(Polypeptide.three_to_index(aa3))
                except Exception:
                    # nucleic acid fallback (e.g., '  U' or ' DA')
                    aa1 = aa3[-1]
                chars.append(aa1)
            else:
                chars.append("-")
        code = "".join(chars)

        # Format into lines with start/end residue IDs for each chunk
        lines = []
        total = len(code)
        # Sikao: check here
        start_resid_global = min_max[0] # resids_min_max[0]
        end_resid_global = min_max[1] # resids_min_max[1]

        # Build a ruler like: "    |....:....|....:....|..."
        def build_ruler(n):
            ruler = []
            for i in range(1, n + 1):
                # mark each 10th position with '|', 5th with ':', others '.'
                if i % 10 == 0:
                    ruler.append("|")
                elif i % 5 == 0:
                    ruler.append(":")
                else:
                    ruler.append(".")
            return "".join(ruler)

        # Header ruler (aligned with the code columns)
        ruler = build_ruler(min(width, total))
        lines.append(f"{'':>6} {ruler}")

        for offset in range(0, total, width):
            seg = code[offset : offset + width]
            line_start_resid = start_resid_global + offset
            line_end_resid = min(line_start_resid + len(seg) - 1, end_resid_global)
            # Example: "  123  M--A---...---K   182"
            lines.append(f"{line_start_resid:>6} {seg} {line_end_resid:>6}")

        wrapped_text = "\n".join(lines) + "\n"

        if self.verbose in [2, 3]:
            print(wrapped_text)

        # Choose output file
        if self.odir:
            ofn = f"{self.odir}/{self.pdbid}_{chain_spec}_interface_code.txt"
        else:
            ofn = f"{self.pdbid}_{chain_spec}_interface_code.txt"

        with open(ofn, "w", encoding="utf-8") as ofp:
            ofp.write(wrapped_text)
            # ofp.write(str(resids_min_max) + "\n")
            ofp.write(str(min_max) + "\n")


    # Finally, also dump into a file the VMD selection for interface residues
    # NB: selection with insertion codes: chain B and (residue 1 or residue 3 or residue 5A)
    def vmd(self):
        if self.odir:
            ofn = "%s/vmd-%s.vmd" % (self.odir, self.pdbid)
        else:
            ofn = "vmd-%s.vmd" % self.pdbid
        ofp = open(ofn, "w")
        for chain in iter(self.chain_to_iresidic.keys()):
            iresidic =  self.chain_to_iresidic[chain]
            if len(iresidic) == 0:
                continue
            sel = "chain %s and (resid = %s" % (chain, resid_with_ins_code(iresidic[0]))
            for i in range(1, len(iresidic)):
                sel += " or resid = %s" % resid_with_ins_code(iresidic[i])
            sel += ")\n\n"
            ofp.write(sel)
        ofp.close()

    def _discover_partners_from_xml(self):
        """Load the interfaces XML and extract partner chain specs
        (partner_1_chains, partner_2_chains) serialized by the C++ side."""
        database = PALSE_xml_DB()
        regex_string = r".*interfaces.xml"
        if self.verbose in [1, 3]:
            print("Discovering partners from XML with regex:", regex_string)
        database.load_from_directory(self.dir_xml, regex_string)

        try:
            p1_elems = database.get_all_elements_from_database("partner_1_chains")
            p2_elems = database.get_all_elements_from_database("partner_2_chains")
            p1_str = p1_elems[0][0].text.strip()
            p2_str = p2_elems[0][0].text.strip()
        except (IndexError, AttributeError) as e:
            sys.exit("Could not extract partner chain specs from XML file: %s" % str(e))

        self.partner_A_chains_str = p1_str
        self.partner_A_chains = list(p1_str)
        self.partner_B_chains_str = p2_str
        self.partner_B_chains = list(p2_str)

        if self.verbose in [1, 3]:
            print("Partners discovered from XML: A=%s, B=%s" % (p1_str, p2_str))

    def run(self):

        # Step 0: discover partners from the XML if not provided on the command line
        if self.partner_A_chains is None or self.partner_B_chains is None:
            self._discover_partners_from_xml()

        # Step 1: sequences and a.a. randes
        for chain in self.partner_A_chains:
            self.collect_chains(chain)
        for chain in self.partner_B_chains:
            self.collect_chains(chain)
        if self.verbose in [1, 3]:
            print("Ranges of aa for chains of partners:", self.chainid_min_max_resids)

        # Step 2: interface residues
        for chain in self.partner_A_chains:
            self.get_resids_at_interface(chain)
        for chain in self.partner_B_chains:
            self.get_resids_at_interface(chain)

        # Step 3: interface string
        for chain in self.partner_A_chains:
            self.interface_string_for_chain(chain)
        for chain in self.partner_B_chains:
            self.interface_string_for_chain(chain)

        # For the sake of visu: also dump vmd selections
        self.vmd()

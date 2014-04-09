#file Chain_selector.py
"""@package docstring
Documentation for this module.

More details.
"""
import sys
from HL_chain_enum import HL_enum
from IMGT_DS import Pairing_exception

#i################################################################################

## class Chain_selector

#i################################################################################


class Chain_selector:

    """
    Selects a subset of the chains from the IMGT-pdb file to be treated
    
    """


    def __init__(self):
        self.pairing_info = {}
        self.cur_pdb_id = ""
        self.active = False


    def set_active(self):
        if len(self.pairing_info) > 0:
            self.active = True


    # the pdb_id on which we currently work
    def set_pdb_id(self, str):
        if not str in self.pairing_info:
            raise Pairing_exception("PDB ID %s not in the dictionary" % str)
        self.cur_pdb_id = str


    # returns a list containing the infos for all complexes
    # having the current PDB ID
    def get_info(self):
        return self.pairing_info[self.cur_pdb_id]


    def get_ligand_type(self, chain):
        for comp in self.get_info():
            indx = 0
            for chain_id in comp[2]:
                if chain_id == chain:
                    return comp[3][indx]
                indx += 1
        return False

    # returns the index of the complex containing a given chain
    # or -1 if it does not belong to any
    def get_complex_indices(self, chain_id):
        indx = 0
        indices = []
        for comp in self.get_info():
            if chain_id == comp[0] or \
            chain_id ==  comp[1] or \
            chain_id in comp[2]:
                indices.append(indx)
            indx += 1
        
        return indices
    
    def get_chain_type(self, chain):
        for comp in self.get_info():
            if comp[0] == chain:
                return HL_enum.H
            if comp[1] == chain:
                return HL_enum.L
            if chain in comp[2]:
                return HL_enum.Ag
        # Ag or empty dict
        return False


    # reads a SAbDab summary file (tab-separated)
    # and fills a dictionnary with the H chain, L chain,
    # Ag chain(s) and Ag type(s)
    def parse_info (self, filename):
        try:
           fh =  open(filename, "r")
        except IOError:
            sys.exit("Could not open pairings file")
            
        # index by PDB ID.
        # pairing info:
        # 0: pdb id, 1: H chain id, 2: L chain id, 3: model (unused)
        # 4: ligand chains, 5: ligand types
        for line in fh:
            # empty lines
            if len(line.strip()) == 0:
                continue

            info = line.strip().split("\t")

            # no missing data allowed. The two chains must 
            # be different. An IG chain cannot be an Ag chain for 
            # itself 
            if info[1] == "NA" or info[2] == "NA" or\
               "NA" in info[4]  or "NA" in info[5] or \
               info[1] in info[4] or info[2] in info[4] or \
               info[1] == info[2]:
                continue

            # append a new complex to existing ones 
            # for this id
            if info[0].upper() in self.pairing_info :
                self.pairing_info[info[0].upper()].append([
                    info[1], # H chain
                    info[2], # L chain
                    self._string_to_list(info[4]), # Ag chains
                    self._string_to_list(info[5]) # Ag types
                ])
            # first complex for this id (note the [[...]])
            else:
                self.pairing_info[info[0].upper()] = [[
                    info[1], # H chain
                    info[2], # L chain
                    self._string_to_list(info[4]), # Ag chains
                    self._string_to_list(info[5]) # Ag types
                ]]

        if len(self.pairing_info) < 1:
            print "Chain_selector: No pairing info was retrieved (possibly to much missing data)"


    # When there are several Ag chain the Ag chain field is formatted 
    # as follows: 
    # A | B | C
    # and the Ag type field is formatted as follows:
    # protein | protein | protein 
    def _string_to_list(self, str):
        return str.strip().replace(' ','').split("|")


    def _dump(self):
        for key in self.pairing_info:
            print "%s: %s" % (key, self.pairing_info[key])
        print self.cur_pdb_id
        print self.active

#!/usr/bin/python3
from argparse import ArgumentParser
import os
import re
from collections import defaultdict
import pdb
from SBL import PALSE
from PALSE import *

class BSA_analyzer():
    def __init__(self, args):
        self.spec_file_bsa = args.specfile
        self.xml_bsa_file  = os.path.split(args.xmlfile)[1]
        self.idir          = os.path.split(args.xmlfile)[0]
        self.odir          = args.odir


    def read_spec_file(self):
        self.bsa_listed_resids = defaultdict(dict) # To record the BSA of the residues in the provided list in the specfile        
        # Parse the .txt specfile as described if the header
        with open(self.spec_file_bsa, 'r') as specfile:
            lines = specfile.readlines()
            try:
                assert len(lines) > 0
            except:
                print('Problem in the reading of the spec file')
                sys.exit()
            for line in lines:
                if not re.search("^#", line): # Comment
                    re_resids = re.compile("\[([\w, -._\(\)]+)\]")
                    rem = re_resids.search(line)
                    if rem:
                        resids_spec         = rem.group(1)
                        list_spec_residue   = re.findall("\((\s*\w+[\s\,\- ]+\w[\s\,\- ]+[\d]+\s*)\)", resids_spec) # [ 'intervor-partner-1, chain-id, resid', ...]
                        re_spec_one_residue = re.compile("\s*(\w+)[\s\,\- ]+(\w)[\s\,\- ]+([\d]+)\s*")
                        for spec_one_residue in list_spec_residue: # 'intervor-partner-1, chain-id, resid'
                            (intervor_partner, chain, resid)           = (re_spec_one_residue.search(spec_one_residue).group(1), re_spec_one_residue.search(spec_one_residue).group(2), int(re_spec_one_residue.search(spec_one_residue).group(3)))
                            try:
                                self.bsa_listed_resids[intervor_partner][chain][resid] = 'NA' 
                            except:
                                self.bsa_listed_resids[intervor_partner][chain] = {}
                                self.bsa_listed_resids[intervor_partner][chain][resid] = 'NA' 


    def read_xml(self):
        self.bsa_other_resids = defaultdict(dict) # To record the BSA of the other residues
        re_filename = re.compile("__f_[\w]+__p_[\w]+__P_([A-Z]+)__P_([A-Z]+)")
        rem = re_filename.search(self.xml_bsa_file)
        if rem:
            chains_intervor_partnerA, chains_intervor_partnerB = list(rem.group(1)), list(rem.group(2))
            try:
                assert len(chains_intervor_partnerA) > 0 and len(chains_intervor_partnerB) > 0
            except :
                print("Problem for reading the intervor output file containing the buried surface area for %s" % self.xml_bsa_file)
            
            # Initialize self.bsa_other_resids
            for chain in chains_intervor_partnerA :
                self.bsa_other_resids['A'][chain] = {}
            for chain in chains_intervor_partnerB :
                self.bsa_other_resids['B'][chain] = {}

            all_chains = chains_intervor_partnerA + chains_intervor_partnerB
            database = PALSE_xml_DB()
            database.load_from_directory(self.idir, self.xml_bsa_file)
            # particles/atoms with a non-zero buried surface area
            particles_bsa = database.get_all_elements_from_database("bsa_per_particle/item")[0]
            all_coloring_values = {}
            for chain in all_chains :
                # grab all resids with a non-zero bsa from the chain
                filtered_by_chain = database.filter_elements_by_data_values_equal_to(particles_bsa, "chain_identifier", chain)
                res_ids = database.get_all_data_values_from_elements(filtered_by_chain,"residue_sequence_number", int)
                res_ids_list = sorted(list(set(PALSE_DS_manipulator.convert_listoflists_to_list(res_ids))))
                total_bsa = 0
                for res_id in res_ids_list:
                    # For each of these resids, get the bsa of each of its atoms, and sum them
                    res_id_atoms = database.filter_elements_by_data_values_equal_to(filtered_by_chain, "residue_sequence_number", str(res_id))
                    bsa_per_atom = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements(res_id_atoms, "bsa", float))
                    intrvr_part  = PALSE_DS_manipulator.convert_listoflists_to_list(database.get_all_data_values_from_elements(res_id_atoms, "intervor_AB", str))[0] # All the atoms have the same intervor_AB field
                    bsa_resid = sum(bsa_per_atom)
                    try :
                        self.bsa_listed_resids[intrvr_part][chain][res_id] # If it was part of the input spec file
                        self.bsa_listed_resids[intrvr_part][chain][res_id] = bsa_resid
                    except:
                        if bsa_resid >= 0.001:
                            self.bsa_other_resids[intrvr_part][chain][res_id] = bsa_resid
                        


    def compute_stats(self):

        output = []
        for intervor_partner in self.bsa_listed_resids.keys():
            output.append('####################################################\n')
            output.append('BSA for the intervor_partner %s\n\n' % intervor_partner)
            bsa_per_intervor_partner = 0
            
            header_legend = ['First according to the provided list of residues :\n\n', 'Then for the other residues (we only display the residues with a BSA greater than 0.001 Å^2) :\n\n']
            for i, bsa_dic in enumerate([self.bsa_listed_resids, self.bsa_other_resids]):
                output.append(header_legend[i])
                for chain in bsa_dic[intervor_partner].keys():
                    to_order_bsa = [] # A list containing the different bsa values associated to their resid value [(resid, bsa), (), ...]
                    bsa_per_chain = 0
                    for resid in bsa_dic[intervor_partner][chain].keys():
                        try: # If the value is numerical
                            bsa_per_chain += bsa_dic[intervor_partner][chain][resid]
                            to_order_bsa.append((resid, bsa_dic[intervor_partner][chain][resid]))
                        except: # If the value isn't numerical == 'NA'
                            reformated_bsa_residue = bsa_dic[intervor_partner][chain][resid]
                            output.append("Chain %s Residue %s : bsa = %s Å^2\n"  %(chain, str(resid), reformated_bsa_residue))
                    to_order_bsa.sort(key=lambda x:-x[1]) # Sort by decreasing bsa
                    for resid, bsa in to_order_bsa:
                        reformated_bsa_residue = f'{bsa:.3f}'
                        output.append("Chain %s Residue %s : bsa = %s Å^2\n"  %(chain, str(resid), reformated_bsa_residue))
                    reformated_bsa_per_chain = f'{bsa_per_chain:.3f}'
                    output.append('\nCumulated bsa for intervor_partner %s - chain %s is %s Å^2' %(intervor_partner, chain, reformated_bsa_per_chain))
                    bsa_per_intervor_partner += bsa_per_chain
                reformated_bsa_per_intervor_partner = f'{bsa_per_intervor_partner:.3f}'
                output.append('\nCumulated bsa for intervor_partner %s is %s Å^2 \n\n' %(intervor_partner, reformated_bsa_per_intervor_partner))
                
                #output.append()
                
                #for chain in self.bsa_other_resids[intervor_partner].keys():
                    #to_order_bsa = [] # A list containing the different bsa values associated to their resid value [(resid, bsa), (), ...]
                    #bsa_per_chain = 0
                    #for resid in self.bsa_other_resids[intervor_partner][chain].keys():
                        #try:
                            #bsa_per_chain += self.bsa_other_resids[intervor_partner][chain][resid]
                            #to_order_bsa.append((resid, self.bsa_other_resids[intervor_partner][chain][resid]))
                        #except: # If the value isn't numerical
                            #reformated_bsa_residue = self.bsa_listed_resids[intervor_partner][chain][resid]
                            #output.append("Chain %s Residue %s : bsa = %s\n"  %(chain, str(resid), reformated_bsa_residue))
                    #to_order_bsa.sort(key=lambda x:-x[1]) # Sort by decreasing bsa
                    #for resid, bsa in to_order_bsa:
                        #reformated_bsa_residue = f'{bsa:.3f}'
                        #output.append("Chain %s Residue %s : bsa = %s\n"  %(chain, str(resid), reformated_bsa_residue))
                        #reformated_bsa_residue = f'{self.bsa_other_resids[intervor_partner][chain][resid]:.3f}'
                        #output.append("Chain %s Residue %s : bsa = %s Å^2 \n"  %(chain, str(resid), reformated_bsa_residue))
                    #reformated_bsa_per_chain = f'{bsa_per_chain:.3f}'
                    #output.append('\nThe bsa for intervor_partner %s - chain %s is %s Å^2 (with respect to the provided residue ids)' %(intervor_partner, chain, reformated_bsa_per_chain))
                    #bsa_per_intervor_partner += bsa_per_chain
                
            reformated_bsa_per_intervor_partner = f'{bsa_per_intervor_partner:.3f}'
            output.append('\nThe bsa for intervor_partner %s is %s Å^2 (with respect to the provided residue ids)\n\n' %(intervor_partner, reformated_bsa_per_intervor_partner))
        output = "".join(output)
        if self.odir:
            with open("%s/%s-analysis.txt" %(self.odir, self.xml_bsa_file.split('.xml')[0]),'w') as ofile:
                print(output, file=ofile)
        else:
            print(output)
                #print('\n The bsa for intervor_partner %s is %s' %(intervor_partner, str(bsa_per_intervor_partner)), file=ofile)

    def run(self):
        self.read_spec_file()
        self.read_xml()
        self.compute_stats()

print('Running sbl-misa-bsa.py')
parser = ArgumentParser()
#parser.add_argument('-idir', default='.', help="Where to look for the buried_surface_area.xml file. Default is . ")
parser.add_argument('-odir', help="Path to the output directory. If not provided, the output will be displayed in the command line")
parser.add_argument('-xmlfile', default='', help='Name of the buried_surface_area.xml file.')
parser.add_argument('-specfile', default='', help='Specification file listing triple [(A/B, chainid, resid),...].')

args = parser.parse_args()
analyzer = BSA_analyzer(args)
analyzer.run()
print('\nDone')

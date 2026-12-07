#!/usr/bin/env python3
import pickle
import re
import os
from collections import defaultdict
from argparse import ArgumentParser
import pandas as pd
pd.options.display.float_format = '{:,.2f}'.format
import pdb
import sys

def residue_id_from_string(resid):
    rem = re.search(r"^(\d+)([a-zA-Z]?)$", resid)
    if not rem:
        raise ValueError("Cannot parse residue id: %s" % resid)
    return (' ', int(rem.group(1)), rem.group(2) if rem.group(2) else ' ')

def residue_sort_key(resid):
    if isinstance(resid, tuple) and len(resid) >= 3:
        return (resid[1], resid[2])
    return (resid, ' ')


##                            Compare the interfaces of two chains.,
##                            The interfaces might be either computing using the Voronoi Model or directly specified by the user.
class Interface_comparator():

    # Initialization and reading of the specification file
    ## \name Constructions
    ## @{

    ## Default constructor
    def __init__(self, args):
        self.spec_file = args.specfile
        self.odir      = args.odir

    ## @}
    ## \name Load Files
    ## @{

    ## Read the spec file and infer if the interface was specified by the user or computed using the Voronoi Model
    def read_spec_file(self):
        self.chain_data = defaultdict(dict) # self.chain_data[i] = {'pdbid':..., 'chain':..., 'path_to_MISA_dir':..., 'bsa':{interface_resid : bsa}, 'interface':set([47, ...])} with i in {1,2}
        print('Reading spec file')
        with open(self.spec_file, 'r') as specfile:
            lines = specfile.readlines()
            try:
                assert len(lines) > 0
            except:
                print('Problem in the reading of the spec file')
                sys.exit()
            chain_index = 0 # as we compare two chains, either 0 or 1
            for line in lines:
                if not re.search("^#", line): # Comment
                    three_tuples = re.findall(r"\((\s*[\w\-\_\.\/\~]+[\s\, ]+[\w\-\_]+[\s\, ]+[\w\-\_]+\s*)\)", line)
                    if len(three_tuples) > 0: # Test if the line corresponds to the specification of a .pbd file for which the MISA was computed
                        #print('Specification for a MISA file found :', three_tuples)
                        re_three_tuple    = re.compile(r"\s*([\w\-\_\.\/\~]+)[\s\, ]+([\w\-\_]+)[\s\, ]+([\w\-\_]+)\s*")
                        for i,three_tuple in enumerate(three_tuples):
                            (path_to_MISA_dir, pdbid, chain) = (re_three_tuple.search(three_tuple).group(1), re_three_tuple.search(three_tuple).group(2), re_three_tuple.search(three_tuple).group(3))
                            self.chain_data[chain_index]['data_type']           = 'misa'
                            self.chain_data[chain_index]['path_to_MISA_dir']    =  path_to_MISA_dir
                            self.chain_data[chain_index]['chain_name']          =  "%s-%s" % (pdbid, chain)
                            chain_index                                         += 1
                    else: # Specification for a .txt file containing list of resids (see the example spec-file in the demo jupyter-notebook
                        re_path_to_file = re.compile(r"\(([\w\-\_\.\/\~]+)\)")
                        if re_path_to_file.search(line):
                            interface_file = re_path_to_file.search(line).group(1)
                            self.chain_data[chain_index]['data_type']           = 'resids'
                            chain_name, interface, residues_names               = self.read_interface_file(interface_file)
                            self.chain_data[chain_index]['chain_name']          = chain_name
                            self.chain_data[chain_index]['interface']           = interface
                            self.chain_data[chain_index]['residues_names']     = residues_names
                            chain_index                                         += 1
                        else:
                            print('Line containing : \n %s \n was not understood by the parser' % line)
            #print('Specifications found :', self.chain_data)


    ## Extract the data if the user provides a list of residues according to the formatting described in the User Manual
    def read_interface_file(self, interface_file):
        print('Reading interface file')
        residues_names = {}
        interface       = []
        with open(interface_file, 'r') as ifile:
            lines = ifile.readlines()
            try:
                assert len(lines) > 0
            except:
                print('Problem in the reading of the spec file')
                sys.exit()
            for i,line in enumerate(lines):
                if i == 0:
                    chain_name = line.split('\n')[0]
                else:
                    if not re.search("^#", line): # Comment
                        re_interface = re.compile(r'([a-zA-Z])(\d+[a-zA-Z]?)')
                        re_interface_match = re_interface.search(line)
                        if re_interface_match:
                            resid = residue_id_from_string(re_interface_match.group(2))
                            interface.append(resid)
                            residues_names[resid] = re_interface_match.group(1)

        return chain_name, set(interface), residues_names


    ## Read machine data from .pkl files, or from legacy pickled .txt files
    def read_pickle_raw_data(self, path_to_MISA_dir, chain_name, data_name):
        pkl_path = os.path.join(path_to_MISA_dir, "%s-%s.pkl" %(chain_name, data_name))
        if os.path.exists(pkl_path):
            with open(pkl_path, 'rb') as data_file:
                return pickle.load(data_file)

        txt_path = os.path.join(path_to_MISA_dir, "%s-%s.txt" %(chain_name, data_name))
        with open(txt_path, 'rb') as data_file:
            try:
                return pickle.load(data_file)
            except (pickle.UnpicklingError, EOFError, ValueError):
                return None


    ## Read a human-readable BSA file
    def read_bsa_file(self, bsa_file):
        bsa = {}
        with open(bsa_file, 'r') as input_file:
            for i,line in enumerate(input_file):
                if i == 0 or re.search("^#", line) or not line.strip():
                    continue
                fields = line.split()
                if len(fields) >= 2:
                    value = fields[1]
                    try:
                        value = float(value)
                    except ValueError:
                        pass
                    bsa[residue_id_from_string(fields[0])] = value
        return bsa

    ## @}
    ## \name Basic Statistics
    ## @{

    ## Extract the data if the user provided the specification of a chain for which the MISA has been computed
    def extract_chain_data(self):
        for i in [0, 1]:
            if self.chain_data[i]['data_type'] == 'misa':
                # Extract the interface residues
                interface = self.read_pickle_raw_data(self.chain_data[i]['path_to_MISA_dir'], self.chain_data[i]['chain_name'], 'interface')
                if interface == None:
                    interface_file = os.path.join(self.chain_data[i]['path_to_MISA_dir'], "%s-interface.txt" %(self.chain_data[i]['chain_name']))
                    _, interface, _ = self.read_interface_file(interface_file)
                self.chain_data[i]['interface'] = set(interface)
                # Extract the interface names
                residues_names = self.read_pickle_raw_data(self.chain_data[i]['path_to_MISA_dir'], self.chain_data[i]['chain_name'], 'residues-names')
                if residues_names == None:
                    residues_names_file = os.path.join(self.chain_data[i]['path_to_MISA_dir'], "%s-residues-names.txt" %(self.chain_data[i]['chain_name']))
                    _, _, residues_names = self.read_interface_file(residues_names_file)
                self.chain_data[i]['residues_names'] = residues_names
                # Extract the bsa residues
                bsa = self.read_pickle_raw_data(self.chain_data[i]['path_to_MISA_dir'], self.chain_data[i]['chain_name'], 'bsa')
                if bsa == None:
                    bsa_file = os.path.join(self.chain_data[i]['path_to_MISA_dir'], "%s-bsa.txt" %(self.chain_data[i]['chain_name']))
                    bsa = self.read_bsa_file(bsa_file)
                self.chain_data[i]['bsa'] = bsa


    ## Compare the number of shared versus exclusive residues as well as the corresponding BSA
    def compute_stats(self):
        print('Comparing interfaces')
        resid_exclusive_chain0 = self.chain_data[0]['interface'] - self.chain_data[1]['interface']
        resid_exclusive_chain1 = self.chain_data[1]['interface'] - self.chain_data[0]['interface']
        shared_resids          = self.chain_data[0]['interface'].intersection(self.chain_data[1]['interface'])
        all_resids             = self.chain_data[0]['interface'].union(self.chain_data[1]['interface'])

        compared_bsa           = {}
        for resid in all_resids:
            compared_bsa[resid] = ['NA','NA']
            for i in range(2):
                try: # if resid exists in chain_data[0]['bsa']
                    compared_bsa[resid][i] = self.chain_data[i]['bsa'][resid]
                    if compared_bsa[resid][i] == 'N': # N stands for missing data in MISA
                        compared_bsa[resid][i] = 'NA'
                except:
                    pass
        # Convert it to a Dataframe for nice output
        df_bsa = pd.DataFrame.from_dict(compared_bsa, orient='index', columns=['BSA-%s' % self.chain_data[0]['chain_name'], 'BSA-%s' % self.chain_data[1]['chain_name']])

        compared_resnames      = {}
        for resid in all_resids:
            compared_resnames[resid] = ['NA','NA']
            for i in range(2):
                try: # if resid exists in chain_data[0]['bsa']
                    compared_resnames[resid][i] = self.chain_data[i]['residues_names'][resid]
                except:
                    pass
        # Convert it to a Dataframe for nice output
        df_resnames = pd.DataFrame.from_dict(compared_resnames, orient='index', columns=['Names-%s' % self.chain_data[0]['chain_name'], 'Names-%s' % self.chain_data[1]['chain_name']])

        df_bsa_resnames = pd.concat([df_bsa, df_resnames], axis=1)

        # Now we filter by exclusives / shared resids
        df_bsa_resnames0       = df_bsa_resnames.loc[sorted(resid_exclusive_chain0, key=residue_sort_key), :].filter(like=self.chain_data[0]['chain_name'], axis=1).sort_index()
        df_bsa_resnames1       = df_bsa_resnames.loc[sorted(resid_exclusive_chain1, key=residue_sort_key), :].filter(like=self.chain_data[1]['chain_name'], axis=1).sort_index()
        df_bsa_resnames_shared = df_bsa_resnames.loc[sorted(shared_resids, key=residue_sort_key), :].sort_index()

        with open(os.path.join(self.odir,"comparison-interface-%s-with-%s.txt" %(self.chain_data[0]['chain_name'], self.chain_data[1]['chain_name'])), 'w') as output_file:
            output_file.write('Comparison of the Buried Surface Area (BSA) and of the nature of the residues for the interface residues.\n(Missing data are denoted by "NA") \n\n')
            output_file.write('%s exclusive residues at the interface of chain %s : \n' % ( str(len(resid_exclusive_chain0)), self.chain_data[0]['chain_name']))
            output_file.write(df_bsa_resnames0.to_string())
            output_file.write('\n\n')
            output_file.write('%s exclusive residues at the interface of chain %s : \n' % ( str(len(resid_exclusive_chain1)), self.chain_data[1]['chain_name']))
            output_file.write(df_bsa_resnames1.to_string())
            output_file.write('\n\n')
            output_file.write('%s shared residues : \n' % str(len(shared_resids)),)
            output_file.write(df_bsa_resnames_shared.to_string())

        print('created %s' % os.path.join(self.odir,"comparison-interface-%s-with-%s.txt" %(self.chain_data[0]['chain_name'], self.chain_data[1]['chain_name'])))


    ## Handle the call to the other sub functions
    def run(self):
        self.read_spec_file()
        self.extract_chain_data()
        self.compute_stats()

    ## @}

# Pick the different consensus interface
# Pick the BSA

print('Running sbl-misa-diff.py')
parser = ArgumentParser()
parser.add_argument('-specfile', help='Specification file containing two four-tuples : (path_to_MISA_dir1, pdbid1, chainid1)')
parser.add_argument('-odir', default='.', help='Where to create the output file')
args = parser.parse_args()
comparator = Interface_comparator(args)
comparator.run()
print('Done')

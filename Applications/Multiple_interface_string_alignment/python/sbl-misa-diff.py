#!/usr/bin/python3
import pickle
import re
import os
from collections import defaultdict
from argparse import ArgumentParser
import pandas as pd
import pdb

class Interface_comparator():
    def __init__(self, args):
        self.spec_file = args.specfile
        self.odir      = args.odir
        
        
        
    def read_spec_file(self):
        self.chain_data = defaultdict(dict) # self.chain_data[i] = {'pdbid':..., 'chain':..., 'MISA_id':..., 'path_to_MISA_dir':..., 'bsa':{interface_resid : bsa}, 'interface':set([47, ...])} with i in {1,2}
        with open(self.spec_file, 'r') as specfile:
            lines = specfile.readlines()
            try:
                assert len(lines) > 0
            except:
                print('Problem in the reading of the spec file')
                sys.exit()
            for line in lines:
                if not re.search("^#", line): # Comment
                    list_four_tuples = re.findall("\((\s*[\w\-\_\.\/\~]+[\s\, ]+[\w\-\_]+[\s\, ]+[\w\-\_]+[\s\, ]+[\w\-\_]+\s*)\)", line)
                    print('Reading the specfile and found :', list_four_tuples)
                    re_four_tuple    = re.compile("\s*([\w\-\_\.\/\~]+)[\s\, ]+([\w\-\_]+)[\s\, ]+([\w\-\_]+)[\s\, ]+([\w\-\_]+)\s*")
                    for i,four_tuple in enumerate(list_four_tuples):
                        (path_to_MISA_dir, MISA_id, pdbid, chain) = (re_four_tuple.search(four_tuple).group(1), re_four_tuple.search(four_tuple).group(2), re_four_tuple.search(four_tuple).group(3), re_four_tuple.search(four_tuple).group(4))
                        self.chain_data[i]['path_to_MISA_dir']    = path_to_MISA_dir
                        self.chain_data[i]['pdbid']               = pdbid
                        self.chain_data[i]['chain']               = chain
                        self.chain_data[i]['MISA_id']             = MISA_id
            print('Specifications found :', self.chain_data)
                        
                        
    def extract_chain_data(self):
        for i in [0, 1]:
            # Extract the interface residues
            with open(os.path.join(self.chain_data[i]['path_to_MISA_dir'], "%s-%s-%s-interface.txt" %(self.chain_data[i]['MISA_id'], self.chain_data[i]['pdbid'], self.chain_data[i]['chain'])), 'rb') as interface_file:
                interface = pickle.loads(interface_file.read()) # a list of resids : [417, 456,...]
                print('interface for chain %s' % str(i), interface)
                self.chain_data[i]['interface'] = set(interface)
            # Extract the bsa residues
            with open(os.path.join(self.chain_data[i]['path_to_MISA_dir'], "%s-%s-%s-bsa.txt" %(self.chain_data[i]['MISA_id'], self.chain_data[i]['pdbid'], self.chain_data[i]['chain'])), 'rb') as bsa_file:
                bsa = pickle.loads(bsa_file.read()) # a dic : {resid: bsa_value}
                print('bsa for chain %s' % str(i), bsa)
                self.chain_data[i]['bsa'] = bsa
            

    def compute_stats(self):
        resid_exclusive_chain0 = self.chain_data[0]['interface'] - self.chain_data[1]['interface']
        resid_exclusive_chain1 = self.chain_data[1]['interface'] - self.chain_data[0]['interface']
        shared_resids          = self.chain_data[0]['interface'].intersection(self.chain_data[1]['interface'])
        compared_bsa           = {}
        all_resids             = self.chain_data[0]['interface'].union(self.chain_data[1]['interface'])
        for resid in all_resids:
            compared_bsa[resid] = ['N','N']
            for i in range(2):
                try: # if resid exists in chain_data[0]['bsa']
                    compared_bsa[resid][i] = self.chain_data[i]['bsa'][resid]
                except:
                    pass
        # Convert it to a Dataframe for nice output
        df_bsa = pd.DataFrame.from_dict(compared_bsa, orient='index', columns=['%s-%s' %(self.chain_data[0]['pdbid'], self.chain_data[0]['chain']), '%s-%s' %(self.chain_data[1]['pdbid'], self.chain_data[1]['chain'])])
        
        with open(os.path.join(self.odir,"comparison-interface-%s-%s-with-%s-%s.txt" %(self.chain_data[0]['pdbid'], self.chain_data[0]['chain'], self.chain_data[1]['pdbid'], self.chain_data[1]['chain'])), 'w') as output_file:
            output_file.write('Set of exclusive residues at the interface of chain %s-%s : \n' % ( self.chain_data[0]['pdbid'], self.chain_data[0]['chain']))
            print(resid_exclusive_chain0, file=output_file)
            output_file.write('\n\n')
            output_file.write('Set of exclusive residues at the interface of chain %s-%s : \n' % ( self.chain_data[1]['pdbid'], self.chain_data[1]['chain']))
            print(resid_exclusive_chain1, file=output_file)
            output_file.write('\n\n')
            output_file.write('Set of shared residues : \n')
            print(shared_resids, file=output_file)
            output_file.write('\n\n')
            output_file.write(df_bsa.to_string())
        
        print('created %s' % os.path.join(self.odir,"comparison-interface-%s-%s-with-%s-%s.txt" %(self.chain_data[0]['pdbid'], self.chain_data[0]['chain'], self.chain_data[1]['pdbid'], self.chain_data[1]['chain'])))
    
    def run(self):
        self.read_spec_file()
        self.extract_chain_data()
        self.compute_stats()
        
# Pick the different consensus interface
# Pick the BSA

parser = ArgumentParser()
parser.add_argument('-specfile', help='Specification file containing two four-tuples : (path_to_MISA_dir1, MISA_id1, pdbid1, chainid1)')
parser.add_argument('-odir', default='.', help='Where to create the output file')
args = parser.parse_args()
comparator = Interface_comparator(args)
comparator.run()

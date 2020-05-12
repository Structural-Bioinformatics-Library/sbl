import os
import re
import shutil
from collections import defaultdict
import pdb


def parse_txt(ifile):
        file_specs = defaultdict(list) # A dictionnary : file_specs[(pdbfile, bound_status)] = [(partner_id1, chain_id1, chain_name1, tag1), (partner_id2, chain_id2, chain_name2, tag2)... ], with bound_status in {'b','u'}, according to the number of different partners ('b' for 'bound', 'u' for 'unbound')
        chain_by_partners = defaultdict(list) # chain_by_partners[pdbfile] = [{A: 'CD', 'B' : 'E'},{A: 'FG', 'B' : 'H'}...] (to handle cases when the same pdbid.pdb contains several pdb_complexes)
        # Parse the .txt ifile as described if the header
        with open(ifile, 'r') as ifile:
            lines = ifile.readlines()
            for line in lines:
                pdbfile = re.findall("^[\w\/\.\-]+", line)[0] # ../data/pdb-data/6lzg.pdb
                list_tuples = re.findall("\(\s*([\w\s,\-]+)\s*\)", line)
                new_pdb_complex = defaultdict(list)
                for i,tple_str in enumerate(list_tuples):
                    splitted_tuple = tple_str.split(', ') # [partner_id, chain_id, chain_name, tag]
                    new_pdb_complex[splitted_tuple[0]].append(splitted_tuple[2])
                
                bound_status = 'u' # Default is unbound
                if len(new_pdb_complex.keys()) == 2: # bound
                    bound_status = 'b'
                
                for i,tple_str in enumerate(list_tuples):
                    splitted_tuple = tple_str.split(', ') # [partner_id, chain_id, chain_name, tag]
                    file_specs[(pdbfile,bound_status)].append(tuple(splitted_tuple))
                
                for key,val in new_pdb_complex.items():
                    new_pdb_complex[key] = "".join(val)
                if bound_status == 'b':
                    chain_by_partners[pdbfile].append(new_pdb_complex)
        return file_specs, chain_by_partners


def compute_intervor(vir, file_specs, chain_by_partners):
    odir = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s' % vir
    if not os.path.exists(odir):
        cmd = "mkdir %s" % odir
        os.system(cmd) 
    bound_files   = [pdbfile for (pdbfile,bound_status) in file_specs.keys() if bound_status == 'b']
    for pdbfile in bound_files:
        for pdb_complex in chain_by_partners[pdbfile]:
            partners = list(pdb_complex.keys())
            call_intervor(pdbfile, pdb_complex[partners[0]], pdb_complex[partners[1]], odir)
    #pdb.set_trace()
            

def call_intervor(pdbfile, chain_partner_A, chain_partner_B, odir):
    exe = shutil.which('sbl-intervor-ABW-atomic.exe')
    cmd = "%s -f %s -P %s -P %s --output-prefix --directory %s" % (exe, pdbfile, chain_partner_A, chain_partner_B, odir)
    print(cmd)
    os.system(cmd)

    
def create_string_representation(vir):
    exe   = 'python ./sbl-intervor-ABW-atomic-interface-string-comparator.py'
    odir  = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s' % vir
    ifile = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s/ifile.txt' % vir
    idir  = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s' % vir
    pdir  = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s' % vir
    rdir  = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s/lRMSD' % vir
    cmd   = '%s -odir %s -ifile %s -idir %s -pdir %s -rdir %s' % (exe, odir, ifile, idir, pdir, rdir)
    print(cmd)
    os.system(cmd)


def main():
    for vir in ['SARS-CoV-1','HCoV-NL63','SARS-CoV-2']:
    #for vir in ['SARS-CoV-1']:
        ifile = '../data/struct-domain-conservation/s1/interface/interface-comparison-%s/ifile.txt' % vir
        file_specs, chain_by_partners = parse_txt(ifile)
        compute_intervor(vir,file_specs,chain_by_partners)
        create_string_representation(vir)

main()


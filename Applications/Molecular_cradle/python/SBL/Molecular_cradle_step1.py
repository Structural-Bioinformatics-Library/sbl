#!/usr/bin/python

#####################################MODULES####################################
import re  #regular expressions
import sys #misc system
import os
import pandas as pd
import shutil #python 3
#import distutils.spawn #python 2
from os.path import expanduser # Accessing environment variable

# Parameters for step 1
#i################################################################################

class Cradle_step1_options(object):

    #def __init__(self, idir, edir, csv_file_info, exe_type):
    def __init__(self, idir, csv_file_info, exe_type):        
        self.m_idir = idir
        #self.m_edir = edir
        self.m_csv_file_info = csv_file_info
        #self.m_exe = shutil.which("sbl-structural-motifs-chains-apurva.exe")
        self.m_exe_type = exe_type


        #(options, args) = self.parser.parse_args()


# Step 1
#i################################################################################
class Cradle_step1:

    def __init__(self, cradle_step1_options):
        self.m_options = cradle_step1_options


        # my home dir
        self.homedir = os.path.expanduser('~')

        # map for spec files
        self.spec_per_RND = {}

        # list domains
        self.domains = []

        # regular expression domains
        self.re_domains = re.compile('(\w+)(/)(\w+)(_)(\w+)(_)(\w+)(_)(\w+)(.spec)')

        # we want to retreive just the pdb id from the path
        self.re_pdb_info = re.compile("(/)(\w\w\w\w)(.pdb)")

    # recupere les noms des fichiers spec par RND, les stock dans un dictionnaire (self.spec_per_RND) et recupere les noms des domaines etudies dans le nom des fichiers spec.
    def get_spect_files(self): #TODO maybe add something to controle case of protein name? such as upper()/lower() every time protein name is needed
        #c = Cradle_step1_options()
        #print(dir(c))
        #print(c.parser.idir)
        #sys.exit()
        ls_cmd = 'find %s -type f -name "*.spec"' % self.m_options.m_idir # self.m_idir #self.options.idir
        spec_files = os.popen(ls_cmd).readlines()
        for spec_file in spec_files:
            rem = self.re_domains.search(spec_file)
            if rem:
                domain = rem.group(5) + rem.group(6) + rem.group(7)
                protein_name = rem.group(3).upper()
                if domain not in self.domains:
                    self.domains.append(domain)
                if protein_name not in self.spec_per_RND:
                    chains_in_spec = {rem.group(9): [spec_file[:-1]]}
                    self.spec_per_RND[protein_name]= chains_in_spec
                elif rem.group(9) not in self.spec_per_RND[protein_name]:
                    self.spec_per_RND[protein_name][rem.group(9)] = [spec_file[:-1]]
                else:
                    self.spec_per_RND[protein_name][rem.group(9)].append(spec_file[:-1])
            else:
                sys.exit('Specification file name not correct (%s)' % spec_file)

    def get_labels_spec_for_chain(self, RND, chain, domain):
        for spec_filename in self.spec_per_RND[RND.upper()][chain]:
            rem =  self.re_domains.search(spec_filename)
            if rem:
                domain_value = rem.group(5) + rem.group(6) + rem.group(7)
                if domain_value == domain: # to find the right file
                    spec_to_use = spec_filename
                    break
        return spec_to_use

    def get_pdbid(self, pdb):
        re_name = self.re_pdb_info.search(pdb)
        pdbname = re_name.group(2)
        df = pd.read_csv(self.m_options.m_csv_file_info, sep =';') # /!\ doesn't work if wrong seperator or if there are ' '
        index = df.loc[df['pdb'] == pdbname].index.item() #TODO ajouter un check pour au cas ou le pdb n'est pas dans le tableau
        RNDname = df.loc[df['pdb'] == pdbname, 'protein'].iloc[0].upper()
        chains = df.loc[df['pdb'] == pdbname, 'chains'].iloc[0]
        return pdbname, RNDname, chains


    def load_pdb_files(self, idir):
        #print(self.m_options.m_idir)
        #sys.exit()
        if not os.path.exists(self.m_options.m_idir):
            sys.exit ( "Directory does not exist" )
        ls_cmd = 'find %s -type f -name "*.pdb"' % self.m_options.m_idir
        files = os.popen(ls_cmd).readlines()
        return files

    # correct the output of single comparisons
    def correct_out(self, filename, output_name, chain_f, chain_g, pdbname_f, pdbname_g):
        filin = open(filename, 'r')
        f = filin.readlines()
        for line in f:
            re_rmsd = re.compile("(Compared two chains returned weighted lRMSD: )(\w+.\w+)")
            rem = re_rmsd.search(str(line))
            if rem:
                rmsd_value = "{:.3f}".format(float(rem.group(2))) # get the rmsd value and in the proper format
        file_chain_f = pdbname_f + '_' + chain_f
        file_chain_g = pdbname_g + '_' + chain_g
        output = ['\t%s\n' % file_chain_f, '%s\t%s\n'%(file_chain_g, rmsd_value)] #prepare file content as should be written
        #remove temporary output (test.log) and correct original output
        for filename_folder in os.listdir(os.getcwd()):
            if output_name in filename_folder:
                filout = open(filename, 'w')
                for line in output:
                    filout.write(line)
                filout.close()
                os.rename(filename, filename_folder)
                break

    # prepare the command line to compare the chains of f and g in chain configs  ccABE_f and ccABE_g
    def prep_run_cmd_for_two_chains(self, f, g, spec_f, spec_g, chain_f, chain_g, pdbname_f, pdbname_g, RND_type):
        # we create the command line for sbl-lrmsd-flexible-proteins.exe
        output_name = "-o%s_%s_vs_%s_%s" % (pdbname_f, chain_f, pdbname_g, chain_g,)
        # executable
        if RND_type == 'same':
            #exe_sbl = "%s/sbl-rmsd-flexible-conformations.exe" % self.m_options.m_edir
        #else:
            #exe_sbl = "%s/sbl-rmsd-flexible-proteins-%s.exe" % (self.m_options.m_edir, self._m_options.m_exe_type)
#            exe_sbl = distutils.spawn.find_executable("sbl-structural-motifs-chains-conformations.exe") #python2
            exe_sbl = shutil.which("sbl-structural-motifs-chains-conformations.exe") #python3
            if not exe_sbl:
                sys.exit("Exe not found")
#            #exe_sbl = "%s/sbl-rmsd-flexible-conformations.exe" % self.options.edir
        else:
#            exe_sbl = distutils.spawn.find_executable("sbl-rmsd-flexible-proteins-%s.exe" % (self.options.edir, self.options.exe)) #python2
            exe_sbl = shutil.which("sbl-rmsd-flexible-proteins-%s.exe" % self.m_options.m_exe_type) #python3
            if not exe_sbl:
                sys.exit("Exe not found")
        if len(chain_f) == 1 and len(chain_g) == 1: #output generated from comparing one chain to one chain is different, we want to avoid that
            cmd_arg = [exe_sbl, '--pdb-file', f, '--domain-labels', spec_f, '--chains', chain_f, '--pdb-file', g, '--domain-labels', spec_g, '--chains', chain_g, '--allow-incomplete-chains', '-p', '3', output_name, '> test.log']
            cmd = ' '.join(cmd_arg)
            os.system(cmd)
            print(cmd)
            self.correct_out('test.log', output_name[2:], chain_f, chain_g, pdbname_f, pdbname_g)

        else:
            cmd_arg = [exe_sbl, '--pdb-file', f, '--domain-labels', spec_f, '--chains', chain_f, '--pdb-file', g, '--domain-labels', spec_g, '--chains', chain_g, '--allow-incomplete-chains', '-p', '3', output_name]
            cmd = ' '.join(cmd_arg)
            os.system(cmd)
            print(cmd)

    def process(self):
        initial_path = os.getcwd()
        files = self.load_pdb_files(self.m_options.m_idir)
        files.sort()
        z = 0
        # Iteration over specfile/domain
        while z < len(self.domains):
            print(self.domains[z])
            newpath = '%s' % self.domains[z]
            if not os.path.exists(newpath):
                os.makedirs(newpath)
            else:
                print('This folder already exist.')
                sys.exit()
            os.chdir(newpath)

            for i in range(0, len(files)): #TODO paralleliser
                f = files[i][:-1] # [:-1] in order to remove '\n'
                pdbname_f = self.get_pdbid(f)[0]
                RNDname_f = self.get_pdbid(f)[1]
                chains_f = self.get_pdbid(f)[2]
                spec_f = self.get_labels_spec_for_chain(RNDname_f, chains_f, self.domains[z])
                for j in range(i, len(files)):
                    g = files[j][:-1] # [:-1] in order to remove '\n'
                    pdbname_g = self.get_pdbid(g)[0]
                    RNDname_g = self.get_pdbid(g)[1]
                    chains_g = self.get_pdbid(g)[2]
                    if RNDname_f == RNDname_g:
                        RND_type = 'same'
                    else:
                        RND_type = 'different'
                    spec_g = self.get_labels_spec_for_chain(RNDname_g, chains_g, self.domains[z])
                    cmd_cc = self.prep_run_cmd_for_two_chains(f, g, spec_f, spec_g, chains_f, chains_g, pdbname_f, pdbname_g, RND_type)

            os.chdir(initial_path)
            z = z + 1


    def run(self):
        print('Identifying specfile...')
        self.get_spect_files()
        print('Specfile identification complete.')
        self.process()

# python3 ./sbl-cradle-step1.py  -d ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data -x kpax -c ~/projects/proj-soft/sbl/Applications/Molecular_cradle/demos/data/input.csv

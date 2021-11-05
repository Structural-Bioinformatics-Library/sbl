#!/usr/bin/env python3

import re  #regular expressions 
import sys #misc system
import os
import shutil
from optparse import OptionParser
import pdb
import numpy
import SBL
import parmed as pmd
import simtk.openmm as mm
import simtk.openmm.app as app
from parmed.amber import AmberParm
from parmed.charmm import CharmmParameterSet, CharmmPsfFile


class Energy_computer_amber:

    def __init__(self, fname_leap):

        self.fname_leap = fname_leap
        
        self.cmd_fname = "cmds.txt"
        self.top_fname = "x.top"
        self.crd_fname = "x.crd"
        self.out_log   = "out.log"
        self.err_log   = "err.log"

        self.sbl_exe = os.path.join(SBL.get_env_or_die("SBL_DIR"), "Core/Molecular_potential_energy/examples/Molecular_potential_energy/build/example_molecular_potential_energy_amber.exe")
        self.amber_xml_exe = "processAmberForceField.py"
        self.amber_xml = "amber.xml"
        self.pdb_txt = "pdb.txt"
        self.sbl_out = "sbl.txt"
        
        self.compare_mode = None
        self.re_params = None

        self.epsilon = 0.000000001
        
    def __write_leap_commands__(self, fname_pdb):
        
        fp = open(self.cmd_fname, "w")
        fp.write("x = loadpdb %s\n" % fname_pdb)
        fp.write("saveamberparm x %s %s\n" % (self.top_fname, self.crd_fname))
        fp.write("quit\n")
        fp.close()

    def __run_leap__(self):
        
        cmd = "tleap -s -f %s -f %s > %s 2> %s" % (self.fname_leap, self.cmd_fname, self.out_log, self.err_log)
        os.system(cmd)

    def __set_compare_mode__(self, compare_mode):

        self.compare_mode = compare_mode
        if compare_mode == "bond":
            self.re_params = re.compile(r'^\s*(\w+\*?)\s*\-(\w+\*?)\s+(\-?\d+\.\d*)\s+(\d+\.\d*)\s+(.*)$')
        elif compare_mode == "angle":
            self.re_params = re.compile(r'^\s*(\w+\*?)\s*\-\s*(\w+\*?)\s*\-(\w+\*?)\s+(\-?\d+\.\d*)\s+(\d+\.\d*)\s+(.*)$')
        elif compare_mode == "proper":
            self.re_params = re.compile(r'^\s*(\w+\*?)\s*\-\s*(\w+\*?)\s*\-\s*(\w+\*?)\s*\-(\w+\*?)\s+(\d+)\s+(\-?\d+\.\d*)\s+(\d+\.\d*)\s+(\-?\d+\.\d*)\s+(.*)$')
        elif compare_mode == "lj":
            self.re_params = re.compile(r'^\s*(\w+)\s+(\-?\d+\.\d*)\s+(\-?\d+\.\d*)\s+(.*)$')

        return None

    def __is_param__(self, line):

        return self.re_params.search(line) != None

    def __get_comments__(self, line):
        
        rem_params = self.re_params.search(line)
        if rem_params:
            if self.compare_mode == "bond":
                return rem_params.group(5)
            elif self.compare_mode == "angle":
                return rem_params.group(6)
            elif self.compare_mode == "proper":
                return rem_params.group(9)
            elif self.compare_mode == "lj":
                return rem_params.group(4)

        return None

    def __get_zero_param_line__(self, atoms, comments):

        if len(atoms) == 1:
            return "%s  0.000    0.0000   %s\n" % (atoms[0], comments)
        elif len(atoms) == 2:
            return "%s-%s  0.000    0.0000      %s\n" % (atoms[0], atoms[1], comments)
        elif len(atoms) == 3:
            return "%s-%s-%s     0.0        0.00    %s\n" % (atoms[0], atoms[1], atoms[2], comments)
        elif len(atoms) == 4:
            return "%s-%s-%s-%s    1    0.00          0.0            1.        %s\n" % (atoms[0], atoms[1], atoms[2], atoms[3], comments)
        else:
            return ""
        
    def __get_atom_names__(self, line):
        
        rem_params = self.re_params.search(line)
        if rem_params:
            a1 = rem_params.group(1)
            if len(a1) == 1:
                a1+= " "
            if self.compare_mode == "lj":
                return [a1]
            a2 = rem_params.group(2)
            if len(a2) == 1:
                a2+= " "
            if self.compare_mode == "bond":
                return (a1, a2)
            a3 = rem_params.group(3)
            if len(a3) == 1:
                a3+= " "
            if self.compare_mode == "angle":
                return (a1, a2, a3)
            a4 = rem_params.group(4)
            if len(a4) == 1:
                a4+= " "
            return (a1, a2, a3, a4)
        else:
            return None
            
        
    def __make_amber_xml__(self):

        amber_home = SBL.get_env_or_die("AMBERHOME")
        data = os.path.join(amber_home, "dat/leap")

        lib_files = []
        parm_files = []
        fp = open(self.fname_leap)
        for line in fp:
            if re.search("loadamberparams\s+(\w+\.\w+)", line):
                parm_files.append(os.path.join(data, "parm", re.search("loadamberparams\s+(\w+\.\w+)", line).group(1)))
            if re.search("loadOff\s+(\w+\.lib)", line):
                lib_files.append(os.path.join(data, "lib", re.search("loadOff\s+(\w+\.lib)", line).group(1)))
        fp.close()

        cmd = "/usr/bin/env python32 %s" % self.amber_xml_exe
        for f in lib_files:
            cmd += " %s" % f
        for f in parm_files:
            cmd += " %s" % f
        cmd += " > %s" % self.amber_xml
        os.system(cmd)
        
    def __make_pdb_txt__(self, fname_pdb):

        fp = open(self.pdb_txt, "w")
        fp.write("%s\n" % fname_pdb)
        fp.close()

    def __find_param_file__(self):

        param_fnames = []
        fp = open(self.fname_leap)
        for line in fp:
            rem_param_file = re.search("parm.+\s=\sloadamberparams\s([^\s]+)", line)
            if rem_param_file:
                param_fnames.append(os.path.join(SBL.get_env_or_die("AMBERHOME"), "dat/leap/parm",rem_param_file.group(1)))
            rem_param_file = re.search("frcmod.+\s=\sloadamberparams\s([^\s]+)", line)
            if rem_param_file:
                param_fnames.append(os.path.join(SBL.get_env_or_die("AMBERHOME"), "dat/leap/parm",rem_param_file.group(1)))
            
        fp.close()
        return param_fnames
    
    def __collect_params__(self, fname):

        fp = open(fname, 'r')
        params = []
        for line in fp:
            if self.__is_param__(line):
                params.append(line)

        fp.close()
        return params

    def __make_new_params__(self, param_path, params, index):

        atoms_param = self.__get_atom_names__(params[index])
        new_param = os.path.split(param_path)[1]
        old_param = "old_" + new_param
        fp = open(param_path, 'r')
        out = open(new_param, 'w')

        i = 0
        for line in fp:
            if self.__is_param__(line):
                comments = self.__get_comments__(line)
                atoms = self.__get_atom_names__(line)
                if atoms == atoms_param:
                    out.write(line)
                else:
                    out.write(self.__get_zero_param_line__(atoms, comments))
                i += 1
            else:
                out.write(line)

        fp.close()
        out.close()
        shutil.move(param_path, old_param)
        shutil.move(new_param, param_path)

    def run_openmm(self, fname_pdb):

        self.__write_leap_commands__(fname_pdb)
        self.__run_leap__()

        gas = AmberParm(self.top_fname, self.crd_fname)
        system = gas.createSystem()
                        
        integrator = mm.VerletIntegrator(1)
        platform = mm.Platform.getPlatformByName('Reference')
        sim = app.Simulation(gas.topology, system, integrator, platform)
                        
        #Converts angstrom to nanometers
        coordinates = gas.coordinates*0.1
        sim.context.setPositions(coordinates)

        os.remove(self.cmd_fname)
        os.remove(self.top_fname)
        os.remove(self.crd_fname)
        os.remove(self.out_log)
        os.remove(self.err_log)
        os.remove("leap.log")
                        
        energies = pmd.openmm.utils.energy_decomposition(gas, sim.context)
        if self.compare_mode == "all":
            for name in energies:
                print(name, energies[name])

        if self.compare_mode == "bond":
            return energies["bond"]
        elif self.compare_mode == "angle":
            return energies["angle"]
        elif self.compare_mode == "proper":
            return energies["dihedral"]
        elif self.compare_mode == "lj" or  self.compare_mode == "q":
            return energies["nonbonded"]
        else:
            return 0
        
    def run_sbl(self, fname_pdb):

        self.__make_amber_xml__()
        self.__make_pdb_txt__(fname_pdb)
        os.system("%s %s %s %s > %s" % (self.sbl_exe, self.pdb_txt, self.amber_xml, fname_pdb, self.sbl_out))

        re_energy = re.compile(r'^([\w\-]+)\s+:\s+(\-?\d+\.?\d*e?\-?\d*)\s*$')
        energies = {}
        fp = open(self.sbl_out)
        for line in fp:
            rem_energy = re_energy.search(line)
            if rem_energy:
                energies[rem_energy.group(1)] = float(rem_energy.group(2))
                if self.compare_mode == "all":
                    print(rem_energy.group(1), energies[rem_energy.group(1)])
        fp.close()

        os.remove(self.pdb_txt)
        os.remove(self.amber_xml)
        os.remove(self.sbl_out)

        if self.compare_mode == "bond":
            return energies["bonds"]
        elif self.compare_mode == "angle":
            return energies["angles"]
        elif self.compare_mode == "proper":
            return energies["propers"]
        elif self.compare_mode == "lj" or  self.compare_mode == "q":
            return energies["non-bonded"]
        else:
            return 0
    
    def compare(self, fname_pdb, compare_mode):

        self.__set_compare_mode__(compare_mode)

        if compare_mode == "all" :
            print("OpenMM")
            self.run_openmm(fname_pdb)
            print("SBL")
            self.run_sbl(fname_pdb)
            return None
        
        sum_val1 = 0
        sum_val2 = 0
        params_paths = self.__find_param_file__()
        params = []
        for i in range(len(params_paths)):
            params.append(self.__collect_params__(params_paths[i]))
            
        for i in range(len(params)):
            for j in range(len(params[i])):
                self.__make_new_params__(params_paths[i], params[i], j)
                if i == 0 and len(params) > 1:
                    self.__make_new_params__(params_paths[1], params[i], j)
                elif i == 1 and len(params) > 1:
                    self.__make_new_params__(params_paths[0], params[i], j)
                    
                val1 = self.run_openmm(fname_pdb)
                val2 = self.run_sbl(fname_pdb)
                sum_val1 += val1
                sum_val2 += val2
                diff = abs(val1-val2)
                if diff > self.epsilon:
                    atoms = self.__get_atom_names__(params[i][j])
                    atoms_str = ""
                    for k in range(len(atoms)):
                        atoms_str += atoms[k] + " "
                    print(atoms_str)
                    print("OpenMM : %f" % val1)
                    print("SBL    : %f" % val2)
                    for k in range(len(params_paths)):
                        old_param = "old_" + os.path.split(params_paths[k])[1]
                        shutil.move(old_param, params_paths[k])
                else:
                    for k in range(len(params_paths)):
                        old_param = "old_" + os.path.split(params_paths[k])[1]
                        shutil.move(old_param, params_paths[k])
            
        print("TOTAL  :")
        print("OpenMM : %f" % sum_val1)
        print("SBL    : %f" % sum_val2)
        print("Diff   : %f" % abs(sum_val1 - sum_val2))


class Energy_computer_charmm:

    def __init__(self, fname_rtf, fname_prm, fname_psf):

        self.fname_rtf = fname_rtf
        self.fname_prm = fname_prm
        self.fname_psf = fname_psf
        
        self.sbl_exe = os.path.join(SBL.get_env_or_die("SBL_DIR"), "Core/Molecular_potential_energy/examples/Molecular_potential_energy/build/example_molecular_potential_energy_charmm.exe")
        self.charmm_xml_exe = "sbl-process-CHARMM-force-field.py"
        self.charmm_xml = "charmm.xml"
        self.pdb_txt = "pdb.txt"
        self.sbl_out = "sbl.txt"
        
        self.out_log = "out.log"
        
        self.compare_mode = None
        self.re_params = None
        self.new_params = "new_params.prm"

        self.epsilon = 0.000000001

    def __set_compare_mode__(self, compare_mode):

        self.compare_mode = compare_mode
        if compare_mode == "bond":
            self.re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\-?\d+\.\d*)\s+(\d+\.\d*)\s*')
        elif compare_mode == "angle":
            self.re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\w+)\s+(\-?\d+\.\d*)\s+(\d+\.\d*)\s*')
        elif compare_mode == "proper":
            self.re_params = re.compile(r'^\s*(\w+)\s+(\w+)\s+(\w+)\s+(\w+)\s+(\-?\d+\.\d*)\s+(\d+)\s+(\d+\.\d*)\s*')
        

    def __is_param__(self, line):

        return self.re_params.search(line) != None

    def __get_zero_param_line__(self, atoms):

        if len(atoms) == 1:
            return "%s 0  0\n" % (atoms[0])
        elif len(atoms) == 2:
            return "%s %s  0  0\n" % (atoms[0], atoms[1])
        elif len(atoms) == 3:
            return "%s %s %s 0 0\n" % (atoms[0], atoms[1], atoms[2])
        elif len(atoms) == 4:
            return "%s %s %s %s 0 0 0\n" % (atoms[0], atoms[1], atoms[2], atoms[3])
        else:
            return ""
        
    def __get_atom_names__(self, line):
        
        rem_params = self.re_params.search(line)
        if rem_params:
            a1 = rem_params.group(1)
            if self.compare_mode == "lj":
                return [a1]
            a2 = rem_params.group(2)
            if self.compare_mode == "bond":
                return (a1, a2)
            a3 = rem_params.group(3)
            if self.compare_mode == "angle":
                return (a1, a2, a3)
            a4 = rem_params.group(4)
            return (a1, a2, a3, a4)
        
    def __make_charmm_xml__(self, fname_params):

        os.system("/usr/bin/env python32 %s %s %s > %s" % (self.charmm_xml_exe, self.fname_rtf, fname_params, self.out_log))
        os.remove(self.out_log)
        
    def __make_pdb_txt__(self, fname_pdb):

        fp = open(self.pdb_txt, "w")
        fp.write("%s\n" % fname_pdb)
        fp.close()

    def __collect_params__(self):

        fp = open(self.fname_prm, 'r')
        params = []
        re_section = None
        if self.compare_mode == "bond":
            re_section = re.compile(r'^\s*BONDS\s*$')
        elif self.compare_mode == "angle":
            re_section = re.compile(r'^\s*ANGLES\s*$')
        if self.compare_mode == "proper":
            re_section = re.compile(r'^\s*DIHEDRALS\s*$')
        is_section = False
        for line in fp:
            if not is_section:
                rem_section = re_section.search(line)
                if rem_section:
                    is_section = True
                continue
            else:
                if self.__is_param__(line):
                    params.append(line)

        fp.close()
        return params

    def __make_new_params__(self, params, index):

        atoms_param = self.__get_atom_names__(params[index])
        fp = open(self.fname_prm, 'r')
        out = open(self.new_params, 'w')

        i = 0
        for line in fp:
            if self.__is_param__(line):
                if i == index:
                    out.write(params[i])
                else:
                    atoms = self.__get_atom_names__(line)
                    if atoms == atoms_param:
                        out.write(line)
                    else:
                        out.write(self.__get_zero_param_line__(atoms))
                i += 1
            else:
                out.write(line)

        fp.close()
        out.close()
        
    def run_openmm(self, fname_params, fname_pdb):

        params = CharmmParameterSet(fname_params)
        gas = CharmmPsfFile(self.fname_psf)
        crds = app.PDBFile(fname_pdb)
                  
        system = gas.createSystem(params)
        integrator = mm.VerletIntegrator(1)
        platform = mm.Platform.getPlatformByName('Reference')
        sim = app.Simulation(gas.topology, system, integrator, platform)
        sim.context.setPositions(crds.positions)
                         
        energies = pmd.openmm.utils.energy_decomposition(gas, sim.context)

        if self.compare_mode == "all":
            for name in energies:
                print(name, energies[name])
                
        if self.compare_mode == "bond":
            return energies["bond"]
        elif self.compare_mode == "angle":
            return energies["angle"]
        elif self.compare_mode == "proper":
            return energies["dihedral"]
        elif self.compare_mode == "lj" or  self.compare_mode == "q":
            return energies["nonbonded"]
        else:
            return 0


    def run_sbl(self, fname_params, fname_pdb):
        self.__make_charmm_xml__(fname_params)
        self.__make_pdb_txt__(fname_pdb)
        os.system("%s %s %s %s > %s" % (self.sbl_exe, self.pdb_txt, self.charmm_xml, fname_pdb, self.sbl_out))

        re_energy = re.compile(r'^([\w\-]+)\s+:\s+(\-?\d+\.?\d*e?\-?\d*)\s*$')
        energies = {}
        fp = open(self.sbl_out)
        for line in fp:
            rem_energy = re_energy.search(line)
            if rem_energy:
                energies[rem_energy.group(1)] = float(rem_energy.group(2))
                if self.compare_mode == "all":
                    print(rem_energy.group(1), energies[rem_energy.group(1)])
        fp.close()

        os.remove(self.pdb_txt)
        os.remove(self.charmm_xml)
        os.remove(self.sbl_out)

        if self.compare_mode == "bond":
            return energies["bonds"]
        elif self.compare_mode == "angle":
            return energies["angles"]
        elif self.compare_mode == "proper":
            return energies["propers"]
        elif self.compare_mode == "lj" or  self.compare_mode == "q":
            return energies["non-bonded"]
        else:
            return 0
    
    def compare(self, fname_pdb, compare_mode):
        
        self.__set_compare_mode__(compare_mode)

        if compare_mode == "all" :
            print("OpenMM")
            self.run_openmm(self.fname_prm, fname_pdb)
            print("SBL")
            self.run_sbl(self.fname_prm, fname_pdb)
            return None
            
        
        sum_val1 = 0
        sum_val2 = 0
        params = self.__collect_params__()
        for i in range(len(params)):
            self.__make_new_params__(params, i)
            val1 = self.run_openmm(self.new_params, fname_pdb)
            val2 = self.run_sbl(self.new_params, fname_pdb)
            sum_val1 += val1
            sum_val2 += val2
            diff = abs(val1-val2)
            if diff > self.epsilon:
                atoms = self.__get_atom_names__(params[i])
                atoms_str = ""
                for i in range(len(atoms)):
                    atoms_str += atoms[i] + " "
                print(atoms_str)
                print("OpenMM : %f" % val1)
                print("SBL    : %f" % val2)
            os.remove(self.new_params)
            
        print("TOTAL  :")
        print("OpenMM : %f" % sum_val1)
        print("SBL    : %f" % sum_val2)
        print("Diff   : %f" % abs(sum_val1 - sum_val2))
            
            
# main
#i################################################################################
if __name__ == '__main__':
    parser = OptionParser()

    parser.add_option("--ff", dest="forcefield", default="charmm", help="Force field to work with (amber or charmm)")
    parser.add_option("--compare", dest="compare", default="bond", help="Running mode (all, bond, angle, proper, lj, q)")
    parser.add_option("--pdb", dest="fname_pdb", help="Input PDB file")
    parser.add_option("--leap", dest="fname_leap", help="Input Leap file (Amber)")
    parser.add_option("--rtf", dest="fname_rtf", help="Input RTF file (CHARMM)")
    parser.add_option("--prm", dest="fname_prm", help="Input PRM file (CHARMM)")
    parser.add_option("--psf", dest="fname_psf", help="Input PSF file (CHARMM)")
    parser.add_option("--eps", dest="epsilon", type="float", default=0., help="Epsilon value")

    (options, args) = parser.parse_args()

    comparator = None
    if options.forcefield == "amber":
        if not options.fname_leap:
            print("Leap file required")
            exit()
        comparator = Energy_computer_amber(options.fname_leap)
        comparator.fname_leap = options.fname_leap
    elif options.forcefield == "charmm":
        if not options.fname_rtf:
            print("RTF file required")
            exit()
        if not options.fname_prm:
            print("PRM file required")
            exit()
        if not options.fname_psf:
            print("PSF file required")
            exit()
        comparator = Energy_computer_charmm(options.fname_rtf, options.fname_prm, options.fname_psf)
    else:
        exit()

    if options.epsilon:
        comparator.epsilon = options.epsilon

    if not options.fname_pdb:
        print("PDB file required")
        exit()

    comparator.compare(options.fname_pdb, options.compare)


from os import listdir
from os.path import isfile, join
import os
import shutil

from SBL_parallel_commands import SBL_parallel_commands

path = "../../../../PDB50/PDB50files/"
maxcpu = 20

files = [f for f in listdir(path) if isfile(join(path, f))]

command = "./build/sbl-collect-dihedral-angle-pairs.exe  -f ../../../../PDB50/PDB50files/"

commands = [(command + f).split() for f in files]

#commands = commands[:3]

ex = SBL_parallel_commands(commands, maxcpu, verbose=True)

ex.run()

aa_names = ["ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"]


chi_angle_numbers = dict()

chi_angle_numbers["ALA"] = 0
chi_angle_numbers["ARG"] = 5
chi_angle_numbers["ASN"] = 2
chi_angle_numbers["ASP"] = 2
chi_angle_numbers["CYS"] = 1
chi_angle_numbers["GLN"] = 3
chi_angle_numbers["GLU"] = 3
chi_angle_numbers["GLY"] = 0
chi_angle_numbers["HIS"] = 2
chi_angle_numbers["ILE"] = 2
chi_angle_numbers["LEU"] = 2
chi_angle_numbers["LYS"] = 4
chi_angle_numbers["MET"] = 3
chi_angle_numbers["PHE"] = 2
chi_angle_numbers["PRO"] = 2
chi_angle_numbers["SER"] = 1
chi_angle_numbers["THR"] = 1
chi_angle_numbers["TRP"] = 2
chi_angle_numbers["TYR"] = 2
chi_angle_numbers["VAL"] = 1

if os.path.exists("dataset"):
  shutil.rmtree("dataset")

os.mkdir("dataset")




for name1 in aa_names:
  for name2 in aa_names:
    if not os.path.exists("angle_values/" + name1 + "_" + name2 + "/"):
      continue
    filenames = os.listdir("angle_values/" + name1 + "_" + name2 + "/")
    filenames = ["angle_values/" + name1 + "_" + name2 + "/" + f for f in filenames]

    with open("dataset/" + name1 + "_" + name2, 'w') as outfile:

      outfile.write("phi1,psi1,omega1")
      for i in range(chi_angle_numbers[name1]):
        outfile.write(",chi1_" + str(i+1))

      outfile.write(",phi2,psi2,omega2")
      for i in range(chi_angle_numbers[name2]):
        outfile.write(",chi2_" + str(i+1))

      outfile.write("\n")


      for fname in filenames:
        with open(fname) as infile:
          for line in infile:
            outfile.write(line)

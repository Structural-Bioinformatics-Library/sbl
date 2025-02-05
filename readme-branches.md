

# i ##############################################################################
# Using ./scripts/sbl-git-manage.py : illustration
# i ##############################################################################

* to see changes between 2 branches and get the list of git commands to issue
in order to cherry pick certain files:

./scripts/sbl-git-manage.py -s dev2 -t exp/chr-rna --action merge
bla bla

git checkout exp/chr-rna -- Core/Nucleic_acid_representation/doc/SBL/Nucleic_acid_representation/UserManual.dox
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/doc/SBL/Nucleic_acid_representation/redesign.md
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/include/SBL/CSB/Nucleic_acid_representation.hpp
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/include/SBL/CSB/Polynucleotide_chain_representation.hpp
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/include/SBL/IO/Nucleic_acid_representation_loader.hpp
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/src/Nucleic_acid_representation/CMakeLists.txt
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/src/Nucleic_acid_representation/sbl-na-info.cpp
git checkout exp/chr-rna -- Core/Nucleic_acid_representation/src/Nucleic_acid_representation/torsions.txt

Unique packages with changes {'Nucleic_acid_representation'}



ptb-04020413-fcazals> ./scripts/sbl-git-manage.py -s exp/tlc -t exp/multiloop --action diff
bla bla

=== Recap of commands to inspect the details:
git diff exp/tlc...exp/multiloop -- Applications/Cradle_dynamics/src/Cradle_dynamics/Chains_to_domain_converter.hpp
git diff exp/tlc...exp/multiloop -- Applications/Cradle_dynamics/src/Cradle_dynamics/sbl-cradle-dynamics.cpp
git diff exp/tlc...exp/multiloop -- Applications/Cradle_dynamics/src/Cradle_dynamics/sbl-tmp.cpp

Unique packages with changes {'Cradle_dynamics'}



# i ##############################################################################
# live branch dev2 : to be merge into develop ... soon -- say late January
# i ##############################################################################

* (fc) compilation pbs
* (fc) redesign *.md + docs

# i ##############################################################################
# live branch exp/bp
# i ##############################################################################

* merge from exp/bp: 
Cluster_engines Seeding 
Protein_representation 
Random_generation 
MolecularGeometry


# i ##############################################################################
# live branch chr-rna
# i ##############################################################################

## merged into dev2
* Core/Linear_polymer_representation
* Core/Molecular_covalent_structure
* Core/Protein_representation


## misc

ptb-04020413-fcazals> find . -name redesign.md
./Core/Molecular_covalent_structure/doc/SBL/Molecular_covalent_structure/redesign.md
./Core/Protein_representation/doc/SBL/Protein_representation/redesign.md
./Core/Nucleic_acid_representation/doc/SBL/Nucleic_acid_representation/redesign.md


# i ##############################################################################
# live branch exp/multiloop
# i ##############################################################################

## merged into dev2:
* Core/Lie_group_interpolation

## notes:

## exp/multiloop : akshat
## exp/tlc : timothee
## exp/cryo : markus schreiber


# i ##############################################################################
# live branch exp/tlc
# i ##############################################################################

# i ##############################################################################
# live branch feature/seeding : todo
# i ##############################################################################

# i ##############################################################################
# live branch exp/ksubspace
# i ##############################################################################

## merged into dev2:

* Cluster_analysis (done)

## unmerged 
* ksubspace
* Random_generation (todo)


# i ##############################################################################
# dead branch exp/alphafold
# i ##############################################################################

## merged into dev2
* PDB_utilities
* python/SBL

## out

# i ##############################################################################
# MANDATORY
# i ##############################################################################

* archi: cf email from Julien W

* admin
* develop
* documentation

# IN PROD: RECENT

## prod/spectrus : spectraldom
* (todo) spectraldom: moved into develop : Edo's changes

# OLD branches
## exp/cradle : meline
## exp/hamiltonian-monte-carlo :  augustin
## exp/covid : MISA
## exp/ppin

## exp/theo
## exp/cartesian-hessian
## exp/TQS-annotator
## feature/color_interface_mesh
## feature/mmcif
## feature/mmcif-doc
## feature/pymol
## master
## packaging
## project/website

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alignment_engine.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

class Molecule
{
public:
  typedef std::string Particle_type;
  typedef int         Particle_rep;
  std::vector<Particle_type> m_container;
  inline const Particle_type& operator[](Particle_rep i)const
  {
    return m_container[i];
  }
};

class Aligner_algorithm
{
public:
  typedef double Score_type;
  template <class OutputIterator>
  inline Score_type operator()(const Molecule& mol_1, const Molecule& mol_2, OutputIterator out)
  {
    return 0;
  }
};

typedef SBL::CSB::T_Alignment_engine<Molecule, Aligner_algorithm, double>  Alignment_engine;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.add_input_file_name(argv[2]);
  loader.load(true, std::cout);

  Molecule mol_1;
  Molecule mol_2;
  Alignment_engine engine(mol_1, mol_2);
  engine.align();
  std::cout << engine.get_score() << std::endl;
  std::cout << engine.get_substitution_score(1, 10) << std::endl;
  std::cout << engine.get_substitution_score(25, 25) << std::endl;
  

  return 0;
}

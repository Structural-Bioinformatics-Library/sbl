#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alignment_engine_structures.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

struct Particle_type_base
{
  inline std::string get_name(void)const{return "";}
  inline double x()const{return 0;}
  inline double y()const{return 0;}
  inline double z()const{return 0;}
};
class Molecule : public std::vector<Particle_type_base>
{
public:
  typedef Particle_type_base Particle_type;
  typedef std::string        Particle_name;
  typedef int                Particle_rep;
  inline std::size_t dimension(void)const{return this->size();}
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

typedef SBL::CSB::T_Alignment_engine_structures<Molecule, Aligner_algorithm, double>  Alignment_engine;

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
  //If not filled, M is the identity matrix
  Alignment_engine::Substitution_matrix M;
  engine.set_substitution_matrix(M);
  engine.align();
  std::cout << engine.get_score() << std::endl;
  std::cout << engine.get_substitution_score("ALA", "LEU") << std::endl;
  std::cout << engine.get_substitution_score("GLU", "GLU") << std::endl;
  std::cout << engine.get_identity_percentage() << std::endl;
  std::cout << engine.get_similarity_percentage() << std::endl;
  std::cout << engine.get_lRMSD() << std::endl;
  std::cout << engine.get_dRMSD() << std::endl;
  

  return 0;
}

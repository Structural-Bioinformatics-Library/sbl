//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

char to_one_letter_code(const std::string& name)
{
  if(name.compare("ALA") == 0)
    return 'A';
  else if(name.compare("ARG") == 0)
    return 'R';
  else if(name.compare("ASN") == 0)
    return 'N';
  else if(name.compare("ASP") == 0)
    return 'D';
  else if(name.compare("ASX") == 0)
    return 'B';
  else if(name.compare("CYS") == 0)
    return 'C';
  else if(name.compare("GLU") == 0)
    return 'E';
  else if(name.compare("GLN") == 0)
    return 'Q';
  else if(name.compare("GLX") == 0)
    return 'Z';
  else if(name.compare("GLY") == 0)
    return 'G';
  else if(name.compare("HIS") == 0)
    return 'H';
  else if(name.compare("ILE") == 0)
    return 'I';
  else if(name.compare("LEU") == 0)
    return 'L';
  else if(name.compare("LYS") == 0)
    return 'K';
  else if(name.compare("MET") == 0)
    return 'M';
  else if(name.compare("PHE") == 0)
    return 'F';
  else if(name.compare("PRO") == 0)
    return 'P';
  else if(name.compare("SER") == 0)
    return 'S';
  else if(name.compare("THR") == 0)
    return 'T';
  else if(name.compare("TRP") == 0)
    return 'W';
  else if(name.compare("TYR") == 0)
    return 'Y';
  else if(name.compare("VAL") == 0)
    return 'V';
  else
    return 'X';
}

typedef char Particle_name_type;

class Particle_type_base
{
  Particle_name_type m_name;
public:
  Particle_type_base(Particle_name_type name) : m_name(name) {}
  inline Particle_name_type get_name(void)const{return this->m_name;}
  //Here, we should get the Residue instead of the simple name, and
  //then acccess to the coordinates of the Calpha
  inline double x(void)const{assert(false);return 0;}
  inline double y(void)const{assert(false);return 0;}
  inline double z(void)const{assert(false);return 0;}
};
class Molecule : public std::vector<Particle_type_base>
{
public:
  typedef Particle_type_base Particle_type;
  typedef char               Particle_name;
  typedef int                Particle_rep;
  inline std::size_t dimension(void)const{return this->size();}
};


typedef SBL::CSB::T_Alignment_engine_structures_apurva<Molecule>  Alignment_engine;

int main(int argc, char *argv[])
{
  if(argc < 6)
    return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.set_loaded_water(false);
  loader.set_occupancy_factor(atoi(argv[5]));
  loader.add_input_file_name(argv[1]);
  loader.set_loaded_chains(0, argv[2]);
  loader.add_input_file_name(argv[3]);
  loader.set_loaded_chains(1, argv[4]);
  loader.load(true, std::cout);

  Molecule mol_1;
  for(Molecular_geometry_loader::ESBTL_molecular_system::Model::Residues_iterator it = loader.get_geometric_model(0).residues_begin();
      it != loader.get_geometric_model(0).residues_end(); it++)
    mol_1.push_back(Particle_type_base(to_one_letter_code((*it).residue_name())));
    
  Molecule mol_2;
  for(Molecular_geometry_loader::ESBTL_molecular_system::Model::Residues_iterator it = loader.get_geometric_model(1).residues_begin();
      it != loader.get_geometric_model(1).residues_end(); it++)
    mol_2.push_back(Particle_type_base(to_one_letter_code((*it).residue_name())));

  
  Alignment_engine engine(mol_1, mol_2);
  //These matrices contain 26X26 values from seqn 2.0.0
  //  engine.set_blosum_30();
  //  engine.set_blosum_45();
  //  engine.set_blosum_62();
    engine.set_blosum_80();
  
  engine.align();
  std::cout << "Algorithm score : " << engine.get_score() << std::endl;
  std::cout << "Identity percentage : " << engine.get_identity_percentage() << std::endl;
  std::cout << "Similarity percentage : " << engine.get_similarity_percentage() << std::endl;
  std::cout << "dRMSD : " << engine.get_dRMSD() << std::endl;
  std::cout << "lRMSD : " << engine.get_lRMSD() << std::endl;
  

  return 0;
}

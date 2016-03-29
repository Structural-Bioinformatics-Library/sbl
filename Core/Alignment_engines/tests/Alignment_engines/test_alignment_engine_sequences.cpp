#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

char three_to_one_letter_code(const std::string& code)
{
  if(code.compare("ALA") == 0)
    return 'A';
  else if(code.compare("ARG") == 0)
    return 'R';
  else if(code.compare("ASN") == 0)
    return 'N';
  else if(code.compare("ASP") == 0)
    return 'D';
  else if(code.compare("ASX") == 0)
    return 'B';
  else if(code.compare("CYS") == 0)
    return 'C';
  else if(code.compare("GLU") == 0)
    return 'E';
  else if(code.compare("GLN") == 0)
    return 'Q';
  else if(code.compare("GLX") == 0)
    return 'Z';
  else if(code.compare("GLY") == 0)
    return 'G';
  else if(code.compare("HIS") == 0)
    return 'H';
  else if(code.compare("ILE") == 0)
    return 'I';
  else if(code.compare("LEU") == 0)
    return 'L';
  else if(code.compare("LYS") == 0)
    return 'K';
  else if(code.compare("MET") == 0)
    return 'M';
  else if(code.compare("PHE") == 0)
    return 'F';
  else if(code.compare("PRO") == 0)
    return 'P';
  else if(code.compare("SER") == 0)
    return 'S';
  else if(code.compare("THR") == 0)
    return 'T';
  else if(code.compare("TRP") == 0)
    return 'W';
  else if(code.compare("TYR") == 0)
    return 'Y';
  else if(code.compare("VAL") == 0)
    return 'V';
  else
    return ' ';
}
class Particle_type_base
{
  char m_name;
public:
  Particle_type_base(char name) : m_name(name) {}
  inline char get_name(void)const{return this->m_name;}
};
class Molecule : public std::vector<Particle_type_base>
{
public:
  typedef Particle_type_base Particle_type;
  typedef char               Particle_name;
  typedef int                Particle_rep;
  inline std::size_t dimension(void)const{return this->size();}
};

typedef SBL::CSB::T_Alignment_engine_sequences_seqan<Molecule>  Alignment_engine;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.add_input_file_name(argv[2]);
  loader.set_loaded_water(false);
  loader.load(true, std::cout);

  Molecule mol_1;
  for(Molecular_geometry_loader::ESBTL_molecular_system::Model::Residues_iterator it = loader.get_geometric_model(0).residues_begin();
      it != loader.get_geometric_model(0).residues_end(); it++)
    if(three_to_one_letter_code((*it).residue_name()) != ' ')
      mol_1.push_back(Particle_type_base(three_to_one_letter_code((*it).residue_name())));
    
  Molecule mol_2;
  for(Molecular_geometry_loader::ESBTL_molecular_system::Model::Residues_iterator it = loader.get_geometric_model(1).residues_begin();
      it != loader.get_geometric_model(1).residues_end(); it++)
    if(three_to_one_letter_code((*it).residue_name()) != ' ')
      mol_2.push_back(Particle_type_base(three_to_one_letter_code((*it).residue_name())));

  
  Alignment_engine engine(mol_1, mol_2);
  //If not filled, M is the identity matrix
  Alignment_engine::Substitution_matrix M;
  engine.set_substitution_matrix(M);
  engine.align();
  std::cout << engine.get_score() << std::endl;
  std::cout << engine.get_identity_percentage() << std::endl;
  std::cout << engine.get_similarity_percentage() << std::endl;
  

  return 0;
}

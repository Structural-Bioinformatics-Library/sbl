//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/Modules/Alignment_sequences_module.hpp>

#include "residue_to_one_letter_code.hpp"

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

//Module Traits
class Module_traits
{
public:

  typedef double FT;
  
  class Residue
  {
  public:
    typedef char Residue_name;
  private:
    Particle_traits::Molecular_system::Residue* m_res;
  public:
    Residue(Particle_traits::Molecular_system::Residue& res)
      : m_res(&res)
    {
    }
    inline Residue_name get_name(void)const{return residue_to_one_letter_code(*this->m_res);}
  };
  
  class Sequence : public std::vector<Residue>
  {
  public:
    typedef Residue               Alignment_unit;
    typedef Residue::Residue_name Alignment_unit_name;
    typedef int                   Alignment_unit_rep;
    template <class InputIterator>
    inline Sequence(InputIterator begin, InputIterator end)
    {
      std::copy(begin, end, std::back_inserter(*this));
    }
  };

};//end class Module_traits;

typedef SBL::Modules::T_Alignment_sequences_module<Module_traits>  Alignment_sequences_module;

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

  //Runs the alignment and dump statistics.
  Alignment_sequences_module alignment_module;
  alignment_module.get_first_sequence() = new Module_traits::Sequence
    (loader.get_geometric_model(0).residues_begin(),
     loader.get_geometric_model(0).residues_end());
  alignment_module.get_second_sequence() = new Module_traits::Sequence
    (loader.get_geometric_model(1).residues_begin(),
     loader.get_geometric_model(1).residues_end());
  alignment_module.run(true, std::cout);
  alignment_module.statistics(std::cout);
  alignment_module.report("alignment_module_");

  delete alignment_module.get_first_sequence();
  delete alignment_module.get_second_sequence();
}

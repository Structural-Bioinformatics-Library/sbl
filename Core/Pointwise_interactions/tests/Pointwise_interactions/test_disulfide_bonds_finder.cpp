#include <SBL/Models/Atom_with_flat_info_traits.hpp>
#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>

typedef SBL::Models::T_Atom_with_flat_info_traits<>         Particle_traits;
typedef Particle_traits::Molecular_system                   Molecular_system;
typedef SBL::IO::T_Molecular_system_loader<Molecular_system>    File_loader;
typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

int main(int argc, char *argv[])
{
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  File_loader loader;
  loader.set_loaded_water(false);
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);
  
  Disulfide_bonds_finder finder;
  finder.add_residues(loader.get_molecular_systems()[0]->get_model(1).residues_begin(),
		      loader.get_molecular_systems()[0]->get_model(1).residues_end());
  finder.find_disulfide_bonds();
  std::ofstream out("pointwise-interactions.xml");
  {//to make sur the archive closes
    boost::archive::xml_oarchive ar(out);
    ar & boost::serialization::make_nvp("Disulfide_bonds_finder", finder);
  }// to make sure the archive closes
  out.close();
}

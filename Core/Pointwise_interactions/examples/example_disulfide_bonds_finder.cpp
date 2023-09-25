#include <SBL/Models/Atom_with_flat_info_traits.hpp>
#include <SBL/IO/Molecular_system_loader.hpp>
#include <SBL/CSB/Disulfide_bonds_finder.hpp>

typedef SBL::Models::T_Atom_with_flat_info_traits<>         Particle_traits;
typedef Particle_traits::Molecular_system                   Molecular_system;
typedef SBL::IO::T_Molecular_system_loader<Molecular_system> File_loader;
typedef SBL::CSB::T_Disulfide_bonds_finder<Particle_traits> Disulfide_bonds_finder;

int main(int argc, char *argv[])
{
  if(argc < 2)
      return -1;
  
  //Loads a PDB file.
  File_loader loader;
  loader.set_loaded_water(false);
  loader.set_loaded_file_paths({argv[1]});
  bool b = loader.load(true, std::cout);

  if(!b) {
    return -1;
  }

  if(loader.get_molecular_systems().size() < 1) {
    return -1;
  }

  std::shared_ptr<File_loader::Molecular_system> ms = loader.get_molecular_systems()[0];

  if(ms->models().size() < 1) {
    return -1;
  }

  File_loader::Molecular_system::Model& model = (ms->models().begin())->second;

  Disulfide_bonds_finder finder;
  finder.add_residues(model.residues_begin(),
		      model.residues_end());
  finder.find_disulfide_bonds();
  std::ofstream out("pointwise-interactions.xml");
  {//to make sur the archive closes
    boost::archive::xml_oarchive ar(out);
    ar & boost::serialization::make_nvp("Disulfide_bonds_finder", finder);
  }// to make sure the archive closes
  out.close();
}

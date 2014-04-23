//! \addExecutableToApplications{sbl-vorlume-pdb-fastest.exe, Compute the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/GT/IO/Weighted_alpha_complex_3_serialized.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_manager.hpp"

//Alpha complex definition
typedef SBL::Models::Default_atom_with_epick_traits      Particle_traits;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model
<Particle_traits>                                        Alpha_complex;

//File loader definition
typedef Particle_traits::Molecular_system                Molecular_system;
typedef SBL::Models::T_PDB_file_loader<Molecular_system> File_loader;

//Construct the triangulation for particles
struct Construct_triangulation
{

  void operator()(File_loader& file_loader, Alpha_complex::Triangulation& T)const
  { 
    SBL::Models::Default_atom_with_epick_traits::Default_atoms_builder particles_builder;
    std::vector<Particle_traits::Atom> particles_ESBTL;
    for(unsigned i = 0; i < file_loader.get_data().size(); i++)
      particles_builder(file_loader.get_data()[i].
			get_or_create_model(file_loader.get_model_number()),
			std::back_inserter(particles_ESBTL));
    for(unsigned i = 0; i < particles_ESBTL.size(); i++)
      T.insert(particles_ESBTL[i], file_loader.get_radius_of_water_probe());
  }
  
};//end struct Construct_triangulation

//Serialization of vertices
typedef SBL::GT::T_Weighted_alpha_complex_3_serialized_vertex<Alpha_complex> Serialized_vertex_base;
typedef SBL::GT::T_Triangulation_3_serialized_vertex_with_base
<Alpha_complex, Particle_traits::Particle_base, Serialized_vertex_base>      Serialized_vertex;

typedef T_Space_filling_model_surface_volume_traits
<Alpha_complex, File_loader, Construct_triangulation, Serialized_vertex>                        Space_filling_model_surface_volume_traits;
typedef T_Space_filling_model_surface_volume_manager<Space_filling_model_surface_volume_traits> Space_filling_model_surface_volume_manager;

int main(int argc, char *argv[])
{
  std::string helper = "This version takes as input a PDB file.";
  Space_filling_model_surface_volume_manager app("sbl-vorlume-pdb", helper);
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}

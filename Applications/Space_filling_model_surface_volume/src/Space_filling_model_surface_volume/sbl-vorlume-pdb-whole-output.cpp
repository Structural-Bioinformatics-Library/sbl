//! \addExecutableToApplications{sbl-vorlume-pdb-whole-ouput.exe, Computes the volume of a molecular complex from a PDB file, Space_filling_model_surface_volume}

#include <boost/serialization/serialization.hpp>
#include <boost/serialization/nvp.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/Models/Particle_annotator_collector.hpp>
#include <SBL/Models/Generic_annotator.hpp>
#include <SBL/Models/Radius_annotator_for_particles_with_annotated_name.hpp>
#include <SBL/Models/Name_annotator_for_atoms.hpp>
#include <SBL/Models/Default_annotated_atom_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>

#include "Space_filling_model_surface_volume_traits.hpp"
#include "Space_filling_model_surface_volume_workflow.hpp"

// create a new annotation
struct Annotations
{
  double solvation_parameter;

  friend class archive;
  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("solvation_parameter", this->solvation_parameter);
  }
  
};

typedef SBL::Models::T_Default_annotated_atom_traits<CGAL::Epick, ESBTL::Default_system_items, Annotations>  Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                                    File_loader;
typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>                                        Alpha_complex;

// annotation type definition
struct Make_key;
struct Set_annotation;
struct Option_name;
struct Option_help;
struct Annotator_display_name;
typedef std::string                                                        Key_type;
typedef double                                                             Annotation_type;
typedef SBL::Models::T_Generic_annotator<Key_type, Annotation_type, 
					 Make_key, Set_annotation,
					 Option_name, Option_help,
					 Annotator_display_name>           Solvation_parameter_annotator ;

typedef SBL::Models::T_Name_annotator_for_atoms<>                          Name_annotator;
typedef SBL::Models::T_Radius_annotator_for_particles_with_annotated_name 
<Particle_traits::FT>                                                      Radius_annotator;
typedef SBL::Models::T_Particle_annotator_collector <Name_annotator, 
						     Radius_annotator>     Annotations_loader_base;

typedef SBL::Models::T_Particle_annotator_collector
<Annotations_loader_base, Solvation_parameter_annotator>                   Annotations_loader;

// build a key from a particle to get the corresponding annotation
struct Make_key
{
  template <class Particle> inline Key_type operator()(const Particle& p) const {return p.residue_name() + p.atom_name();}
};

// set the particle's annotation
struct Set_annotation
{
  template <class Particle> inline void operator()(const Annotation_type& a, Particle& p) const {p.get_annotations().solvation_parameter = a;}
};

// functors for the command-line
struct Option_name
{
  inline std::string operator()(void) const {return "solvation-parameters";}
};

struct Option_help
{
  inline std::string operator()(void) const {return "Solvation parameters file name";}
};

struct Annotator_display_name
{
  inline std::string operator()(void) const {return "Solvation parameters annotator";}
};

// ?
struct Alpha_complex_input_builder 
{
  template <class AlphaComplexModule>
  void operator()(File_loader& loader, AlphaComplexModule& module)
  {
    assert(loader.get_data().has_model(loader.get_model_number()));
    Particle_traits::Default_atoms_builder()(loader.get_data().get_model(loader.get_model_number()), 
					     std::back_inserter(*module.get_particles()));
  }

};

typedef T_Space_filling_model_surface_volume_traits<File_loader, Annotations_loader, 
						    Particle_traits::Particle_type, 
						    Alpha_complex, Alpha_complex_input_builder>  Traits;
// All particle information are output
typedef T_Space_filling_model_surface_volume_workflow<Traits, boost::archive::xml_oarchive >    Workflow;

int main(int argc, char *argv[])
{    
  Workflow workflow("sbl-vorlume-pdb-whole-output", "This executable takes as input a PDB file.");
  workflow.start(argc, argv);

  return 0;
}

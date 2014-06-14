#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/Primitive_labels_loader.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#include <SBL/Modules/Application_manager_base.hpp>

#include <boost/iterator/indirect_iterator.hpp>

//Traits class defining types about atoms
typedef SBL::Models::Default_atom_with_epick_traits       Particle_traits_base;

//Representation of a molecular system in ESBTL
typedef Particle_traits_base::Molecular_system            Molecular_system;

typedef SBL::Models::AB_label_traits                      Partner_labels_traits;
  
//File loader for PDB files
typedef SBL::Models::T_PDB_file_loader<Molecular_system>  File_loader;

typedef SBL::Models::T_Primitive_labels_loader
<Partner_labels_traits,
 SBL::Models::Water_label_traits>                         Labels_loader;

//Output of Partner_label_traits_module
typedef SBL::Models::T_Particle_with_system_label_traits
<Particle_traits_base, Partner_labels_traits,
 SBL::Models::Water_label_traits>                         Particle_traits;



//Traits class used as parameter of all modules
struct Traits
{  
  //Input of Alpha_complex_of_molecular_model module
  template <class ModuleInputBase> struct Alpha_complex_of_molecular_model_module_input;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  //Input of Molecular_structure_classifier module
  template <class ModuleInputBase> struct Molecular_structure_classifier_module_input;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits> Molecular_structure_classifier;

  //Input of Union_of_balls_boundary_shelling_patch_3_module
  template <class ModuleInputBase> struct Union_of_balls_surface_volume_3_module_input;

  //Input of Union_of_balls_boundary_shelling_patch_3_module
  template <class ModuleInputBase> struct Union_of_balls_boundary_patch_shelling_3_module_input;

  //Requirements of Union_of_balls_boundary_patch_shelling_3 module
  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex> Union_of_balls_boundary_3;

  //Requirements of Union_of_balls_boundary_patch_shelling_3 module
  struct Is_in_patch;

};//end struct Traits




//Input of Alpha_complex_of_molecular_model module
template <class ModuleInputBase>
struct Traits::Alpha_complex_of_molecular_model_module_input : 
  public ModuleInputBase
{
  //The input of the module is deduced from the file loader
  File_loader*                             file_loader_ptr;

  Labels_loader*                           labels_loader_ptr;
  
  inline Alpha_complex_of_molecular_model_module_input(File_loader& file_loader, Labels_loader& labels_loader)
    : ModuleInputBase(),
      file_loader_ptr(&file_loader),
      labels_loader_ptr(&labels_loader)
  {
  }
  
  //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
  inline void build(void)
  {
    ModuleInputBase::build_triangulation_for_labeled_particles
      (this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
       this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_end(),
       this->file_loader_ptr->get_radius_of_water_probe(),
       this->labels_loader_ptr->get_partner_classifier(),
       this->labels_loader_ptr->get_mediator_classifier(),
       this->labels_loader_ptr->get_extra_classifier());
  }
};//end struct Alpha_complex_of_molecular_model_module_input

//Input of  Molecular_structure_classifier module
template <class ModuleInputBase>
struct Traits::Molecular_structure_classifier_module_input : 
  public ModuleInputBase
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>* alpha_complex_module_ptr;
  inline Molecular_structure_classifier_module_input(SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>& alpha_complex_module)
    : ModuleInputBase(),
      alpha_complex_module_ptr(&alpha_complex_module)
  {
  }
  inline void build(void)
  {
    ModuleInputBase::model = &this->alpha_complex_module_ptr->get_alpha_complex();
  }
};//end struct Molecular_structure_classifier module

//Input of Union_of_balls_surface_volume_3_module
template <class ModuleInputBase>
struct Traits::Union_of_balls_surface_volume_3_module_input : 
  public ModuleInputBase
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>* alpha_complex_module_ptr;
  inline Union_of_balls_surface_volume_3_module_input(SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>& alpha_complex_module)
    : ModuleInputBase(),
      alpha_complex_module_ptr(&alpha_complex_module)
  {
  }
  inline void build(void)
  {
    ModuleInputBase::alpha_complex = &this->alpha_complex_module_ptr->get_alpha_complex();
  }
};//end struct Union_of_balls_surface_volume_3_module_input

//Input of  nion_of_balls_surface_volume_3_module
template <class ModuleInputBase>
struct Traits::Union_of_balls_boundary_patch_shelling_3_module_input : 
  public ModuleInputBase
{
  File_loader*                                                   file_loader_ptr;
  SBL::Modules::T_Molecular_structure_classifier_module<Traits>* structure_classifier_module_ptr;
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>* alpha_complex_module_ptr;

  std::vector<typename Traits::Alpha_complex*>             alpha_complexes;
  std::map<typename Partner_labels_traits::Label, typename Traits::Union_of_balls_boundary_3*> boundaries;

  inline Union_of_balls_boundary_patch_shelling_3_module_input
  (File_loader& file_loader,
   SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>& alpha_complex_module,
   SBL::Modules::T_Molecular_structure_classifier_module<Traits>& structure_classifier_module)
    : ModuleInputBase(),
      file_loader_ptr(&file_loader),
      alpha_complex_module_ptr(&alpha_complex_module),
      structure_classifier_module_ptr(&structure_classifier_module)
  {
  }
  inline ~Union_of_balls_boundary_patch_shelling_3_module_input(void)
  {
    for(unsigned i = 0; i < ModuleInputBase::is_in_patches.size(); i++)
      delete ModuleInputBase::is_in_patches[i].second;
    ModuleInputBase::is_in_patches.clear();
    ModuleInputBase::names.clear();
    for(unsigned i = 0; i < this->alpha_complexes.size(); i++)
      delete this->alpha_complexes[i];
    this->alpha_complexes.clear();

    for(typename std::map<typename Partner_labels_traits::Label, typename Traits::Union_of_balls_boundary_3*>::iterator
	  it = this->boundaries.begin(); it != this->boundaries.end(); it++)
      delete it->second;
    this->boundaries.clear();
  }
  inline void build(void)
  {

    //build the boundaries for each partner's label
    for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
      {
	SBL::GT::T_Union_of_balls_boundary_3_builder<typename Traits::Union_of_balls_boundary_3> builder;
	std::vector<Traits::Alpha_complex::Vertex_handle> particles;
	this->structure_classifier_module_ptr->get_classifier().get_particles(*it, std::back_inserter(particles));
	typename Traits::Alpha_complex::Triangulation T(boost::make_indirect_iterator(particles.begin()), 
							boost::make_indirect_iterator(particles.end()),
							this->file_loader_ptr->get_radius_of_water_probe());
	this->alpha_complexes.push_back(new Traits::Alpha_complex(T, this->alpha_complex_module_ptr->get_alpha_complex().get_alpha()));
	builder(*this->boundaries.insert(std::make_pair(*it, new typename Traits::Union_of_balls_boundary_3())).first->second,
		*this->alpha_complexes.back());
      }

    //Build the predicates for each possible interface, and associates a name
    for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
      {
	for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	      jt = it;
	    jt != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); jt++)
	  if(jt != it && 
	     !this->structure_classifier_module_ptr->get_classifier().get_partners_forest().is_ancestor(*it, *jt) &&
	     !this->structure_classifier_module_ptr->get_classifier().get_partners_forest().is_ancestor(*jt, *it))
	    {
	      ModuleInputBase::is_in_patches.push_back(std::make_pair(this->boundaries[*it],
								      new Traits::Is_in_patch(&this->structure_classifier_module_ptr->get_classifier(),
											      *it, *jt)));
	      ModuleInputBase::names.push_back(Partner_labels_traits::to_string(*it) + Partner_labels_traits::to_string(*jt));
	      ModuleInputBase::is_in_patches.push_back(std::make_pair(this->boundaries[*jt],
								      new Traits::Is_in_patch(&this->structure_classifier_module_ptr->get_classifier(),
											      *jt, *it)));   
	      ModuleInputBase::names.push_back(Partner_labels_traits::to_string(*jt) + Partner_labels_traits::to_string(*it));
	    }
      }
    
  }
};//end struct Union_of_balls_boundary_patch_shelling_3_module_input

struct Traits::Is_in_patch
{
private:

  //compare the particles rather than the handles
  struct Is_less_vertex
  {
    inline bool operator()(Traits::Alpha_complex::Vertex_handle u, Traits::Alpha_complex::Vertex_handle v)const
    {
      return *u < *v;
    }
  };
  
  Partner_labels_traits::Label    m_label;
  
  Partner_labels_traits::Label    m_label_other;
  
  std::set<Alpha_complex::Vertex_handle, Is_less_vertex> m_interface;

public:

  inline Is_in_patch(Traits::Molecular_structure_classifier* classifier = NULL,
		     Partner_labels_traits::Label label = Partner_labels_traits::Label(), 
		     Partner_labels_traits::Label label_other = Partner_labels_traits::Label())
    : m_label(label),
      m_label_other(label_other)
  {
    classifier->get_particles_at_interface(label, label_other,
					   std::inserter(this->m_interface, this->m_interface.begin()));
    classifier->get_particles_at_interface(label, label_other, SBL::Models::Water_label_traits::W_LABEL,
					   std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(Traits::Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch



//Manager of the application
struct Manager : public SBL::Modules::Application_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Application_manager_base                          Base;

  //Module type for computing the alpha-complex of a molecular model.
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;

  //Module type for classifying the particles in the alpha-complex following their labels and geometry
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits> Structure_classifier_module;

  //Module type for classifying the particles in the alpha-complex following their labels and geometry
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits> Volume_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Patch_module;

private:

  //Module for loading a file
  File_loader                                file_loader;

  Labels_loader                              labels_loader;

  //Input of the alpha-complex module.
  Alpha_complex_module::Module_input         alpha_complex_input;

  //Module for building the alpha-complex
  Alpha_complex_module                       alpha_complex_module;

  //Input of the structure classifier module.
  Structure_classifier_module::Module_input  structure_classifier_input;

  //Module for building the structure classifier.
  Structure_classifier_module                structure_classifier_module;

  //Input of the structure classifier module.
  Patch_module::Module_input                patch_input;

  //Module for building the structure classifier.
  Patch_module                              patch_module;

  //Input of the structure classifier module.
  Volume_module::Module_input                volume_input;

  //Module for building the structure classifier.
  Volume_module                              volume_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(const std::string& application_name): 
    Base(application_name),
    alpha_complex_input(file_loader, labels_loader),
    structure_classifier_input(alpha_complex_module),
    volume_input(alpha_complex_module),
    patch_input(file_loader, alpha_complex_module, structure_classifier_module)
  {
    Base::add_loader(file_loader);
    Base::add_loader(labels_loader);
    Base::add_module(alpha_complex_module, "Building the alpha-complex", &alpha_complex_input, false);
    Base::add_module(structure_classifier_module, "Classifying the molecular structure", &structure_classifier_input, false);
    Base::add_module(volume_module, "Computing Surface Areas and Volumes", &volume_input, false);
    Base::add_module(patch_module, "Building the patches and shelling them", &patch_input, false);
  }

};//end struct Manager


int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");

  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();

  return 0;
}

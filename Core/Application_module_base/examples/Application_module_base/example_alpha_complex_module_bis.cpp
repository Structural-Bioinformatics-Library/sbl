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
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#include <SBL/Modules/Application_module_base_multiple.hpp>
#include <SBL/Modules/Application_manager_base.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>

#include <boost/iterator/indirect_iterator.hpp>

//TODOLIST:

//the settings should be done via references, not pointers... also, check the new operator where it is not mandatory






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
  typedef Particle_traits::Atom                           Alpha_complex_point;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  //Input of Molecular_structure_classifier module
  template <class ModuleInputBase> struct Molecular_structure_classifier_module_input;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits> Molecular_structure_classifier;

  //Input of Union_of_balls_boundary_shelling_patch_3_module
  template <class ModuleInputBase> struct Union_of_balls_surface_volume_3_module_input;

  //Input of Union_of_balls_boundary_3_module
  template <class ModuleInputBase> struct Union_of_balls_boundary_3_module_input;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex> Union_of_balls_boundary_3;

  //Input of Union_of_balls_boundary_shelling_patch_3_module
  template <class ModuleInputBase> struct Union_of_balls_boundary_patch_shelling_3_module_input;

  //Requirements of Union_of_balls_boundary_patch_shelling_3 module
  struct Is_in_patch;

};//end struct Traits




//Input of Alpha_complex_of_molecular_model module
template <class ModuleInputBase>
struct Traits::Alpha_complex_of_molecular_model_module_input : 
  public ModuleInputBase
{
  typedef Traits::Alpha_complex_of_molecular_model_module_input<ModuleInputBase> Self;

  //The input of the module is deduced from the file loader
  File_loader*                             file_loader_ptr;

  SBL::Modules::T_Molecular_structure_classifier_module<Traits>* structure_classifier_module_ptr;
  
  std::list<Self> inputs;

  inline Alpha_complex_of_molecular_model_module_input(void)
    : ModuleInputBase(),
      file_loader_ptr(NULL),
      structure_classifier_module_ptr(NULL)
  {
  }
  
  inline Alpha_complex_of_molecular_model_module_input(File_loader& file_loader)
    : ModuleInputBase(),
      file_loader_ptr(&file_loader),
      structure_classifier_module_ptr(NULL)
  {
  }
  
  inline Alpha_complex_of_molecular_model_module_input(File_loader& file_loader,
   SBL::Modules::T_Molecular_structure_classifier_module<Traits>& structure_classifier_module)
    : ModuleInputBase(),
      file_loader_ptr(&file_loader),
      structure_classifier_module_ptr(&structure_classifier_module)
  {
  }
  
  inline ~Alpha_complex_of_molecular_model_module_input(void)
  {
  }
  
  //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
  inline void build(void)
  {
    std::copy(this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
	      this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_end(),
	      std::back_inserter(ModuleInputBase::particles));
    ModuleInputBase::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
  }

  template <class OutputIterator>
  inline OutputIterator build(OutputIterator out)
  {
    //build the alpha-complex of each partner's label
    for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	  it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
      {
	inputs.push_back(Self());
	std::vector<Traits::Alpha_complex::Vertex_handle> particles;
	this->structure_classifier_module_ptr->get_classifier().get_particles(*it, std::back_inserter(particles));
	inputs.back().triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
	for(unsigned i = 0; i < particles.size(); i++)
	  {
	    Traits::Alpha_complex::Vertex_handle 
	      v = inputs.back().triangulation.insert(*particles[i]);
	    if(inputs.back().triangulation.is_vertex(v))
	      v->set_partner_label(*it);
	  }
	*out = std::make_pair(Partner_labels_traits::to_string(*it), &inputs.back());
	out++;
      }
    return out;
  }

};//end struct Alpha_complex_of_molecular_model_module_input

//Input of  Molecular_structure_classifier module
template <class ModuleInputBase>
struct Traits::Molecular_structure_classifier_module_input : 
  public ModuleInputBase
{
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>* alpha_complex_module_ptr;
  Labels_loader*                                                   labels_loader_ptr;
  inline Molecular_structure_classifier_module_input(Labels_loader& labels_loader,
						     SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>& alpha_complex_module)
    : ModuleInputBase(),
      alpha_complex_module_ptr(&alpha_complex_module),
      labels_loader_ptr(&labels_loader)
  {
  }
  inline void build(void)
  {
    ModuleInputBase::partner_classifier = &this->labels_loader_ptr->get_partner_classifier();
    ModuleInputBase::mediator_classifier = &this->labels_loader_ptr->get_mediator_classifier();
    ModuleInputBase::extra_classifier = &this->labels_loader_ptr->get_extra_classifier();
    ModuleInputBase::model = &this->alpha_complex_module_ptr->get_alpha_complex();
  }
};//end struct Molecular_structure_classifier module_input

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

//Input of  Union_of_balls_boundary_3_module
template <class ModuleInputBase>
struct Traits::Union_of_balls_boundary_3_module_input : 
  public ModuleInputBase
{
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits> Alpha_complex_module;
  typedef SBL::Modules::T_Application_module_base_multiple<Alpha_complex_module> Alpha_complexes_module;
  typedef Union_of_balls_boundary_3_module_input<ModuleInputBase> Self;

  Alpha_complexes_module* alpha_complexes_module_ptr;

  std::list<Self> inputs;

  inline Union_of_balls_boundary_3_module_input(void)
    : ModuleInputBase(),
      alpha_complexes_module_ptr(NULL)
  {
  }

  inline Union_of_balls_boundary_3_module_input(Alpha_complexes_module& alpha_complexes_module)
    : ModuleInputBase(),
      alpha_complexes_module_ptr(&alpha_complexes_module)
  {
  }

  inline ~Union_of_balls_boundary_3_module_input(void)
  {
  }

  template <class OutputIterator>
  inline OutputIterator build(OutputIterator out)
  {
    //build the boundaries for each partner's label
    for(unsigned i = 0; i < this->alpha_complexes_module_ptr->get_number_of_modules(); i++)
      {
	inputs.push_back(Self());
	inputs.back().alpha_complex = &this->alpha_complexes_module_ptr->get_ith_module(i).get_alpha_complex();
	*out = std::make_pair(this->alpha_complexes_module_ptr->get_ith_name(i), &inputs.back());
	out++;
      }
    
    return out;
  }
};//end struct Union_of_balls_boundary_3_module_input


template <class ModuleInputBase>
struct Traits::Union_of_balls_boundary_patch_shelling_3_module_input : 
  public ModuleInputBase
{
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits> Boundary_module;
  typedef SBL::Modules::T_Application_module_base_multiple<Boundary_module> Boundaries_module;
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits> Structure_classifier_module;
  typedef Union_of_balls_boundary_patch_shelling_3_module_input<ModuleInputBase> Self;

  Boundaries_module* boundaries_module_ptr;
  Structure_classifier_module* structure_classifier_module_ptr;

  std::vector<Self*> inputs;
  std::vector<typename Traits::Is_in_patch*> is_in_patches;

  inline Union_of_balls_boundary_patch_shelling_3_module_input(void)
    : ModuleInputBase(),
      boundaries_module_ptr(NULL),
      structure_classifier_module_ptr(NULL)
  {
  }

  inline Union_of_balls_boundary_patch_shelling_3_module_input
  (Structure_classifier_module& structure_classifier_module, Boundaries_module& boundaries_module)
    : ModuleInputBase(),
      boundaries_module_ptr(&boundaries_module),
      structure_classifier_module_ptr(&structure_classifier_module)
  {
  }

  template <class OutputIterator>
  inline OutputIterator build(OutputIterator out)
  {
    std::map<typename Partner_labels_traits::Label, typename Traits::Union_of_balls_boundary_3*> boundaries;
    for(unsigned i = 0; i < this->boundaries_module_ptr->get_number_of_modules(); i++)
      boundaries.insert(std::make_pair(this->boundaries_module_ptr->get_ith_module(i).get_boundary().faces_begin()->get_dual_simplex()->get_partner_label(),
				       &this->boundaries_module_ptr->get_ith_module(i).get_boundary()));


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
	      this->inputs.push_back(new Self());
	      this->is_in_patches.push_back(new Traits::Is_in_patch(&this->structure_classifier_module_ptr->get_classifier(), *it, *jt));
	      this->inputs.back()->is_in_patch = this->is_in_patches.back() ;
	      assert(boundaries.find(*it) != boundaries.end());
	      this->inputs.back()->boundary = boundaries[*it];
	      std::string name_A = Partner_labels_traits::to_string(*it) + "_at_interface_with_" + Partner_labels_traits::to_string(*jt);
	      *out = std::make_pair(name_A, this->inputs.back());
	      out++;
	      this->inputs.push_back(new Self());
	      this->is_in_patches.push_back(new Traits::Is_in_patch(&this->structure_classifier_module_ptr->get_classifier(), *jt, *it));
	      this->inputs.back()->is_in_patch = this->is_in_patches.back() ;
	      assert(boundaries.find(*jt) != boundaries.end());
	      this->inputs.back()->boundary = boundaries[*jt];
	      std::string name_B = Partner_labels_traits::to_string(*jt) + "_at_interface_with_" + Partner_labels_traits::to_string(*it);
	      *out = std::make_pair(name_B, this->inputs.back());
	      out++;
	    }
      }
    
    return out;
    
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
    assert(classifier != NULL);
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

class Packing_particle_output
{
  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Packing_module;
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Volume_module;

  Traits::Alpha_complex::Vertex_handle m_vertex;
  double                               m_volume; 
  double                               m_radius;
  unsigned                             m_shelling;

public:

  inline Packing_particle_output(Traits::Alpha_complex::Vertex_handle vertex, double volume, unsigned shelling)
    : m_vertex(vertex),
      m_volume(volume),
      m_shelling(shelling),
      m_radius(CGAL::sqrt(CGAL::to_double(vertex->point().weight())))
  {
  }

  friend class boost::serialization::access;

  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    ar & boost::serialization::make_nvp("particle", *this->m_vertex);
    ar & boost::serialization::make_nvp("volume", this->m_volume);
    double d = 4./3.*CGAL_PI*this->m_radius*this->m_radius*this->m_radius / this->m_volume;
    ar & boost::serialization::make_nvp("volume_ratio", d);
    ar & boost::serialization::make_nvp("shelling_order", this->m_shelling);
  }

  template <class Archive>
  void load(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(false);
  }

  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class Packing_particle_output


class Packing_output
{
  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Packing_module;
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Volume_module;

  Packing_module* m_packing;

  Volume_module*  m_volume;

public:

  inline Packing_output(Packing_module& packing, Volume_module& volume)
    : m_packing(&packing),
      m_volume(&volume)
  {

  }

  friend class boost::serialization::access;

  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    for(Packing_module::Ball_shelling_forest::Shells_iterator it = this->m_packing->get_ball_shelling_forest().shells_begin(); 
	it != this->m_packing->get_ball_shelling_forest().shells_end(); it++)
      for(Packing_module::Ball_shelling_forest::Cells_of_shell_iterator jt = this->m_packing->get_ball_shelling_forest().cells_begin(*it); 
	  jt != this->m_packing->get_ball_shelling_forest().cells_end(*it); jt++)
      {
	double d;
	if(this->m_volume->get_surface_volume().inexact == NULL)
	  d = CGAL::to_double(this->m_volume->get_surface_volume().exact->volume(*jt));
	else
	  d = CGAL::to_double(this->m_volume->get_surface_volume().inexact->volume(*jt));
	unsigned i = this->m_packing->get_ball_shelling_forest().get_shelling_order_of_shell(*it);
	Packing_particle_output ppo(*jt, d, i);
	ar << boost::serialization::make_nvp("particle_packing", ppo);
      }
  }

  template <class Archive>
  void load(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    assert(false);
  }

  BOOST_SERIALIZATION_SPLIT_MEMBER();

};//end class Packing_output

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

  typedef SBL::Modules::T_Application_module_base_multiple<Alpha_complex_module> Alpha_complexes_module;


  //Module type for classifying the particles in the alpha-complex following their labels and geometry
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits> Boundary_module;

  typedef SBL::Modules::T_Application_module_base_multiple<Boundary_module> Boundaries_module;

  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Patch_module;

  typedef SBL::Modules::T_Application_module_base_multiple<Patch_module> Patches_module;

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
  Volume_module::Module_input                volume_input;

  //Module for building the structure classifier.
  Volume_module                              volume_module;

  //Module for building the alpha-complex
  Alpha_complexes_module                       alpha_complexes_module;

  Alpha_complexes_module::Module_input         alpha_complexes_input;

  Boundaries_module::Module_input            boundaries_input;

  Boundaries_module                          boundaries_module;

  //Input of the structure classifier module.
  Patches_module::Module_input                patches_input;

  Patches_module                              patches_module;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(const std::string& application_name): 
    Base(application_name),
    alpha_complex_input(file_loader),
    structure_classifier_input(labels_loader, alpha_complex_module),
    alpha_complexes_input(Alpha_complex_module::Module_input(file_loader, structure_classifier_module)),
    alpha_complexes_module(alpha_complex_module),
    boundaries_input(Boundary_module::Module_input(alpha_complexes_module)),
    patches_input(Patch_module::Module_input(structure_classifier_module, boundaries_module)),
    volume_input(alpha_complex_module)
  {
    Base::add_loader(file_loader);
    Base::add_loader(labels_loader);
    Base::add_module(alpha_complex_module, "Building the alpha-complex", &alpha_complex_input, false);
    Base::add_module(structure_classifier_module, "Classifying the molecular structure", &structure_classifier_input, false);
    Base::add_module(volume_module, "Computing Surface Areas and Volumes", &volume_input, false);
    Base::add_module(alpha_complexes_module, "Building the partners' alpha-complexes", &alpha_complexes_input, false);
    Base::add_module(boundaries_module, "Building the partners' boundaries", &boundaries_input, false);
    Base::add_module(patches_module, "Shelling boundary patches at interfaces", &patches_input, false);
  }

  inline void report_packing(void)
  {
    std::string file_name = Base::get_output_prefix() + "_packing.xml";
    std::ofstream out(file_name.c_str());
    SBL::IO::T_Hierarchical_serialization_xml_oarchive<Particle_traits::Particle_base>* xml = 
      new SBL::IO::T_Hierarchical_serialization_xml_oarchive<Particle_traits::Particle_base>(out);

    for(unsigned i = 0; i < patches_module.get_number_of_modules(); i++)
      {
	Packing_output packing(patches_module.get_ith_module(i), volume_module);
	std::string name = patches_module.get_ith_name(i) + "_packing";
	*xml << boost::serialization::make_nvp(name.c_str(), packing);
      }

    delete xml;
    out.close();
  }

};//end struct Manager


int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");

  //Parses the command line options and set the values of attributes of file loaders and modules.
  app.parse_command_line(argc, argv);
  //Runs the modules sequentially, make the stats and report.
  app.run_application();

  app.report_packing();

  return 0;
}

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#include <SBL/Models/Primitive_labels_loader.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>
#include <SBL/Modules/Molecular_interface_builder_module.hpp>
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#include <SBL/Modules/Module_multiple_base.hpp>
#include <SBL/Modules/Module_manager_base.hpp>
#include <SBL/IO/Hierarchical_serialization_xml_archive.hpp>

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



//Traits class used as parameter of all modules
struct Traits
{  

  //Output of Partner_label_traits_module
  typedef SBL::Models::T_Particle_with_system_label_traits
  <Particle_traits_base, Partner_labels_traits,
   SBL::Models::Water_label_traits>                         Particle_traits;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef Particle_traits::Atom                           Alpha_complex_point;

  //Requirements of Alpha_complex_of_molecular_model module
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits> Alpha_complex;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex<Alpha_complex> Molecular_model_classifier;

  //Requirements of Molecular_structure_classifier module
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits> Molecular_structure_classifier;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure<Alpha_complex> Union_of_balls_boundary_3;

  //Requirements of Union_of_balls_boundary_patch_shelling_3 module
  struct Is_in_patch;

};//end struct Traits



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
    if(classifier != NULL)
       this->build(*classifier, label, label_other);
  }

  inline void build(Traits::Molecular_structure_classifier& classifier,
		    Partner_labels_traits::Label label,
		    Partner_labels_traits::Label label_other)
  {
    classifier.get_particles_at_interface(label, label_other,
					  std::inserter(this->m_interface, this->m_interface.begin()));
    classifier.get_particles_at_interface(label, label_other, SBL::Models::Water_label_traits::W_LABEL,
					  std::inserter(this->m_interface, this->m_interface.begin()));
  }
  
  inline bool operator()(Traits::Union_of_balls_boundary_3::Face_handle face)const
  {
    return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
  }
  
};//end struct Is_in_patch





//Input of Alpha_complex_of_molecular_model module
struct Alpha_complex_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    File_loader*                             file_loader_ptr;    

    inline Module_input(File_loader& file_loader)
      : Base(),
	file_loader_ptr(&file_loader)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(file_loader_ptr != NULL);
      std::copy(this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_begin(),
		this->file_loader_ptr->get_data().get_or_create_model(this->file_loader_ptr->get_model_number()).atoms_end(),
		std::back_inserter(Base::particles));
      Base::triangulation.set_added_radius(this->file_loader_ptr->get_radius_of_water_probe());
    }
  };//end struct Module_input
};


//Input of Union_of_balls_surface_volume_3_module
struct Volume_module : public SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>::Module_input Base;
    Alpha_complex_module* alpha_complex_module_ptr;
    inline Module_input(Alpha_complex_module& alpha_complex_module)
      : Base(),
	alpha_complex_module_ptr(&alpha_complex_module)
    {
    }
    inline void build(void)
    {
      Base::alpha_complex = &this->alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};


//Input of  Molecular_structure_classifier module
struct Structure_classifier_module : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>::Module_input Base;
    Alpha_complex_module* alpha_complex_module_ptr;
    Labels_loader*        labels_loader_ptr;
    inline Module_input(std::pair<Labels_loader*, Alpha_complex_module*> entry)
      : Base(),
	alpha_complex_module_ptr(entry.second),
	labels_loader_ptr(entry.first)
    {
      assert(entry.first != NULL && entry.second != NULL);
    }
    inline void build(void)
    {
      Base::partner_classifier = &this->labels_loader_ptr->get_partner_classifier();
      Base::mediator_classifier = &this->labels_loader_ptr->get_mediator_classifier();
      Base::extra_classifier = &this->labels_loader_ptr->get_extra_classifier();
      Base::model = &this->alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};



//Input of BSA_module
struct BSA_module : public SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>::Module_input Base;

    Alpha_complex_module* alpha_complex_module_ptr;
    inline Module_input(Alpha_complex_module& alpha_complex_module)
      : Base(),
	alpha_complex_module_ptr(&alpha_complex_module)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(alpha_complex_module_ptr != NULL);
      Base::alpha_complex = &alpha_complex_module_ptr->get_alpha_complex();
    }
  };//end struct Module_input
};



//Input of the interface builder module
struct Interface_builder_module : public SBL::Modules::T_Molecular_interface_builder_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Molecular_interface_builder_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Molecular_interface_builder_module<Traits>::Module_input Base;

    Structure_classifier_module* structure_classifier_module_ptr;
    inline Module_input(Structure_classifier_module& structure_classifier_module)
      : Base(),
	structure_classifier_module_ptr(&structure_classifier_module)
    {
    }
    
    //Before running the module, the input is constructed: at this step, the file loader is assumed to be full of atoms.
    inline void build(void)
    {
      assert(structure_classifier_module_ptr != NULL);
      Base::structure_classifier = &structure_classifier_module_ptr->get_classifier();
    }
  };//end struct Module_input
};

//Input of Alpha_complex_of_molecular_model module
struct Alpha_complex_of_partner_module : public SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>
{ 
  struct Module_input : public  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>::Module_input Base;
    File_loader*                 file_loader_ptr;    
    Structure_classifier_module* structure_classifier_module_ptr;
    
    inline Module_input(std::pair<File_loader*, Structure_classifier_module*> entry)
      : Base(),
	file_loader_ptr(entry.first),
	structure_classifier_module_ptr(entry.second)
    {
    }
    
  private:

    //for individual inputs
    template <class Label, class InputIterator, class FT>
    inline Module_input(Label label, InputIterator begin, InputIterator end, const FT& radius)
      : Base(),
	file_loader_ptr(NULL),
	structure_classifier_module_ptr(NULL)
    {
      Base::triangulation.set_added_radius(radius);
      for(InputIterator it = begin; it != end; it++)
	{
	  Traits::Alpha_complex::Vertex_handle 
	    v = Base::triangulation.insert(*it);
	  if(Base::triangulation.is_vertex(v))
	    v->set_partner_label(label);
	}
    }
        
  public:

    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      //build the alpha-complex of each partner's label
      for(typename Traits::Molecular_structure_classifier::Partner_labels_forest::Labels_iterator
	    it = this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_begin();
	  it != this->structure_classifier_module_ptr->get_classifier().get_partners_forest().labels_end(); it++)
	{
	  std::vector<Traits::Alpha_complex::Vertex_handle> particles;
	  this->structure_classifier_module_ptr->get_classifier().get_particles(*it, std::back_inserter(particles));
	  *out = std::make_pair(Partner_labels_traits::to_string(*it),
				Module_input(*it, boost::make_indirect_iterator(particles.begin()),
					     boost::make_indirect_iterator(particles.end()), 
					     this->file_loader_ptr->get_radius_of_water_probe()));
	}
      return out;
    }
    
  };//end struct Module_input

};

typedef SBL::Modules::T_Module_multiple_base<Alpha_complex_of_partner_module> Alpha_complex_of_partner_modules;



//Input of  Union_of_balls_boundary_3_module
struct Boundary_module : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>
{
  struct Module_input : public SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input
  {
    typedef  SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>::Module_input Base;
    Alpha_complex_of_partner_modules* alpha_complex_modules_ptr;
    
    inline Module_input(Alpha_complex_of_partner_modules& alpha_complex_modules)
      : Base(),
	alpha_complex_modules_ptr(&alpha_complex_modules)
    {
    }

  private:

    //for individual inputs
    template <class AlphaComplex>
    inline Module_input(AlphaComplex& alpha_complex)
      : Base(),
	alpha_complex_modules_ptr(NULL)
    {
      Base::alpha_complex = &alpha_complex;
    }

  public:
    
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      //build the boundaries for each partner's label
      for(unsigned i = 0; i < this->alpha_complex_modules_ptr->get_number_of_modules(); i++)
	*out = std::make_pair(this->alpha_complex_modules_ptr->get_ith_name(i), 
			      Module_input(this->alpha_complex_modules_ptr->get_ith_module(i).get_alpha_complex()));
      
      return out;
    }
  };//end struct Module_input
};

typedef SBL::Modules::T_Module_multiple_base<Boundary_module> Boundary_modules;



struct Patch_shelling_module : public SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>
{
  struct Module_input : public  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input
  {
    typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>::Module_input Base;
    Boundary_modules* boundary_modules_ptr;
    Structure_classifier_module* structure_classifier_module_ptr;
    
    inline Module_input
    (std::pair<Structure_classifier_module*, Boundary_modules*> entry)
      : Base(),
	boundary_modules_ptr(entry.second),
	structure_classifier_module_ptr(entry.first)
    {
    }
    
  private:

    //for individual inputs
    template <class Label, class StructureClassifier, class Boundary>
    inline Module_input(Label label_1, Label label_2, StructureClassifier& classifier, Boundary& boundary)
      : Base(),
	boundary_modules_ptr(NULL),
	structure_classifier_module_ptr(NULL)
    {
      Base::is_in_patch.build(classifier, label_1, label_2);
      Base::boundary = &boundary;
    }

  public:
    
    template <class OutputIterator>
    inline OutputIterator build(OutputIterator out)
    {
      std::map<typename Partner_labels_traits::Label, typename Traits::Union_of_balls_boundary_3*> boundaries;
      for(unsigned i = 0; i < this->boundary_modules_ptr->get_number_of_modules(); i++)
	boundaries.insert(std::make_pair(this->boundary_modules_ptr->get_ith_module(i).get_boundary().faces_begin()->get_dual_simplex()->get_partner_label(),
					 &this->boundary_modules_ptr->get_ith_module(i).get_boundary()));
      
      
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
		std::string name_A = Partner_labels_traits::to_string(*it) + "_at_interface_with_" + Partner_labels_traits::to_string(*jt);
		*out = std::make_pair(name_A, 
				      Module_input(*it, *jt, this->structure_classifier_module_ptr->get_classifier(), *boundaries[*it]));
	      
		std::string name_B = Partner_labels_traits::to_string(*jt) + "_at_interface_with_" + Partner_labels_traits::to_string(*it);
		*out = std::make_pair(name_B, 
				      Module_input(*jt, *it, this->structure_classifier_module_ptr->get_classifier(), *boundaries[*jt]));
	      }
	}
    
      return out;
      
    }
  };//end struct Module_input
};

typedef SBL::Modules::T_Module_multiple_base<Patch_shelling_module> Patch_shelling_modules;




class Packing_particle_output
{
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
    double d = this->m_volume / (4./3.*CGAL_PI*this->m_radius*this->m_radius*this->m_radius);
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
  Patch_shelling_module* m_packing;
  Volume_module*         m_volume;

public:

  inline Packing_output(Patch_shelling_module& packing, Volume_module& volume)
    : m_packing(&packing),
      m_volume(&volume)
  {

  }

  friend class boost::serialization::access;

  template <class Archive>
  void save(Archive& ar, const unsigned BOOST_PFTO int version)const
  {
    for(Patch_shelling_module::Ball_shelling_forest::Shells_iterator it = this->m_packing->get_ball_shelling_forest().shells_begin(); 
	it != this->m_packing->get_ball_shelling_forest().shells_end(); it++)
      for(Patch_shelling_module::Ball_shelling_forest::Cells_of_shell_iterator jt = this->m_packing->get_ball_shelling_forest().cells_begin(*it); 
	  jt != this->m_packing->get_ball_shelling_forest().cells_end(*it); jt++)
	{
	  double d;
	  if(this->m_volume->get_surface_volume().inexact == NULL)
	    d = CGAL::to_double(this->m_volume->get_surface_volume().exact->volume(**jt));
	  else
	    d = CGAL::to_double(this->m_volume->get_surface_volume().inexact->volume(**jt));
	  unsigned i = this->m_packing->get_ball_shelling_forest().get_shelling_order_of_shell(*it);
	  Packing_particle_output ppo(**jt, d, i);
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
struct Manager : public SBL::Modules::Module_manager_base
{

public:

  //All managers should inherit from this base.
  typedef SBL::Modules::Module_manager_base                          Base;

private:

  File_loader                                file_loader;
  Labels_loader                              labels_loader;

  Alpha_complex_module                       alpha_complex_module;
  Volume_module                              volume_module;
  Structure_classifier_module                structure_classifier_module;
  BSA_module                                 bsa_module;
  Interface_builder_module                   interface_builder_module;
  Alpha_complex_of_partner_modules           alpha_complex_modules;
  Boundary_modules                           boundary_modules;
  Patch_shelling_modules                     patch_modules;

public:

  //Initializes the manager by adding the file loader and the  module
  inline Manager(const std::string& application_name): 
    Base(application_name)
  {
    Base::register_loader(file_loader);
    Base::register_loader(labels_loader);
    Base::register_module(alpha_complex_module, file_loader, "Building the alpha-complex");
    Base::register_module(volume_module, alpha_complex_module, "Computing Surface Areas and Volumes");
    Base::register_module(structure_classifier_module, std::make_pair(&labels_loader, &alpha_complex_module), "Classifying the molecular structure");
    Base::register_module(bsa_module, alpha_complex_module, "Computing the BSA of partners");
    Base::register_module(interface_builder_module, structure_classifier_module, "Constructing all the interfaces", true);
    Base::register_module(alpha_complex_modules, Alpha_complex_of_partner_module::Module_input(std::make_pair(&file_loader, &structure_classifier_module)), "Building the partners' alpha-complexes");
    Base::register_module(boundary_modules, Boundary_module::Module_input(alpha_complex_modules), "Building the partners' boundaries");
    Base::register_module(patch_modules, Patch_shelling_module::Module_input(std::make_pair(&structure_classifier_module, &boundary_modules)), "Shelling boundary patches at interfaces");
  }

  inline void report_packing(void)
  {
    std::string file_name = Base::get_output_prefix() + "_packing.xml";
    std::ofstream out(file_name.c_str());
    SBL::IO::T_Hierarchical_serialization_xml_oarchive<Traits::Particle_traits::Particle_base>* xml = 
      new SBL::IO::T_Hierarchical_serialization_xml_oarchive<Traits::Particle_traits::Particle_base>(out);

    for(unsigned i = 0; i < patch_modules.get_number_of_modules(); i++)
      {
	Packing_output packing(patch_modules.get_ith_module(i), volume_module);
	std::string name = patch_modules.get_ith_name(i) + "_packing";
	*xml << boost::serialization::make_nvp(name.c_str(), packing);
      }

    delete xml;
    out.close();
  }

};//end struct Manager


int main(int argc, char *argv[])
{
  Manager app("sbl-vorpack-pdb");

  app.parse_command_line(argc, argv);
  app.run_application();
  app.report_packing();

  return 0;
}

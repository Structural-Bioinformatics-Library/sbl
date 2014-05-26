//! \addExecutableToApplications{sbl-alpha-complex.exe, Alpha-complex application test}

#include <SBL/Models/Default_application.hpp>

#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/Models/Default_atom_traits.hpp>
#include <SBL/Models/AB_label_traits.hpp>
#include <SBL/Models/Water_label_traits.hpp>
#include <SBL/Models/No_label_traits.hpp>
#include <SBL/Models/Extra_label_traits.hpp>
#include <SBL/Models/Particle_with_system_label_traits.hpp>

#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#include <SBL/CSB/Molecular_model_classifier_for_alpha_complex.hpp>
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_data_structure.hpp>
#include <SBL/GT/Union_of_balls_boundary_3_builder.hpp>

#include <SBL/Modules/File_loader_module.hpp>
#include <SBL/Modules/Partner_labels_traits_module.hpp>
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>


struct Traits
{

  typedef SBL::Models::AB_label_traits                                Partner_labels_traits;

  typedef SBL::Models::T_Particle_with_system_label_traits
  <SBL::Models::Default_atom_with_epick_traits, 
   SBL::Models::AB_label_traits,
   SBL::Models::Water_label_traits,
   //   SBL::Models::Extra_label_traits>                                      Particle_traits;
   SBL::Models::No_label_traits>                                      Particle_traits;

  typedef SBL::Models::T_PDB_file_loader
  <SBL::Models::Default_atom_with_epick_traits::Molecular_system>    File_loader;

  struct Input_data_builder
  {
    typedef std::vector<Particle_traits::Atom> result_type;

    void operator()(File_loader& file_loader, result_type& data)const
    {
      Particle_traits::Default_atoms_builder particles_builder;
      for(unsigned i = 0; i < file_loader.get_data().size(); i++)
	particles_builder(file_loader.get_data()[i].
			  get_or_create_model(file_loader.get_model_number()),
			  std::back_inserter(data));
      
    }
  };


  typedef SBL::CSB::T_Alpha_complex_of_molecular_model
  <Particle_traits>                                                  Alpha_complex;

  typedef SBL::CSB::T_Molecular_model_classifier_for_alpha_complex
  <Alpha_complex>                                                    Molecular_model_classifier;

  typedef SBL::CSB::T_Molecular_structure_classifier
  <Particle_traits, Molecular_model_classifier>                      Molecular_structure_classifier;

  typedef SBL::GT::T_Union_of_balls_boundary_3_data_structure
  <Alpha_complex>                                                    Union_of_balls_boundary_3;

  struct Is_in_patch
  {
  private:
    //compare the particles rather than the handles
    struct Is_less_vertex
    {
      inline bool operator()(Alpha_complex::Vertex_handle u, Alpha_complex::Vertex_handle v)const
      {
	return *u < *v;
      }
    };
    SBL::Models::AB_label_traits::Label    m_label;
    SBL::Models::AB_label_traits::Label    m_label_other;
    std::set<Alpha_complex::Vertex_handle, Is_less_vertex> m_interface;
    public:
    inline Is_in_patch(Molecular_structure_classifier* classifier = NULL,
		       SBL::Models::AB_label_traits::Label label = SBL::Models::AB_label_traits::A_LABEL, 
		       SBL::Models::AB_label_traits::Label label_other = SBL::Models::AB_label_traits::B_LABEL)
      : m_label(label),
	m_label_other(label_other)
    {
      classifier->get_particles_at_interface(label, label_other,
					     std::inserter(this->m_interface, this->m_interface.begin()));
      classifier->get_particles_at_interface(label, label_other, SBL::Models::Water_label_traits::W_LABEL,
					     std::inserter(this->m_interface, this->m_interface.begin()));
    }

    bool operator()(Union_of_balls_boundary_3::Face_handle face)const
    {
      return this->m_interface.find(face->get_dual_simplex()) != this->m_interface.end();
    }

  };//end struct Is_in_patch

};

struct Manager : public SBL::Models::Default_application
{
  typedef SBL::Models::Default_application Base;

  SBL::Modules::T_Partner_labels_traits_module<Traits>*                    partner_labels_module;
  SBL::Modules::T_File_loader_module<Traits>*                              file_loader_module;
  SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>*         alpha_complex_module;
  SBL::Modules::T_Molecular_structure_classifier_module<Traits>*           structure_classifier_module;
  SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>* patch_sheller_module;

  inline Manager(const std::string& application_name): 
    Base(application_name),
    partner_labels_module(new SBL::Modules::T_Partner_labels_traits_module<Traits>()),
    file_loader_module(new SBL::Modules::T_File_loader_module<Traits>()),
    alpha_complex_module(new SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>()),
    structure_classifier_module(new SBL::Modules::T_Molecular_structure_classifier_module<Traits>()),
    patch_sheller_module(new SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits>())
  {
    Base::add_module(partner_labels_module);
    Base::add_module(file_loader_module);
    Base::add_module(alpha_complex_module);
    Base::add_module(structure_classifier_module);
    Base::add_module(patch_sheller_module);
  }

  inline ~Manager() 
  {
    if(partner_labels_module != NULL)
      delete partner_labels_module;
    partner_labels_module = NULL;
    if(file_loader_module != NULL)
      delete file_loader_module;
    file_loader_module = NULL;
    if(alpha_complex_module != NULL)
      delete alpha_complex_module;
    alpha_complex_module = NULL;
    if(structure_classifier_module != NULL)
      delete structure_classifier_module;
    structure_classifier_module = NULL;
    if(patch_sheller_module != NULL)
      delete patch_sheller_module;
    patch_sheller_module = NULL;
  }
  
  inline void run_application(void)
  {   
    Base::step_begin("Loading Partners");
    Base::step_end();

    Base::step_begin("Loading File");
    file_loader_module->run();
    Base::step_end();

    //todo: the alpha complex should take as argument the primitive label classifier
    Base::step_begin("Building Alpha-complex");
    alpha_complex_module->run(file_loader_module->get_input_data().begin(),
			      file_loader_module->get_input_data().end(),
			      partner_labels_module->get_classifier(),
			      file_loader_module->get_file_loader().get_radius_of_water_probe());
    Base::step_end();

    Base::step_begin("Classifying the Molecular Structure");
    structure_classifier_module->run(alpha_complex_module->get_alpha_complex());
    Base::step_end();

      
    SBL::GT::T_Union_of_balls_boundary_3_builder<Traits::Union_of_balls_boundary_3> builder;

    Base::step_begin("Shelling Boundary Patches");
    std::vector<Traits::Alpha_complex::Vertex_handle> vertices_A;
    structure_classifier_module->get_classifier().get_particles(SBL::Models::AB_label_traits::A_LABEL, std::back_inserter(vertices_A));

    Traits::Alpha_complex::Triangulation T_A;
    for(unsigned i = 0; i < vertices_A.size(); i++)
      {
	Traits::Alpha_complex::Triangulation::Vertex_handle 
	  v = T_A.insert(*vertices_A[i], file_loader_module->get_file_loader().get_radius_of_water_probe());
	v->set_system_label(partner_labels_module->get_classifier());
      }
    Traits::Alpha_complex alpha_complex_A(T_A, alpha_complex_module->get_alpha_complex().get_alpha());
    Traits::Union_of_balls_boundary_3 boundary_A(alpha_complex_A);
    builder(boundary_A);

    patch_sheller_module->run(boundary_A, Traits::Is_in_patch(&structure_classifier_module->get_classifier(), 
							      SBL::Models::AB_label_traits::A_LABEL, 
							      SBL::Models::AB_label_traits::B_LABEL));

    std::vector<Traits::Alpha_complex::Vertex_handle> vertices_B;
    structure_classifier_module->get_classifier().get_particles(SBL::Models::AB_label_traits::B_LABEL, std::back_inserter(vertices_B));

    Traits::Alpha_complex::Triangulation T_B;
    for(unsigned i = 0; i < vertices_B.size(); i++)
      {
	Traits::Alpha_complex::Triangulation::Vertex_handle 
	  v = T_B.insert(*vertices_B[i], file_loader_module->get_file_loader().get_radius_of_water_probe());
	v->set_system_label(partner_labels_module->get_classifier());
      }
    Traits::Alpha_complex alpha_complex_B(T_B, alpha_complex_module->get_alpha_complex().get_alpha());
    Traits::Union_of_balls_boundary_3 boundary_B(alpha_complex_B);
    builder(boundary_B);

    patch_sheller_module->run(boundary_B, Traits::Is_in_patch(&structure_classifier_module->get_classifier(), 
							      SBL::Models::AB_label_traits::B_LABEL, 
							      SBL::Models::AB_label_traits::A_LABEL));
    Base::step_end();

    if(Base::verbose())
      Base::log() << "Reporting the shelling forests..." << std::endl;
    patch_sheller_module->report(Base::get_output_prefix());

    if(Base::verbose())
      Base::log() << "Doing the statistics..." << std::endl;
    Base::statistics();
  }

};

int main(int argc, char *argv[])
{
  Manager app("sbl-alpha-complex-pdb");
  app.parse_command_line(argc, argv);
  app.run_application();

  return 0;
}

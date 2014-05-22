#ifndef _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_PACKING_MANAGER_HPP_

/**
   \file Space_filling_model_packing_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class SpaceFillingModelPackingTraits> 
class T_Space_filling_model_packing_manager;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_manager
   , 
   Generic manager for Space_filling_model_packing.,  

   \tparam SpaceFillingModelPackingTraits Traits class defining
   the types used in Space_filling_model_packing (see
   T_Space_filling_model_packing_traits). 
   } 
*/
template <class SpaceFillingModelPackingTraits>
class T_Space_filling_model_packing_manager
{

  //Types

public:

  typedef T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                                  m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                                       m_specific_help;
  
  //! Alpha value of the alpha-complex.
  double                                                                            m_alpha;

  //! Tag checking that only the interfaces involving two labels with no common ancestor are computed.
  bool                                                                              m_extra_interface_only;

  //! Loader for PDB files.
  typename SpaceFillingModelPackingTraits::PDB_file_loader                        m_file_loader;

  //! Options specific to an application.
  typename SpaceFillingModelPackingTraits::Partners_options_description           m_partners_options_description;

  //! Hierarchical representation of the partners' labels.
  typename SpaceFillingModelPackingTraits::Structure_classifier::Partner_labels_forest* m_forest_partners;

  //! Build the particles (either atoms or pseudo-atoms) from a loaded PDB file.
  typename SpaceFillingModelPackingTraits::ESBTL_particles_builder                m_particles_builder;

  //! alpha-complex where each vertex is a particle of the loaded molecular structure.
  typename SpaceFillingModelPackingTraits::Alpha_complex*                         m_alpha_complex;

  //! Geometric classification of the particles and contacts in the alpha-complex.
  typename SpaceFillingModelPackingTraits::Model_classifier*                      m_model_classifier;

  //! Classification of the particles and contacts in the alpha-complex w.r.t their system's label.
  typename SpaceFillingModelPackingTraits::Structure_classifier*                  m_structure_classifier;

  //! Builder for the molecular interfaces involving two partners and possibly a mediator.
  typename SpaceFillingModelPackingTraits::Interface_builder*                     m_interface_builder;

  typename SpaceFillingModelPackingTraits::Union_of_balls_volume_3*               m_volume;

  std::vector<typename SpaceFillingModelPackingTraits::Tricolor_interface>        m_interfaces;

  std::vector<typename SpaceFillingModelPackingTraits::Shelling_forest>           m_shelling_forests;

  //! @}
  //! \name Constructors / Destructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& specific_help);

public:

  //! Destruct the labels' hierarchy, the alpha-complex, the classifiers, the itnerface builder, and the bsa builder..
  inline ~T_Space_filling_model_packing_manager(void);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  //! Access to the file loader.
  inline const typename SpaceFillingModelPackingTraits::PDB_file_loader& get_file_loader(void)const;

  //! @}
  //! \name Parser
  //! @{
    
public:

  //! Read the command line and store the options
  inline void parse_command_line(int argc, char *argv[]);

  //! @}
  //! \name Processes
  //! @{
    
public:

  //! Step 1: Loads the particles from the input PDB file.
  inline void step_1_load_particles_from_PDB_file(void);

  //! Step 2: Builds the 3D weighted alpha-complex of the input particles.
  inline void step_2_build_alpha_complex(void);

  //! Step 3: Builds the interfaces.
  inline void step_3_build_interfaces(void);

  //! Step 4: Builds the shelling forests of all the tricolor interfaces.
  inline void step_4_build_shelling_forests(void);

  //! Step 5: Builds the Volume of the molecular complex.
  inline void step_5_build_volume(void);
    
  //! Run all the algorithms from Step 1 to Step 6.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
private:
  
  //! Write in a xml archive the statistics on the particles at the input interface.
  inline void write_XML_file(const typename SpaceFillingModelPackingTraits::Tricolor_interface& interface,
			     const typename SpaceFillingModelPackingTraits::Shelling_forest& shelling_forest,
			     typename SpaceFillingModelPackingTraits::Output_archive* xml);
  
  //! For each tricolor interface, Write in a xml archive the statistics on the particles on this interface.
  inline void write_XML_file(void);

  //! @}
  
};//end class T_Space_filling_model_packing_manager
  
//Implementation
  
template <class SpaceFillingModelPackingTraits>
T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
T_Space_filling_model_packing_manager(const std::string& application_name, const std::string& specific_help)
  : m_dapp(application_name),
    m_specific_help(specific_help),
    m_forest_partners(NULL),
    m_alpha_complex(NULL),
    m_volume(NULL),
    m_model_classifier(NULL),
    m_structure_classifier(NULL),
    m_interface_builder(NULL),
    m_extra_interface_only(false)
{
}
  
template <class SpaceFillingModelPackingTraits>
T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
~T_Space_filling_model_packing_manager(void)
{
  if(this->m_forest_partners != NULL) delete this->m_forest_partners;
  if(this->m_alpha_complex != NULL) delete this->m_alpha_complex;
  if(this->m_volume != NULL) delete this->m_volume;
  if(this->m_model_classifier != NULL) delete this->m_model_classifier;
  if(this->m_structure_classifier != NULL) delete this->m_structure_classifier;
  if(this->m_interface_builder != NULL) delete this->m_interface_builder;
}

template <class SpaceFillingModelPackingTraits>
const typename SpaceFillingModelPackingTraits::PDB_file_loader& 
T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::get_file_loader(void)const
{
  return this->m_file_loader;
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost::program_options::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost::program_options::options_description interfaces_desc = 
      this->m_partners_options_description.get_description();
    interfaces_desc.add_options()
      ("extra-interfaces-only,E",boost::program_options::value<bool>(&this->m_extra_interface_only)->implicit_value(true)->default_value(false),"Compute only interfaces between partners with no common ancestor label");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(interfaces_desc);

      
    //xfc-september09: disabled for now
    //================================================================================


    //bands and slabs
    //      ("kshells,k",boost::program_options::value<unsigned int>(&Distance_list::k)->default_value(2),"kshells; default is -1 ie none")
    
    //("expr,E"  ,boost::program_options::value<std::vector<std::string> >(),"Ask Frederic Cazals")      
    //("resnum,R",boost::program_options::value<int>(),"residue number")
    
    //xfc-october09: redundant with previous option: disable
    //("no_water,W","do not load water")
    //================================================================================

    boost::program_options::variables_map vm;        
    
    
    boost::program_options::command_line_parser parser(argc,argv);
    parser.allow_unregistered().options(description);
    boost::program_options::parsed_options parsed=parser.run();
    boost::program_options::store(parsed, vm);
    boost::program_options::notify(vm); // recognized options
    std::vector<std::string> unknown_options=boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
    if (! unknown_options.empty() ){
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
    //~ std::vector<std::string> unrecognizedOptions =
    //~ po::collect_unrecognized(parsed.options, po::include_positional); 
    
    this->m_partners_options_description.set_partners(vm);
    
    if (this->m_dapp.is_help())
      {

	std::cout << "Space_filling_model_packing is an application to model interfaces within a macro-molecular assembly," << std::endl
		  << "at atomic or coarse grain resolution. The interface particles are reported," << std::endl
		  << "together with a number of geometric, topological and bio-physical statistics describing the interfaces." << std::endl 
		  << this->m_specific_help << std::endl
		  << "Copyright INRIA / Algorithms - Biology - Structure, 2009." << std::endl;
		  // << "Version "<< VERSION << std::endl << std::endl;
	std::cout << description << std::endl;
	exit(EXIT_SUCCESS);
      }
    std::string message;
    if(!this->m_dapp.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    if(!this->m_file_loader.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    if(!this->m_partners_options_description.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    
    //Construct output prefix for described options
    std::string prefix = "";
    prefix += this->m_partners_options_description.get_output_prefix();
    if(this->m_extra_interface_only)
      prefix += "_E";
    if(this->m_alpha != 0)
      {
	std::ostringstream alpha_oss;
	alpha_oss << this->m_alpha;
	std::string alpha = alpha_oss.str();
	int i = alpha.find_first_of('.');
	if(i != std::string::npos)
	  alpha = alpha.replace(i, 1, "_dot_");
	prefix += "_alpha_" + alpha;
      }
    this->m_dapp.add_output_prefix(this->m_file_loader.get_output_prefix());
    this->m_dapp.add_output_prefix(prefix);
    //Open log files here!
    this->m_dapp.open_log();

    if(this->m_dapp.verbose())
      {
	this->m_dapp.log() << "Running: ";
	for(unsigned i = 0; i < argc; i++)
	  this->m_dapp.log() << " " << argv[i];
	this->m_dapp.log() << std::endl << std::endl;    
      }
  }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::step_1_load_particles_from_PDB_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: " << this->m_dapp.get_step_name(1) << "..." << std::endl;

  this->m_dapp.start_timer();

  this->m_forest_partners = new typename SpaceFillingModelPackingTraits::Structure_classifier::Partner_labels_forest();

  bool ok = this->m_file_loader.build(this->m_partners_options_description.partners_begin(),
				      this->m_partners_options_description.partners_end());

  if(!ok)
    {
      std::cerr << "Error: Problem while parsing PDB file." <<std::endl;
      exit (EXIT_FAILURE);
    }

  if(this->m_dapp.verbose())
    {
      this->m_file_loader.statistics(this->m_dapp.log());
      this->m_dapp.log() << std::endl;  
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::step_2_build_alpha_complex(void)
{

  if(this->m_file_loader.get_data().empty())
    this->step_1_load_particles_from_PDB_file();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: " << this->m_dapp.get_step_name(2) << "..." << std::endl;

  this->m_dapp.start_timer();

  std::vector<typename SpaceFillingModelPackingTraits::Particle_traits::Atom> particles_ESBTL;
  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_particles_builder(this->m_file_loader.get_data()[i].
			      get_or_create_model(this->m_file_loader.get_model_number()),
			      std::back_inserter(particles_ESBTL));

  //the construction of the alpha-complex allows to take a regular
  //triangulation: this is due to a faster computation when
  //constructing the alpha-complex from an existing triangulation
  //(avoiding the iterative calculation of status of simplices)
  typename SpaceFillingModelPackingTraits::Triangulation T(particles_ESBTL.begin(), particles_ESBTL.end(), 
					   this->m_file_loader.get_radius_of_water_probe());
  
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new typename SpaceFillingModelPackingTraits::Alpha_complex(T, this->m_alpha);
  // //Default is REGULARIZED for Alpha_shape_3
  // this->m_alpha_complex->set_mode(SpaceFillingModelPackingTraits::Alpha_complex::GENERAL);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::step_3_build_interfaces(void)
{

  if(this->m_alpha_complex == NULL)
    this->step_2_build_alpha_complex();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: " << this->m_dapp.get_step_name(3) << "..." << std::endl;

  this->m_dapp.start_timer();

  if(this->m_model_classifier != NULL)
    delete this->m_model_classifier;
  this->m_model_classifier = 
    new typename SpaceFillingModelPackingTraits::Model_classifier(*this->m_alpha_complex);

  if(this->m_structure_classifier != NULL)
    delete this->m_structure_classifier;
  this->m_structure_classifier = 
    new typename SpaceFillingModelPackingTraits::Structure_classifier(*this->m_model_classifier);

  if(this->m_interface_builder != NULL)
    delete this->m_interface_builder;
  this->m_interface_builder = 
    new typename SpaceFillingModelPackingTraits::Interface_builder((*this->m_structure_classifier));

  for(typename SpaceFillingModelPackingTraits::Structure_classifier::Partner_labels_forest::Labels_iterator
	it = (*this->m_forest_partners).labels_begin(); it != (*this->m_forest_partners).labels_end(); it++)
    {
      typename SpaceFillingModelPackingTraits::Structure_classifier::Partner_labels_forest::Labels_iterator jt = it;
      jt++;
      for(; jt != (*this->m_forest_partners).labels_end(); jt++)
	{
	  if((*this->m_forest_partners).is_ancestor(*it, *jt) || (*this->m_forest_partners).is_ancestor(*jt, *it))
	    continue;
	  if(this->m_extra_interface_only)
	    {
	      typename SpaceFillingModelPackingTraits::Partner_label_traits::Label it_root = *it;
	      while(SpaceFillingModelPackingTraits::Partner_label_traits::get_parent_of(it_root) != it_root)
		it_root = SpaceFillingModelPackingTraits::Partner_label_traits::get_parent_of(it_root);
	      typename SpaceFillingModelPackingTraits::Partner_label_traits::Label jt_root = *jt;
	      while(SpaceFillingModelPackingTraits::Partner_label_traits::get_parent_of(jt_root) != jt_root)
		jt_root = SpaceFillingModelPackingTraits::Partner_label_traits::get_parent_of(jt_root);
	      if(it_root == jt_root)
		continue;
	    } 
	
	  this->m_interfaces.push_back((*this->m_interface_builder).get_tricolor_interface(*it, *jt, SpaceFillingModelPackingTraits::Mediator_label_traits::W_LABEL));
	}
    }


  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::step_4_build_shelling_forests(void)
{
  if(this->m_interface_builder == NULL)
    this->step_3_build_interfaces();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 4: " << this->m_dapp.get_step_name(4) << "..." << std::endl;

  this->m_dapp.start_timer();


  for(unsigned i = 0; i < this->m_interfaces.size(); i++)
    {
      this->m_shelling_forests.push_back(typename SpaceFillingModelPackingTraits::Shelling_forest());
      // std::cout << this->m_interfaces[i].get_number_of_particles() << std::endl;
      // this->m_shelling_forests.back().template build<typename SpaceFillingModelPackingTraits::Cell_complex_2_traits>(this->m_interfaces[i]);
    }
  
  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::step_5_build_volume(void)
{
  if(this->m_interface_builder == NULL)
    this->step_3_build_interfaces();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 5: " << this->m_dapp.get_step_name(5) << "..." << std::endl;

  this->m_dapp.start_timer();

  if(this->m_volume != NULL)
    delete this->m_volume;
  this->m_volume = new typename SpaceFillingModelPackingTraits::Union_of_balls_volume_3(*this->m_alpha_complex);


  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer(); 
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
write_XML_file(const typename SpaceFillingModelPackingTraits::Tricolor_interface& interface,
	       const typename SpaceFillingModelPackingTraits::Shelling_forest& shelling_forest,
	       typename SpaceFillingModelPackingTraits::Output_archive* xml)
{
  std::list<typename SpaceFillingModelPackingTraits::Serialized_output> particles_A;
  for(typename SpaceFillingModelPackingTraits::Tricolor_interface::Particles_of_label_iterator
	it = interface.particles_begin(interface.get_first_partner());
      it != interface.particles_end(interface.get_first_partner()); it++)
    particles_A.push_back(typename SpaceFillingModelPackingTraits::Serialized_output(*it, 1, this->m_volume->volume(*it)));
  std::string partner_A_name = 	"interface_atoms_" + SpaceFillingModelPackingTraits::Partner_label_traits::to_string(interface.get_first_partner());


  std::list<typename SpaceFillingModelPackingTraits::Serialized_output> particles_B;
  for(typename SpaceFillingModelPackingTraits::Tricolor_interface::Particles_of_label_iterator
	it = interface.particles_begin(interface.get_second_partner());
      it != interface.particles_end(interface.get_second_partner()); it++)
    particles_B.push_back(typename SpaceFillingModelPackingTraits::Serialized_output(*it, 1, this->m_volume->volume(*it)));
  std::string partner_B_name = 	"interface_atoms_" + SpaceFillingModelPackingTraits::Partner_label_traits::to_string(interface.get_second_partner());
  
  *xml << boost::serialization::make_nvp(partner_A_name.c_str(), particles_A);
  *xml << boost::serialization::make_nvp(partner_B_name.c_str(), particles_B);
}

template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::
write_XML_file(void)
{

  for(unsigned i = 0; i < this->m_interfaces.size(); i++)
    {

      std::string f_name = this->m_dapp.get_output_prefix() + "_" +
	SpaceFillingModelPackingTraits::Partner_label_traits::to_string(this->m_interfaces[i].get_first_partner()) + 
	SpaceFillingModelPackingTraits::Partner_label_traits::to_string(this->m_interfaces[i].get_second_partner()) + 
	SpaceFillingModelPackingTraits::Mediator_label_traits::to_string(this->m_interfaces[i].get_mediator()) +
	".xml";
      std::ofstream xml_out(f_name.c_str());
      typename SpaceFillingModelPackingTraits::Output_archive* xml = new typename SpaceFillingModelPackingTraits::Output_archive(xml_out);
      this->write_XML_file(this->m_interfaces[i], this->m_shelling_forests[i], xml);
	delete xml;
      xml_out.close();
    }
  
  
}

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelPackingTraits>
void T_Space_filling_model_packing_manager<SpaceFillingModelPackingTraits>::run_application(void)
{
  this->m_dapp.add_step_name("Loading atoms from the input PDB file");
  this->m_dapp.add_step_name("Building the alpha-complex of the input molecular structure");
  this->m_dapp.add_step_name("Building the tricolor interfaces");
  this->m_dapp.add_step_name("Building the shelling forests for each tricolor interface");
  this->m_dapp.add_step_name("Building the volume of the molecular structure");

  this->step_1_load_particles_from_PDB_file();
  this->step_2_build_alpha_complex();
  this->step_3_build_interfaces();
  this->step_4_build_shelling_forests();
  this->step_5_build_volume();

  this->write_XML_file();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.print_time_summary();
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

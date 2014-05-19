#ifndef _SPACE_FILLING_MODEL_INTERFACE_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_MANAGER_HPP_

/**
   \file Space_filling_model_interface_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.
   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_INTERFACE_STATISTICS_HPP_
#include "Space_filling_model_interface_statistics.hpp"
#endif

#ifndef _SPACE_FILLING_MODEL_INTERFACE_SERIALIZATION_HPP_
#include "Space_filling_model_interface_serialization.hpp"
#endif

//List of classes
template <class SpaceFillingModelInterfaceTraits> 
class T_Space_filling_model_interface_manager;


/**
   \addPackageComponent{Space_filling_model_interface, T_Space_filling_model_interface_manager
   , 
   Generic manager for Space_filling_model_interface.,  

   \tparam SpaceFillingModelInterfaceTraits Traits class defining
   the types used in Space_filling_model_interface (see
   T_Space_filling_model_interface_traits). 
   } 
*/
template <class SpaceFillingModelInterfaceTraits>
class T_Space_filling_model_interface_manager
{

  //Types

public:

  typedef T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                                  m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                                       m_specific_help;
  
  //! Alpha value of the alpha-complex.
  double                                                                            m_alpha;

  //! Level of information to dump in a VMD file.
  int                                                                               m_VMD_level;

  //! Threshold on the alpha value for dumping Voronoi faces and edges on VMD files.
  double                                                                            m_VMD_alpha_max;

  //! Tag checking that only the interfaces involving two labels with no common ancestor are computed.
  bool                                                                              m_extra_interface_only;

  //! Tag checking that the shelling diagram of the molecular interfaces are computed.
  bool                                                                              m_shelling_order;

  //! Tag checking that the buried surface areas of the different partners are computed.
  bool                                                                              m_is_bsa;

  //! Loader for PDB files.
  typename SpaceFillingModelInterfaceTraits::PDB_file_loader                        m_file_loader;

  //! Options specific to an application.
  typename SpaceFillingModelInterfaceTraits::Partners_options_description           m_partners_options_description;

  //! Hierarchical representation of the partners' labels.
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest* m_forest_partners;

  //! Hierarchical representation of the mediators' labels.
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest* m_forest_mediators;

  //! Build the particles (either atoms or pseudo-atoms) from a loaded PDB file.
  typename SpaceFillingModelInterfaceTraits::ESBTL_particles_builder                m_particles_builder;

  //! alpha-complex where each vertex is a particle of the loaded molecular structure.
  typename SpaceFillingModelInterfaceTraits::Alpha_complex*                         m_alpha_complex;

  //! Geometric classification of the particles and contacts in the alpha-complex.
  typename SpaceFillingModelInterfaceTraits::Model_classifier*                      m_model_classifier;

  //! Classification of the particles and contacts in the alpha-complex w.r.t their system's label.
  typename SpaceFillingModelInterfaceTraits::Structure_classifier*                  m_structure_classifier;

  //! Builder for the molecular interfaces involving two partners and possibly a mediator.
  typename SpaceFillingModelInterfaceTraits::Interface_builder*                     m_interface_builder;

  //! Computation of the Buried Surface Area of a partner in the molecular structure.
  typename SpaceFillingModelInterfaceTraits::Buried_surface_area*                   m_bsa;

  //! Index of an object in a VMD file.
  unsigned                                                                          m_VMD_mol_id;

  //! @}
  //! \name Constructors / Destructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_interface_manager(const std::string& application_name, const std::string& specific_help);

public:

  //! Destruct the labels' hierarchy, the alpha-complex, the classifiers, the itnerface builder, and the bsa builder..
  inline ~T_Space_filling_model_interface_manager(void);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  //! Access to the file loader.
  inline const typename SpaceFillingModelInterfaceTraits::PDB_file_loader& get_file_loader(void)const;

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

  //! Step 1: Construct the hierarchy of systems' labels from the one defined in the PartnerLabelsTraits and MediatorLabelsTraits classes.
  inline void construct_systems_labels_hierarchy(void);

  //! Step 2: Load the particles from the input PDB file.
  inline void load_particles_from_PDB_file(void);

  //! Step 3: Construct the 3D weighted alpha-complex of the input particles.
  inline void construct_geometric_model(void);

  //! Step 4: Classify the particles at the bicolor and mediated interfaces of the input molecular structure.
  inline void classify_molecular_structures(void);

  //! Step 5: Build all the molecular interfaces involving primitive systems' labels.
  inline void build_primitive_interfaces(void);

  //! Step 6: Construct all non-empty hierarchical interfaces and access to statistics over them.
  inline void access_interfaces_and_statistics(void);
    
  //! Run all the algorithms from Step 1 to Step 6.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
private:
    
  //! Print the buried surface area corresponding to the input label.
  inline void print_bsa_statistics(typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label);
    
  //! Print high level statistics over the input molecular interface.
  template <class Interface>
  inline void print_interface_particles_statistics(const Interface& interface);
  
  //! Serialize in a xml archive the statistics and the content of the input bicolor interface.
  inline void write_xml_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi, 
			     boost::archive::xml_oarchive* xml)const;
  
  //! Serialize in a xml archive the statistics and the content of the input mediated interface.
  inline void write_xml_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			     boost::archive::xml_oarchive* xml)const;
  
  //! Serialize in a xml archive the statistics and the content of the input tricolor interface.
  inline void write_xml_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			     boost::archive::xml_oarchive* xml)const;
  
  //! Write in a VMD file the header for a new VMD object.
  inline void prepare_VMD_molecule(const std::string& mol_name, 
				   const std::string& vmd_name, 
				   const std::string& color, 
				   bool mol_off,
				   std::ostream& out);
  
  //! Write in a VMD file the contacts and the boundary of a bicolor interface.
  template <class BicolorInterface>
  inline void write_VMD_bicolor(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				const BicolorInterface& bi,
				std::ostream& out);
  
  //! Write in a VMD file the contacts and the boundary of a mediated interface.
  template <class MediatedInterface>
  inline void write_VMD_mediated(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				 const MediatedInterface& mi,
				 std::ostream& out);
  
  //! Write in a VMD file the contacts and the boundary of a tricolor interface.
  template <class TricolorInterface>
  inline void write_VMD_tricolor(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				 const TricolorInterface& ti,
				 std::ostream& out);
  
  //! Write in a VMD file the shelling diagram corresponding to a tricolor interface.
  template <class TricolorInterface, class ShellingOrderForest>
  inline void write_VMD_shelling_order(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
				       const TricolorInterface& ti,
				       ShellingOrderForest& so,
				       std::ostream& out);

  //! Write in a VMD file the input tricolor interface with the minimal VMD information level.
  inline void write_VMD_file_0(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
			       const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			       std::ostream& out);

  //! Write in a VMD file the three input interfaces with the median VMD information level.
  inline void write_VMD_file_1(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			       const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi, 
			       const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			       const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			       std::ostream& out);

  //! Write in a VMD file the three input interfaces with the maximal VMD information level.
  inline void write_VMD_file_2(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			       const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi, 
			       const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			       const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			       std::ostream& out);
    
public:
    
  //! Print high level statistics on the systems' labels.
  inline void print_systems_labels_hierarchy_statistics(void);

  //! Print high level statistics on the alpha-complex.
  inline void print_geometric_model_statistics(void);

  //! Print high level statistics on the geometric and structure classifiers.
  inline void print_classifier_statistics(void);
    
  //! Print the buried surface areas of all the partners in the molecular complex.
  inline void print_bsa_statistics(void);

  //! Print high level statistics on the input bicolor interface.
  inline void print_bicolor_interface_statistics
  (const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi);
    
  //! Print high level statistics on the input mediated interface.
  inline void print_mediated_interface_statistics
  (const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi);
    
  //! Print high level statistics on the input tricolor interface.
  inline void print_tricolor_interface_statistics
  (const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti);

  //! Print high level statistics on the input shelling diagram of a tricolor interface.
  inline void print_shelling_order_statistics
  (const typename SpaceFillingModelInterfaceTraits::Shelling_forest& shelling_order);
  
  //! Write in a xml archive the statistics and contacts of the three input interfaces.
  inline void write_xml_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi, 
			     const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			     const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			     boost::archive::xml_oarchive* xml);
  
  //! Write in a VMD file the three input interfaces.
  inline void write_VMD_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
			     const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			     const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			     std::ostream& out); 
  
  //! Write in a VMD file the three input interfaces and the input shelling diagram.
  inline void write_VMD_file(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
			     const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
			     const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi, 
			     const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
			     typename SpaceFillingModelInterfaceTraits::Shelling_forest& so,
			     std::ostream& out); 

  //! @}
  
};//end class T_Space_filling_model_interface_manager
  
//Implementation
  
template <class SpaceFillingModelInterfaceTraits>
T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::
T_Space_filling_model_interface_manager(const std::string& application_name, const std::string& specific_help)
  : m_dapp(application_name),
    m_specific_help(specific_help),
    m_VMD_mol_id(0),
    m_VMD_level(-1),
    m_forest_partners(NULL),
    m_forest_mediators(NULL),
    m_alpha_complex(NULL),
    m_model_classifier(NULL),
    m_structure_classifier(NULL),
    m_interface_builder(NULL),
    m_extra_interface_only(false),
    m_shelling_order(false),
    m_is_bsa(false),
    m_bsa(NULL)
{
}
  
template <class SpaceFillingModelInterfaceTraits>
T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::
~T_Space_filling_model_interface_manager(void)
{
  if(this->m_forest_partners != NULL) delete this->m_forest_partners;
  if(this->m_forest_mediators != NULL) delete this->m_forest_mediators;
  if(this->m_alpha_complex != NULL) delete this->m_alpha_complex;
  if(this->m_model_classifier != NULL) delete this->m_model_classifier;
  if(this->m_structure_classifier != NULL) delete this->m_structure_classifier;
  if(this->m_interface_builder != NULL) delete this->m_interface_builder;
  if(this->m_bsa != NULL) delete this->m_bsa;
}

template <class SpaceFillingModelInterfaceTraits>
const typename SpaceFillingModelInterfaceTraits::PDB_file_loader& 
T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::get_file_loader(void)const
{
  return this->m_file_loader;
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost::program_options::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost::program_options::options_description interfaces_desc = 
      this->m_partners_options_description.get_description();
    interfaces_desc.add_options()
      ("extra-interfaces-only,E",boost::program_options::value<bool>(&this->m_extra_interface_only)->implicit_value(true)->default_value(false),"Compute only interfaces between partners with no common ancestor label")
      ("shelling-order,S",boost::program_options::value<bool>(&this->m_shelling_order)->implicit_value(true)->default_value(false),"Compute the shelling order of the tricolor interfaces")
    ("buried-surface-area",boost::program_options::value<bool>(&this->m_is_bsa)->implicit_value(true)->default_value(false),"Compute the buried surface areas for each CC of interfaces");

    boost::program_options::options_description visual_desc("VMD");
    visual_desc.add_options()
      ("VMD-level,V",boost::program_options::value<int>( &this->m_VMD_level)->default_value(0),"level for the VMD output:\n 0: only tricolor (default)\n 1: all interfaces\n 2: connected components.")
      ("VMD-alpha-max",boost::program_options::value<double>( &this->m_VMD_alpha_max)->default_value(-1),"Value to chop off Voronoi facets for visualization; if used, recommendation is 25. (Advanced.)");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(interfaces_desc).
      add(visual_desc);

      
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

	std::cout << "Space_filling_model_interface is an application to model interfaces within a macro-molecular assembly," << std::endl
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
    if(this->m_shelling_order)
      prefix += "_S";
    if(this->m_VMD_level > 0)
      {
	std::ostringstream vmd_oss;
	vmd_oss << this->m_VMD_level;
	prefix += "_V_" + vmd_oss.str();
      }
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
    if(this->m_is_bsa)
      {
	prefix += "_buried_surface_area_";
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



//-------------------------------------------------------------------
//-- Functions of general interest
//-------------------------------------------------------------------

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_xml_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 boost::archive::xml_oarchive* xml)const
{
  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_second_partner()).c_str();
  std::string interface_str = first_partner_str + second_partner_str + "_interface";
  std::string output_str = interface_str + "_output";
  T_Space_filling_model_interface_bicolor_serialization<SpaceFillingModelInterfaceTraits> bis(bi, A);
  *xml << boost::serialization::make_nvp(output_str.c_str(), bis);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_xml_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 boost::archive::xml_oarchive* xml)const
{
  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner()).c_str();
  std::string mediator_str = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator()).c_str();
  
  std::string interface_str = 
    first_partner_str + mediator_str + "-" + second_partner_str + mediator_str  + "_interface";
  
  std::string output_str = interface_str + "_output";
  T_Space_filling_model_interface_mediated_serialization<SpaceFillingModelInterfaceTraits> mis(mi, A);
  *xml << boost::serialization::make_nvp(output_str.c_str(), mis);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_xml_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 boost::archive::xml_oarchive* xml)const
{
  std::string first_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner()).c_str();
  std::string second_partner_str = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner()).c_str();
  std::string mediator_str = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(ti.get_mediator()).c_str();

  std::string interface_str = 
    first_partner_str + second_partner_str + mediator_str  + "_interface";

  std::string output_str = interface_str + "_output";
  T_Space_filling_model_interface_tricolor_serialization<SpaceFillingModelInterfaceTraits> tis(ti, A);
  *xml << boost::serialization::make_nvp(output_str.c_str(), tis);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_xml_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 boost::archive::xml_oarchive* xml)
{
  assert(xml != NULL);

  // *xml << boost::serialization::make_nvp("Geometric_model", A);

  if(!bi.is_empty())
    this->write_xml_file(A, bi, xml);
  if(!mi.is_empty())
    this->write_xml_file(A, mi, xml);
  if(!ti.is_empty())
    this->write_xml_file(A, ti, xml);
  
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::prepare_VMD_molecule(const std::string& mol_name, 
							      const std::string& vmd_name, 
							      const std::string& color, 
							      bool mol_off,
							      std::ostream& out)
{
  out << "mol new" << std::endl;
  out << "mol delrep 0 top" << std::endl;
  out << "mol rename top {" + mol_name + "}" << std::endl;
  out << "set " + vmd_name + " [molinfo top]" << std::endl;
  out << "set molid(" + boost::lexical_cast<std::string>(this->m_VMD_mol_id) + ") $" + vmd_name + "" << std::endl;
  out << "graphics $" + vmd_name + " color " + color + "" << std::endl;
  if (mol_off) 
    out << "mol off $" + vmd_name + "" << std::endl;
  out << std::endl;
  this->m_VMD_mol_id++;
}

template <class SpaceFillingModelInterfaceTraits>
template <class BicolorInterface>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_bicolor
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const BicolorInterface& bi,
 std::ostream& out)
{
  std::string name_1 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_first_partner()); 
  std::string name_2 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_second_partner()); 
  std::string interf_name = name_1 + name_2;
  this->prepare_VMD_molecule(interf_name + ": particles " + name_1, "bip" + name_1, "0", false, out);
  A.print_VMD_vertices(bi.particles_begin(bi.get_first_partner()),
		       bi.particles_end(bi.get_first_partner()),
		       out);

  this->prepare_VMD_molecule(interf_name + ": particles " + name_2, "bip" + name_2, "1", false, out);
  A.print_VMD_vertices(bi.particles_begin(bi.get_second_partner()),
		       bi.particles_end(bi.get_second_partner()),
		       out);
  
  this->prepare_VMD_molecule(interf_name + ": Voronoi surface", "bic" + interf_name, "3", false, out);
  for(typename BicolorInterface::Contacts_iterator
	it = bi.contacts_begin(); it != bi.contacts_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j;
      A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
      if(this->m_VMD_alpha_max < 0)
	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), out);
      else
      	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), this->m_VMD_alpha_max, out);
    }

  this->prepare_VMD_molecule(interf_name + ": Voronoi frontiers", "bif" + interf_name, "8", false, out);
  for(typename BicolorInterface::Frontier_iterator
	it = bi.frontier_begin(); it != bi.frontier_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      if(this->m_VMD_alpha_max < 0)
	{
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
				   SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
	}
      else
      	if(A.classify(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      		      this->m_VMD_alpha_max) == SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR)
      	  {
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      				     SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
      	  }
    }
}

template <class SpaceFillingModelInterfaceTraits>
template <class MediatedInterface>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_mediated
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const MediatedInterface& mi,
 std::ostream& out)
{
  std::string name_1 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner()); 
  std::string name_2 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner()); 
  std::string name_m = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator()); 
  std::string interf_name = name_1 + name_m + name_2 + name_m;
  this->prepare_VMD_molecule(interf_name + ": particles " + name_1, "mip" + name_1, "0", false, out);
  A.print_VMD_vertices(mi.particles_begin(mi.get_first_partner()),
		       mi.particles_end(mi.get_first_partner()),
		       out);

  this->prepare_VMD_molecule(interf_name + ": particles " + name_2, "mip" + name_2, "1", false, out);
  A.print_VMD_vertices(mi.particles_begin(mi.get_second_partner()),
		       mi.particles_end(mi.get_second_partner()),
		       out);

  this->prepare_VMD_molecule(interf_name + ": particles " + name_m, "mip" + name_m, "2", false, out);
  A.print_VMD_vertices(mi.particles_begin(mi.get_mediator()),
		       mi.particles_end(mi.get_mediator()),
		       out);
  
  this->prepare_VMD_molecule(interf_name + ": Voronoi surface", "mic" + interf_name, "3", false, out);
  for(typename MediatedInterface::Contacts_iterator
	it = mi.contacts_begin(); it != mi.contacts_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j;
      A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
      if(this->m_VMD_alpha_max < 0)
	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), out);
      else
      	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), this->m_VMD_alpha_max, out);
    }

  this->prepare_VMD_molecule(interf_name + ": Voronoi frontiers", "mif" + interf_name, "8", false, out);
  for(typename MediatedInterface::Frontier_iterator
	it = mi.frontier_begin(); it != mi.frontier_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      if(this->m_VMD_alpha_max < 0)
	{
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
				   SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
	}
      else
      	if(A.classify(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      		      this->m_VMD_alpha_max) == SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR)
      	  {
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      				     SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
      	  }
    }
}

template <class SpaceFillingModelInterfaceTraits>
template <class TricolorInterface>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_tricolor
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const TricolorInterface& ti,
 std::ostream& out)
{
  std::string name_1 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner()); 
  std::string name_2 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner()); 
  std::string name_m = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(ti.get_mediator()); 
  std::string interf_name = name_1 + name_2 + name_m;
  this->prepare_VMD_molecule(interf_name + ": particles " + name_1, "trip" + name_1, "0", false, out);
  A.print_VMD_vertices(ti.particles_begin(ti.get_first_partner()),
		       ti.particles_end(ti.get_first_partner()),
		       out);

  this->prepare_VMD_molecule(interf_name + ": particles " + name_2, "trip" + name_2, "1", false, out);
  A.print_VMD_vertices(ti.particles_begin(ti.get_second_partner()),
		      ti.particles_end(ti.get_second_partner()),
		      out);

  this->prepare_VMD_molecule(interf_name + ": particles " + name_m, "trip" + name_m, "2", false, out);
  A.print_VMD_vertices(ti.particles_begin(ti.get_mediator()),
		       ti.particles_end(ti.get_mediator()),
		       out);
  
  this->prepare_VMD_molecule(interf_name + ": Voronoi surface", "tric" + interf_name, "3", false, out);
  for(typename TricolorInterface::Contacts_iterator
	it = ti.contacts_begin(); it != ti.contacts_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j;
      A.is_edge((*it).get<0>(), (*it).get<1>(), c, i, j);
      if(this->m_VMD_alpha_max < 0)
	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), out);
      else
      	A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), this->m_VMD_alpha_max, out);
    }

  this->prepare_VMD_molecule(interf_name + ": Voronoi frontiers", "trif" + interf_name, "8", false, out);
  for(typename TricolorInterface::Frontier_iterator
	it = ti.frontier_begin(); it != ti.frontier_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
      int i, j, k;
      A.is_facet((*it).get<0>(), (*it).get<1>(), (*it).get<2>(), c, i, j, k);
      if(this->m_VMD_alpha_max < 0)
	{
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
				   SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
	  A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
	}
      else
      	if(A.classify(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      		      this->m_VMD_alpha_max) == SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR)
      	  {
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k),
      				     SpaceFillingModelInterfaceTraits::Alpha_complex::EXTERIOR, out);
      	    A.print_VMD_Voronoi_edge(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet(c, 6 - i - j - k), out);
      	  }
    }
}


template <class SpaceFillingModelInterfaceTraits>
template <class TricolorInterface, class ShellingOrderForest>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_shelling_order
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const TricolorInterface& ti,
 ShellingOrderForest& so,
 std::ostream& out)
{
  std::string name_1 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner()); 
  std::string name_2 = SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner()); 
  std::string name_m = SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(ti.get_mediator()); 
  std::string interf_name = name_1 + name_2 + name_m;

  this->prepare_VMD_molecule(interf_name + ": SO ", "so", "0", false, out);
  for(unsigned order = 1; order <= so.get_maximal_shelling_order(); order++)
    {
      if(so.get_number_of_cells_of_shelling_order(order) == 0)
	continue;
      switch(order)
	{
	case 1 : out << "graphics $so color purple" << std::endl; break;
	case 2 : out << "graphics $so color blue" << std::endl; break;
	case 3 : out << "graphics $so color iceblue" << std::endl; break;
	case 4 : out << "graphics $so color cyan" << std::endl; break;
	case 5 : out << "graphics $so color green" << std::endl; break;
	case 6 : out << "graphics $so color yellow" << std::endl; break;
	case 7 : out << "graphics $so color orange" << std::endl; break;
	case 8 : out << "graphics $so color red" << std::endl; break;
	case 9 : out << "graphics $so color red2" << std::endl; break;
	case 10 : out << "graphics $so color red3" << std::endl; break;
	default : out << "graphics $so color silver" << std::endl; break;
	}
      for(typename ShellingOrderForest::Shells_of_same_order_iterator 
	    it = so.shells_of_same_order_begin(order); it != so.shells_of_same_order_end(order);
	  it++)
	for(typename ShellingOrderForest::Cells_of_shell_iterator 
	      jt = so.cells_begin(*it); jt != so.cells_end(*it);
	    jt++)
	  {
	    typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle c;
	    int i, j;
	    A.is_edge((*jt).contact.get<0>(), (*jt).contact.get<1>(), c, i, j);
	    if(this->m_VMD_alpha_max < 0)
	      A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), out);
	    else
	      A.print_VMD_Voronoi_facet(typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge(c, i, j), this->m_VMD_alpha_max, out);
	  }
    }

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_file_0
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 std::ostream& out)
{
  if(!ti.is_empty())
    this->write_VMD_tricolor(A, ti, out);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_file_1
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 std::ostream& out)
{
  if(!bi.is_empty())
    this->write_VMD_bicolor(A, bi, out);
  if(!mi.is_empty())
    this->write_VMD_mediated(A, mi, out);
  if(!ti.is_empty())
    this->write_VMD_tricolor(A, ti, out);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_file_2
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A, 
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 std::ostream& out)
{
  if(!bi.is_empty())
    for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Connected_components_iterator
	  it = bi.connected_components_begin(); it != bi.connected_components_end(); it++)
      this->write_VMD_bicolor(A, *it, out);
  if(!mi.is_empty())
    for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	  it = mi.connected_components_begin(); it != mi.connected_components_end(); it++)
      this->write_VMD_mediated(A, *it, out);
  if(!ti.is_empty())
    for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	  it = ti.connected_components_begin(); it != ti.connected_components_end(); it++)
      this->write_VMD_tricolor(A, *it, out);
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 std::ostream& out)
{
  if(this->m_VMD_level < 0)
    return;

  switch(this->m_VMD_level)
    {
    case 0 : this->write_VMD_file_0(A, ti, out); break;
    case 1 : this->write_VMD_file_1(A, bi, mi, ti, out); break;
    case 2 : this->write_VMD_file_2(A, bi, mi, ti, out); break;
    }
       
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::write_VMD_file
(const typename SpaceFillingModelInterfaceTraits::Alpha_complex& A,
 const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi,
 const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi,
 const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti,
 typename SpaceFillingModelInterfaceTraits::Shelling_forest& so,
 std::ostream& out)
{
  if(this->m_VMD_level < 0)
    return;

  switch(this->m_VMD_level)
    {
    case 0 : this->write_VMD_file_0(A, ti, out); break;
    case 1 : this->write_VMD_file_1(A, bi, mi, ti, out); break;
    case 2 : this->write_VMD_file_2(A, bi, mi, ti, out); break;
    }

  if(so.get_maximal_shelling_order() > 0)
    this->write_VMD_shelling_order(A, ti, so, out);
       
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::construct_systems_labels_hierarchy(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Step 1: Constructing the hierarchy of system's labels..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_forest_partners != NULL)
    delete this->m_forest_partners;
  this->m_forest_partners = new typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest();

  if(this->m_forest_mediators != NULL)
    delete this->m_forest_mediators;
  this->m_forest_mediators = new typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest();

  if(this->m_dapp.verbose())
    this->print_systems_labels_hierarchy_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::load_particles_from_PDB_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: Loading and parsing the PDB file..."<< std::endl;
  this->m_dapp.start_timer();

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

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::construct_geometric_model(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: Constructing the geometric model of molecular structures..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->load_particles_from_PDB_file();

  std::vector<typename SpaceFillingModelInterfaceTraits::Particle_traits::Atom> particles_ESBTL;
  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_particles_builder(this->m_file_loader.get_data()[i].
			      get_or_create_model(this->m_file_loader.get_model_number()),
			      std::back_inserter(particles_ESBTL));

  //the construction of the alpha-complex allows to take a regular
  //triangulation: this is due to a faster computation when
  //constructing the alpha-complex from an existing triangulation
  //(avoiding the iterative calculation of status of simplices)
  typename SpaceFillingModelInterfaceTraits::Triangulation T(particles_ESBTL.begin(), particles_ESBTL.end(), 
					   this->m_file_loader.get_radius_of_water_probe());
  
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new typename SpaceFillingModelInterfaceTraits::Alpha_complex(T, this->m_alpha);
  //Default is REGULARIZED for Alpha_shape_3
  this->m_alpha_complex->set_mode(SpaceFillingModelInterfaceTraits::Alpha_complex::GENERAL);

  if(this->m_dapp.verbose())
    this->print_geometric_model_statistics();

  if(this->m_dapp.verbose())
    if(this->m_is_bsa)
      this->print_bsa_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::classify_molecular_structures(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 4: Classifying the molecular structures..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_alpha_complex == NULL)
    this->construct_geometric_model();

  if(this->m_model_classifier != NULL)
    delete this->m_model_classifier;
  this->m_model_classifier = 
    new typename SpaceFillingModelInterfaceTraits::Model_classifier(*this->m_alpha_complex);
  if(this->m_structure_classifier != NULL)
    delete this->m_structure_classifier;
  this->m_structure_classifier = 
    new typename SpaceFillingModelInterfaceTraits::Structure_classifier(*this->m_model_classifier);

  if(this->m_dapp.verbose())
    this->print_classifier_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::build_primitive_interfaces(void)
{

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 5: Building the primitives interfaces..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_structure_classifier == NULL)
    this->classify_molecular_structures();

  if(this->m_interface_builder != NULL)
    delete this->m_interface_builder;

  this->m_interface_builder = 
    new typename SpaceFillingModelInterfaceTraits::Interface_builder((*this->m_structure_classifier));

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::access_interfaces_and_statistics(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 6: Accessing interfaces and statistics"<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_interface_builder == NULL)
    this->build_primitive_interfaces();


  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest::Labels_iterator
	it = (*this->m_forest_partners).labels_begin(); it != (*this->m_forest_partners).labels_end(); it++)
    {
      typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest::Labels_iterator jt = it;
      jt++;
      for(; jt != (*this->m_forest_partners).labels_end(); jt++)
	{
	  if((*this->m_forest_partners).is_ancestor(*it, *jt) || (*this->m_forest_partners).is_ancestor(*jt, *it))
	    continue;

	  if(this->m_extra_interface_only)
	    {
	      typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label it_root = *it;
	      while(SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(it_root) != it_root)
		it_root = SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(it_root);
	      typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label jt_root = *jt;
	      while(SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(jt_root) != jt_root)
		jt_root = SpaceFillingModelInterfaceTraits::Partner_label_traits::get_parent_of(jt_root);
	      if(it_root == jt_root)
		continue;
	    } 

	  typename SpaceFillingModelInterfaceTraits::Bicolor_interface 
	    bi = (*this->m_interface_builder).get_bicolor_interface(*it, *jt);
	  if(bi.is_empty())
	    if(this->m_dapp.verbose())
	      this->m_dapp.log()  << std::endl << "No "
				  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it)
				  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*jt) << " interface." << std::endl;
	  
	  std::vector<typename SpaceFillingModelInterfaceTraits::Mediated_interface> mediated_interfaces;
	  std::vector<typename SpaceFillingModelInterfaceTraits::Tricolor_interface> tricolor_interfaces;
	  bool is_not_empty_interface = !bi.is_empty();
	  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest::Labels_iterator
		kt = (*this->m_forest_mediators).labels_begin(); kt != (*this->m_forest_mediators).labels_end(); kt++)
	    {
	      mediated_interfaces.push_back((*this->m_interface_builder).get_mediated_interface(*it, *jt, *kt));
	      tricolor_interfaces.push_back((*this->m_interface_builder).get_tricolor_interface(*it, *jt, *kt));
	      if(this->m_structure_classifier->get_number_of_contacts_at_interface(*it, *jt, *kt) == 0)
		{
		  if(this->m_dapp.verbose())
		    this->m_dapp.log() << std::endl << "No "
				       << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it)
				       << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(*kt) << "-"
				       << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*jt)
				       << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(*kt) << " interface." << std::endl;
		}
	      else
		is_not_empty_interface = true;		
	    }
	      
	  
	  if(!is_not_empty_interface)
	    continue;
 
	  if(!bi.is_empty())
	    this->print_bicolor_interface_statistics(bi);
	  
	  for(unsigned i = 0; i < mediated_interfaces.size(); i++)
	    if(!mediated_interfaces[i].is_empty())
	      {
		this->print_mediated_interface_statistics(mediated_interfaces[i]);
		if(!bi.is_empty())
		  this->print_tricolor_interface_statistics(tricolor_interfaces[i]);
	      }
	    

	  std::string f_name = this->m_dapp.get_output_prefix() + "_" +
	    SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it) + 
	    SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*jt);


	  if(this->m_dapp.verbose())
	    this->m_dapp.log() << std::endl << "Write particles in PDB file..."<< std::endl;
	  std::string f_name_pdb = f_name + "-interfaces.pdb";
	  std::ofstream pdb_out(f_name_pdb.c_str());
	  for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Particles_of_label_iterator 
		pit = bi.particles_begin(*it); pit != bi.particles_end(*it); pit++)
	    pdb_out << (*pit)->to_pdb() << std::endl;
	  for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Particles_of_label_iterator 
		pit = bi.particles_begin(*jt); pit != bi.particles_end(*jt); pit++)
	    pdb_out << (*pit)->to_pdb() << std::endl;
	  for(unsigned i = 0; i < mediated_interfaces.size(); i++)
	    if(!mediated_interfaces[i].is_empty())
	      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Particles_of_label_iterator 
		    pit = mediated_interfaces[i].particles_begin(mediated_interfaces[i].get_mediator()); 
		  pit != mediated_interfaces[i].particles_end(mediated_interfaces[i].get_mediator()); pit++)
		pdb_out << (*pit)->to_pdb() << std::endl;
	  pdb_out.close();
	    

	  std::string f_name_xml = f_name + "-interfaces.xml";
	  if(this->m_dapp.verbose())
	    this->m_dapp.log() << std::endl << "Write XML file..."<< std::endl;
	  std::ofstream xml_out(f_name_xml.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);
	  for(unsigned i = 0; i < mediated_interfaces.size(); i++)
	    {
	      if(this->m_is_bsa)
		{
		  if(this->m_bsa == NULL)
		    this->m_bsa = new typename SpaceFillingModelInterfaceTraits::Buried_surface_area(this->m_alpha_complex->finite_vertices_begin(),
												     this->m_alpha_complex->finite_vertices_end(),
												     this->m_file_loader.get_radius_of_water_probe(),
												     this->m_alpha);
		  double d = CGAL::to_double((*this->m_bsa)(bi.get_first_partner()));
		  *xml << boost::serialization::make_nvp("buried_surface_area_first_partner", d);
		  d = CGAL::to_double((*this->m_bsa)(bi.get_second_partner()));
		  *xml << boost::serialization::make_nvp("buried_surface_area_second_partner", d);
		}
	      if(bi.is_empty())
		this->write_xml_file(*this->m_alpha_complex, mediated_interfaces[i], xml);
	      else
		this->write_xml_file(*this->m_alpha_complex, bi, mediated_interfaces[i], tricolor_interfaces[i], xml);
	    }
	  delete xml;
	  xml_out.close();

	  std::string f_name_vmd = f_name + "-interfaces.vmd";
	  std::ofstream vmd_out(f_name_vmd.c_str());
	  if(this->m_dapp.verbose())
	    this->m_dapp.log() << std::endl << "Write VMD file..."<< std::endl;
	  for(unsigned i = 0; i < tricolor_interfaces.size(); i++)
	    if(!tricolor_interfaces[i].is_empty())
	      if(this->m_shelling_order)
		{
		  std::string f_name_dot = f_name + SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(tricolor_interfaces[i].get_mediator()) + "-shelling-order.dot";
		  std::string f_name_so_xml = f_name + SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(tricolor_interfaces[i].get_mediator()) + "-shelling-order.xml";
		  std::ofstream dot_out(f_name_dot.c_str());
		  std::ofstream so_xml_out(f_name_so_xml.c_str());
		  boost::archive::xml_oarchive* so_xml = new boost::archive::xml_oarchive(so_xml_out);
		  typename SpaceFillingModelInterfaceTraits::Shelling_forest shelling_order;
		  shelling_order.template build<typename SpaceFillingModelInterfaceTraits::Cell_complex_2_traits>(tricolor_interfaces[i]);
		  if(this->m_dapp.verbose())
		    this->print_shelling_order_statistics(shelling_order);
		  shelling_order.print(dot_out);
		  if(this->m_dapp.verbose())
		    this->m_dapp.log()<< "Write shelling order contacts in xml file..."<< std::endl;
		  std::ostringstream oss;
		  oss << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it) 
		      << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*jt) 
		      << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(tricolor_interfaces[i].get_mediator())
		      << "_shelling_orders";
		  *so_xml <<  boost::serialization::make_nvp(oss.str().c_str(), shelling_order);
		  this->write_VMD_file(*this->m_alpha_complex, bi, mediated_interfaces[i], tricolor_interfaces[i], shelling_order, vmd_out);

		  delete so_xml;
		  so_xml_out.close();
		  dot_out.close();
		}
	      else
		this->write_VMD_file(*this->m_alpha_complex, bi, mediated_interfaces[i], tricolor_interfaces[i], vmd_out);
	      
	  vmd_out.close();
	}//end iterate second partner
    }//end iterate first partner

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer(); 
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_systems_labels_hierarchy_statistics(void)
{
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest p_forest;
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest m_forest;

  this->m_dapp.log() << "List of primitive partners: ";
  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest::Primitive_labels_iterator
	it = p_forest.primitive_labels_begin(); it != p_forest.primitive_labels_end(); it++)
    this->m_dapp.log() << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it) << " ";
  this->m_dapp.log() << std::endl;

  this->m_dapp.log() << "List of primitive mediators: ";
  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest::Primitive_labels_iterator
	it = m_forest.primitive_labels_begin(); it != m_forest.primitive_labels_end(); it++)
    this->m_dapp.log() << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(*it) << " ";
  this->m_dapp.log() << std::endl;
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_geometric_model_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the alpha-complex..."<< std::endl;
  std::vector<typename SpaceFillingModelInterfaceTraits::Alpha_complex::Vertex_handle> vertices;
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelInterfaceTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelInterfaceTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelInterfaceTraits::Alpha_complex::Edge> edges;
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelInterfaceTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelInterfaceTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelInterfaceTraits::Alpha_complex::Facet> facets;
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelInterfaceTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelInterfaceTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelInterfaceTraits::Alpha_complex::Cell_handle> cells;
  this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), SpaceFillingModelInterfaceTraits::Alpha_complex::INTERIOR);
  boost::tuple<unsigned, unsigned, unsigned> 
    Betti = typename SpaceFillingModelInterfaceTraits::Get_Betti_numbers()(*this->m_alpha_complex);

  this->m_dapp.log() << "-- number of finite simplices in the triangulation (from vertices to tetrahedra): "
		    << this->m_alpha_complex->number_of_vertices() << " "
		    << this->m_alpha_complex->number_of_finite_edges() << " "
		    << this->m_alpha_complex->number_of_finite_facets() << " "
		    << this->m_alpha_complex->number_of_finite_cells() << std::endl;
  this->m_dapp.log() << "-- number of finite simplices in the alpha-complex (from vertices to tetrahedra): "
		    << vertices.size() << " "
		    << edges.size() << " "
		    << facets.size() << " "
		    << cells.size() << std::endl;
  this->m_dapp.log() << "-- Betti numbers (0, 1, 2): "
		    << Betti.get<0>() << " "
		    << Betti.get<1>() << " "
		    << Betti.get<2>() << std::endl;
  this->m_dapp.log() << "-- Euler characteristic: " << ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>()) << std::endl;

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_classifier_statistics(void)
{
  assert(this->m_structure_classifier != NULL);

  this->m_dapp.log() << "-- number of particles for partners: " << std::endl;
  unsigned nb_particles = 0;
  this->m_dapp.log() << "-- --";
  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest::Labels_iterator
	it = (*this->m_forest_partners).labels_begin(); it != (*this->m_forest_partners).labels_end(); it++)
    {
      if((*this->m_forest_partners).is_primitive_label(*it))
	nb_particles += (*this->m_structure_classifier).get_number_of_particles(*it);
      this->m_dapp.log() << " (" << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(*it) << ", "
			 << (*this->m_structure_classifier).get_number_of_particles(*it) << ")";
    }
  this->m_dapp.log() << std::endl << "-- -- Total: " << nb_particles << std::endl;

  this->m_dapp.log() << "-- number of particles for mediators: " << std::endl;
  nb_particles = 0;
  this->m_dapp.log() << "-- --";
  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest::Labels_iterator
	it = (*this->m_forest_mediators).labels_begin(); it != (*this->m_forest_mediators).labels_end(); it++)
    {
      if((*this->m_forest_mediators).is_primitive_label(*it))
	nb_particles += (*this->m_structure_classifier).get_number_of_particles(*it);
      this->m_dapp.log() << " (" << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(*it) << ", "
			<< (*this->m_structure_classifier).get_number_of_particles(*it) << ")";
    }

  this->m_dapp.log() << std::endl << "-- -- Total: " << nb_particles << std::endl;
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_bsa_statistics
(typename SpaceFillingModelInterfaceTraits::Partner_label_traits::Label label)
{
  this->m_dapp.log() << "-- Buried Surface Area of " 
   		     << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(label) 
   		     << " (in squared Angstrom): " << CGAL::to_double((*this->m_bsa)(label)) << std::endl;
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_bsa_statistics
(void)
{
  if(this->m_bsa == NULL)
    this->m_bsa = new typename SpaceFillingModelInterfaceTraits::Buried_surface_area(this->m_alpha_complex->finite_vertices_begin(),
										     this->m_alpha_complex->finite_vertices_end(),
										     this->m_file_loader.get_radius_of_water_probe(),
										     this->m_alpha);

  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest p_forest;
  typename SpaceFillingModelInterfaceTraits::Structure_classifier::Mediator_labels_forest m_forest;

  this->m_dapp.log() << "Computing the Buried Surface Areas..."<< std::endl;
  for(typename SpaceFillingModelInterfaceTraits::Structure_classifier::Partner_labels_forest::Labels_iterator
	it = p_forest.labels_begin(); it != p_forest.labels_end(); it++)
    this->print_bsa_statistics(*it);
}

template <class SpaceFillingModelInterfaceTraits>
template <class Interface>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_interface_particles_statistics
(const Interface& interface)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "-- number of particles per connected component" << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename Interface::Connected_components_iterator
	    it = interface.connected_components_begin();
	  it !=  interface.connected_components_end(); it++)
	this->m_dapp.log() << " " << it->get_number_of_particles(); 
      this->m_dapp.log() << std::endl << "-- -- Total: " << interface.get_number_of_particles() << std::endl;
    }
  else
    this->m_dapp.log() << interface.get_number_of_particles() << std::endl;
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_bicolor_interface_statistics
(const typename SpaceFillingModelInterfaceTraits::Bicolor_interface& bi)
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log()  << std::endl << "Bicolor interface "
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_second_partner())
			  << " statistics:" << std::endl;
      this->m_dapp.log() << "-- number of connected components: "
			 << bi.get_number_of_connected_components() << std::endl;

      this->print_interface_particles_statistics(bi);

      double total_area = 0;
      this->m_dapp.log() << "-- number of contacts per connected component with interface area (in squared Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Connected_components_iterator
	    it = bi.connected_components_begin();
	  it !=  bi.connected_components_end(); it++)
	{
	  double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					     it->contacts_end(), bi.get_first_partner());
	  total_area += area;
	  this->m_dapp.log() << " (" << it->get_number_of_contacts()
			     << ", " << area << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" << bi.get_number_of_contacts() 
			 << ", " << total_area << ")" << std::endl;

      double total_perimeter = 0;
      this->m_dapp.log() << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Connected_components_iterator
	    it = bi.connected_components_begin();
	  it !=  bi.connected_components_end(); it++)
	{
	  double perimeter = toolbox.compute_perimeter(*this->m_alpha_complex, it->frontier_begin(), 
						       it->frontier_end());
	  total_perimeter += perimeter;
	  this->m_dapp.log() << " (" << it->get_size_of_frontier()
			     << ", " << perimeter << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" << bi.get_size_of_frontier()
			 << ", " << total_perimeter << ")" << std::endl;
	      
      double mean_signed_curvatures_1 = 0;
      double mean_signed_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean signed curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Connected_components_iterator
	    it = bi.connected_components_begin(); it !=  bi.connected_components_end(); it++)
	{
	  double mean_signed_curvature_cc_1 = toolbox.compute_mean_signed_curvature(bi.get_first_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  double mean_signed_curvature_cc_2 = toolbox.compute_mean_signed_curvature(bi.get_second_partner(), 
										   (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  mean_signed_curvatures_1 += mean_signed_curvature_cc_1;
	  mean_signed_curvatures_2 += mean_signed_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_signed_curvature_cc_1 << ", " << mean_signed_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_signed_curvatures_1 << ", " << mean_signed_curvatures_2 << ")" << std::endl;
	      
      double mean_unsigned_curvatures_1 = 0;
      double mean_unsigned_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean unsigned curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Bicolor_interface::Connected_components_iterator
	    it = bi.connected_components_begin(); it !=  bi.connected_components_end(); it++)
	{
	  double mean_unsigned_curvature_cc_1 = toolbox.compute_mean_unsigned_curvature(bi.get_first_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  double mean_unsigned_curvature_cc_2 = toolbox.compute_mean_unsigned_curvature(bi.get_second_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  mean_unsigned_curvatures_1 += mean_unsigned_curvature_cc_1;
	  mean_unsigned_curvatures_2 += mean_unsigned_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_unsigned_curvature_cc_1 << ", " << mean_unsigned_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_unsigned_curvatures_1 << ", " << mean_unsigned_curvatures_2 << ")" << std::endl;
    }
  else
    {
      this->m_dapp.log()  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(bi.get_second_partner())
			  << " #cc / #particles: ";
      this->m_dapp.log() << bi.get_number_of_connected_components() << " ";
      this->print_interface_particles_statistics(bi);
    }
    
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_mediated_interface_statistics
(const typename SpaceFillingModelInterfaceTraits::Mediated_interface& mi)
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log()  << std::endl << "Mediated interface "
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
			  << "-"
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
			  << " statistics:" << std::endl;
      this->m_dapp.log() << "-- number of connected components: "
			 << mi.get_number_of_connected_components() << std::endl;

      this->print_interface_particles_statistics(mi);

      double total_area_A = 0;
      this->m_dapp.log() << "-- number of contacts (" 
			 << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner()) 
			 << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	    it = mi.connected_components_begin();
	  it !=  mi.connected_components_end(); it++)
	if(it->get_number_of_contacts(mi.get_first_partner(), mi.get_mediator()) > 0) 
	  {
	    double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					       it->contacts_end(), mi.get_first_partner());
	    total_area_A += area;
	    this->m_dapp.log() << " (" << it->get_number_of_contacts(mi.get_first_partner(), mi.get_mediator())
			       << ", " << area
			       << ")";
	  }
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mi.get_number_of_contacts(mi.get_first_partner(), mi.get_mediator())
			 << ", " << total_area_A << ")" << std::endl;

      double total_area_B = 0;
      this->m_dapp.log() << "-- number of contacts (" 
			 << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner()) 
			 << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	    it = mi.connected_components_begin();
	  it !=  mi.connected_components_end(); it++)
	if(it->get_number_of_contacts(mi.get_second_partner(), mi.get_mediator()) > 0) 
	  {
	    double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					       it->contacts_end(), mi.get_second_partner());
	    total_area_B += area;
	    this->m_dapp.log() << " (" << it->get_number_of_contacts(mi.get_second_partner(), mi.get_mediator())
			       << ", " << area
			       << ")";
	  }
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mi.get_number_of_contacts(mi.get_second_partner(), mi.get_mediator())
			 << ", " << total_area_B << ")" << std::endl;

	      
      double total_perimeter = 0;
      this->m_dapp.log() << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	    it = mi.connected_components_begin();
	  it !=  mi.connected_components_end(); it++)
	{
	  double perimeter = toolbox.compute_perimeter(*this->m_alpha_complex, it->frontier_begin(), 
						       it->frontier_end());
	  total_perimeter += perimeter;
	  this->m_dapp.log() << " (" << it->get_size_of_frontier()
			     << ", " << perimeter << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: ("
			 << mi.get_size_of_frontier() 
			 << ", " << total_perimeter << ")" << std::endl;
	      
      double mean_signed_curvatures_1 = 0;
      double mean_signed_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean signed curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	    it = mi.connected_components_begin(); it !=  mi.connected_components_end(); it++)
	{
	  double mean_signed_curvature_cc_1 = toolbox.compute_mean_signed_curvature(mi.get_first_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  double mean_signed_curvature_cc_2 = toolbox.compute_mean_signed_curvature(mi.get_second_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  mean_signed_curvatures_1 += mean_signed_curvature_cc_1;
	  mean_signed_curvatures_2 += mean_signed_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_signed_curvature_cc_1 << ", " << mean_signed_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_signed_curvatures_1 << ", " << mean_signed_curvatures_2 << ")" << std::endl;
	      
      double mean_unsigned_curvatures_1 = 0;
      double mean_unsigned_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean unsigned curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Mediated_interface::Connected_components_iterator
	    it = mi.connected_components_begin(); it !=  mi.connected_components_end(); it++)
	{
	  double mean_unsigned_curvature_cc_1 = toolbox.compute_mean_unsigned_curvature(mi.get_first_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  double mean_unsigned_curvature_cc_2 = toolbox.compute_mean_unsigned_curvature(mi.get_second_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  mean_unsigned_curvatures_1 += mean_unsigned_curvature_cc_1;
	  mean_unsigned_curvatures_2 += mean_unsigned_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_unsigned_curvature_cc_1 << ", " << mean_unsigned_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_unsigned_curvatures_1 << ", " << mean_unsigned_curvatures_2 << ")" << std::endl;
    }
  else
    {
      this->m_dapp.log()  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator())
			  << "-"
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(mi.get_second_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(mi.get_mediator()) 
			  << " #cc / #particles: ";
      this->m_dapp.log() << mi.get_number_of_connected_components() << " ";

      this->print_interface_particles_statistics(mi);
    }

}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_tricolor_interface_statistics
(const typename SpaceFillingModelInterfaceTraits::Tricolor_interface& ti)
{
  T_Space_filling_model_interface_toolbox<SpaceFillingModelInterfaceTraits> toolbox;

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log()  << std::endl << "Tricolor interface "
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(ti.get_mediator())
			  << " statistics:" << std::endl;
      this->m_dapp.log() << "-- number of connected components: "
			 << ti.get_number_of_connected_components() << std::endl;


      this->print_interface_particles_statistics(ti);

      double total_area_A = 0;
      this->m_dapp.log() << "-- number of contacts (" 
			 << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner()) 
			 << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	    it = ti.connected_components_begin();
	  it !=  ti.connected_components_end(); it++)
	if(it->get_number_of_contacts(ti.get_first_partner(), ti.get_mediator()) > 0 or
	   it->get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()) > 0) 
	  {
	    double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					       it->contacts_end(), ti.get_first_partner());
	    total_area_A += area;
	    this->m_dapp.log() << " (" << (it->get_number_of_contacts(ti.get_first_partner(), ti.get_mediator()) +
					   it->get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()))
			       << ", " << area
			       << ")";
	  }
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << (ti.get_number_of_contacts(ti.get_first_partner(), ti.get_mediator()) + 
			     ti.get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()))
			 << ", " << total_area_A << ")" << std::endl;

      double total_area_B = 0;
      this->m_dapp.log() << "-- number of contacts (" 
			 << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner()) 
			 << " side) per connected component with interface area (in squared Angstrom): " << std::endl;
      this->m_dapp.log() << "-- --";
      for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	    it = ti.connected_components_begin();
	  it !=  ti.connected_components_end(); it++)
	if(it->get_number_of_contacts(ti.get_second_partner(), ti.get_mediator()) > 0 or
	   it->get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()) > 0) 
	  {
	    double area = toolbox.compute_area(*this->m_alpha_complex, it->contacts_begin(), 
					       it->contacts_end(), ti.get_second_partner());
	    total_area_B += area;
	    this->m_dapp.log() << " (" << (it->get_number_of_contacts(ti.get_second_partner(), ti.get_mediator()) +
					   it->get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()))
			       << ", " << area
			       << ")";
	  }
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << (ti.get_number_of_contacts(ti.get_second_partner(), ti.get_mediator()) + 
			     ti.get_number_of_contacts(ti.get_first_partner(), ti.get_second_partner()))
			 << ", " << total_area_B << ")" << std::endl;
	      
      double total_perimeter = 0;
      this->m_dapp.log() << "-- size of frontier per connected component with perimeter (in Angstrom): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	    it = ti.connected_components_begin(); it !=  ti.connected_components_end(); it++)
	{
	  double perimeter = toolbox.compute_perimeter(*this->m_alpha_complex, it->frontier_begin(), 
						       it->frontier_end());
	  total_perimeter += perimeter;
	  this->m_dapp.log() << " (" << it->get_size_of_frontier()
			     << ", " << perimeter << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << ti.get_size_of_frontier() 
			 << ", " << total_perimeter << ")" << std::endl;
	      
      double mean_signed_curvatures_1 = 0;
      double mean_signed_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean signed curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	    it = ti.connected_components_begin(); it !=  ti.connected_components_end(); it++)
	{
	  double mean_signed_curvature_cc_1 = toolbox.compute_mean_signed_curvature(ti.get_first_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  double mean_signed_curvature_cc_2 = toolbox.compute_mean_signed_curvature(ti.get_second_partner(), 
										    (*it).not_frontier_begin(), (*it).not_frontier_end(), 
										    *this->m_alpha_complex);
	  mean_signed_curvatures_1 += mean_signed_curvature_cc_1;
	  mean_signed_curvatures_2 += mean_signed_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_signed_curvature_cc_1 << ", " << mean_signed_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_signed_curvatures_1 << ", " << mean_signed_curvatures_2 << ")" << std::endl;
	      
      double mean_unsigned_curvatures_1 = 0;
      double mean_unsigned_curvatures_2 = 0;
      this->m_dapp.log() << "-- mean unsigned curvature per connected component (both sides): " << std::endl;
      this->m_dapp.log() << "-- -- ";
      for(typename SpaceFillingModelInterfaceTraits::Tricolor_interface::Connected_components_iterator
	    it = ti.connected_components_begin(); it !=  ti.connected_components_end(); it++)
	{
	  double mean_unsigned_curvature_cc_1 = toolbox.compute_mean_unsigned_curvature(ti.get_first_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  double mean_unsigned_curvature_cc_2 = toolbox.compute_mean_unsigned_curvature(ti.get_second_partner(), 
											(*it).not_frontier_begin(), (*it).not_frontier_end(), 
											*this->m_alpha_complex);
	  mean_unsigned_curvatures_1 += mean_unsigned_curvature_cc_1;
	  mean_unsigned_curvatures_2 += mean_unsigned_curvature_cc_2;
	  this->m_dapp.log() << " (" << mean_unsigned_curvature_cc_1 << ", " << mean_unsigned_curvature_cc_2 << ")";
	}
      this->m_dapp.log() << std::endl << "-- -- Total: (" 
			 << mean_unsigned_curvatures_1 << ", " << mean_unsigned_curvatures_2 << ")" << std::endl;

    }
  else
    {
      this->m_dapp.log()  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_first_partner())
			  << SpaceFillingModelInterfaceTraits::Partner_label_traits::to_string(ti.get_second_partner())
			  << SpaceFillingModelInterfaceTraits::Mediator_label_traits::to_string(ti.get_mediator())
			  << " #cc / #particles: ";
      this->m_dapp.log() << ti.get_number_of_connected_components() << " ";
      this->print_interface_particles_statistics(ti);
    }
}

template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::print_shelling_order_statistics
(const typename SpaceFillingModelInterfaceTraits::Shelling_forest& shelling_order)
{
  this->m_dapp.log() << std::endl << "Shelling Order Forest: " << std::endl;
  this->m_dapp.log() << "-- maximal shelling order: " << shelling_order.get_maximal_shelling_order() << std::endl;
  this->m_dapp.log() << "-- number of connected components per shelling order: " << std::endl;
  this->m_dapp.log() << "-- --";
  for(unsigned i = 1; i <= shelling_order.get_maximal_shelling_order(); i++)
    this->m_dapp.log() << " " << shelling_order.get_number_of_shells_of_same_order(i);
  this->m_dapp.log() << std::endl;
  this->m_dapp.log() << "-- number of cells per shelling order: " << std::endl;
  this->m_dapp.log() << "-- --";
  unsigned n = 0;
  for(unsigned i = 1; i <= shelling_order.get_maximal_shelling_order(); i++)
    {
      n += shelling_order.get_number_of_cells_of_shelling_order(i);
      this->m_dapp.log() << " " << shelling_order.get_number_of_cells_of_shelling_order(i);
    }
  this->m_dapp.log() << std::endl;
  this->m_dapp.log() << "-- -- Total: " << n << std::endl;
}

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelInterfaceTraits>
void T_Space_filling_model_interface_manager<SpaceFillingModelInterfaceTraits>::run_application(void)
{
  this->construct_systems_labels_hierarchy();

  this->load_particles_from_PDB_file();

  this->construct_geometric_model();

  this->classify_molecular_structures();

  this->build_primitive_interfaces();

  this->access_interfaces_and_statistics();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      this->m_dapp.log() << "-- constructing the hierarchy of labels: " <<  this->m_dapp.get_time(1) << std::endl;
      this->m_dapp.log() << "-- loading the PDB file: " <<  this->m_dapp.get_time(2) << std::endl;
      this->m_dapp.log() << "-- constructing the alpha-complex: " <<  this->m_dapp.get_time(3) << std::endl;
      this->m_dapp.log() << "-- classifying the molecular structures: " <<  this->m_dapp.get_time(4) << std::endl;
      this->m_dapp.log() << "-- building the primitive interfaces: " <<  this->m_dapp.get_time(5) << std::endl;
      this->m_dapp.log() << "-- accessing interfaces and statistics: " <<  this->m_dapp.get_time(6) << std::endl;
      
      this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
      
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

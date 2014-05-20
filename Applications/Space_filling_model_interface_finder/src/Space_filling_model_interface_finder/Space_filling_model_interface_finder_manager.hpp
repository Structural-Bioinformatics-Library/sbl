#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_MANAGER_HPP_

/**
   \file Space_filling_model_interface_finder_manager.hpp

   \brief Manager for finding all the mediated interfaces within a molecular complex.

   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif


//List of classes
template <class SpaceFillingModelInterfaceFinderTraits>
class T_Space_filling_model_interface_finder_manager;

  /**
     \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_manager, 
     Manager for finding all the mediated interfaces within a molecular complex.,

   \details The class is designed such that the engine looks for
   interfaces on molecular complexes made of atoms or
   pseudo-atoms.

   \tparam SpaceFillingModelInterfaceFinderTraits Traits class defining
   the main data structures and algorithms used in the application (see T_Space_filling_model_interface_finder_traits).    
     } 
  */
template <class SpaceFillingModelInterfaceFinderTraits>
class T_Space_filling_model_interface_finder_manager
{

  //Types

public:

  typedef T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application             m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                  m_specific_help;


  //! Threshold for the minimal number of contacts in an interface for the itnerface to be reported.
  unsigned                                     m_threshold;

  //! Tag checking that the computation of the Buried Surface Area will be done.
  bool                                         m_is_bsa;

  //! When using the loaded labels, filename specifying the labels.
  std::string                                  m_partners_filename;

  //! When using the loaded labels, report only the interfaces between labels having no common ancestor.
  bool                                         m_extra_interface_only;

  //! Loader for PDB files
  typename SpaceFillingModelInterfaceFinderTraits::PDB_file_loader m_file_loader;

  //! Build particles from a PDB file (usefull when one wants to construct a coarse grain model from a PDB file).
  typename SpaceFillingModelInterfaceFinderTraits::ESBTL_particles_builder     m_particles_builder;

  //! The Binary Interface Finder engine.
  typename SpaceFillingModelInterfaceFinderTraits::BIF                         m_finder;

  //! Output graph reporting all the interfaces found with BIF.
  typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph            m_graph;

  //! Output graph reporting the sufficiently big interfaces found with BIF.
  typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph            m_graph_with_threshold;

  //! List of the Buried Surface Areas sorted by partners.
  std::map<typename SpaceFillingModelInterfaceFinderTraits::Get_label_identifier::result_type, double> m_bsas;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  //! Constructs the manager from the application name, and the specific helper to use.
  inline T_Space_filling_model_interface_finder_manager(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Accessors
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS 
  //! Access to the file loader.
  inline const typename SpaceFillingModelInterfaceFinderTraits::PDB_file_loader& get_file_loader(void)const;

  //! Access to the filename for loading the labels.
  inline const std::string& get_partners_filename(void)const;
  //! \endcond

  //! @}
  //! \name Parser
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS 
  //! Read the command line and store the options
  inline void parse_command_line(int argc, char *argv[]);
  //! \endcond

  //! @}
  //! \name Processes
  //! @{
    
public:

  /**
   \brief Step 1: Loads the particles from the input file. 

   \details This step is accomplished by the <a
   HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see also
   \cite lcb-estbl-10 . Note that this library allows defining highly
   parameterized PDB parsers, more or less stringent on the PDB
   format.  In particular, it is possible to load all the particles
   sharing a label into a C++ container. This step is taken care of by
   the class SBL::Models::T_PDB_file_loader.*/
  inline void step_1_load_particles_from_PDB_file(void);


  /**
   \brief Step 2: Finds the mediated interfaces defined by the primitive labels.

   \details This step is accomplished by the class
   T_Space_filling_model_interface_finder. For all possible pairs of
   different primitive labels, it looks for an existing mediated
   interface, counts the number of particles at the interface if any,
   and report the interface as an edge in the Interface graph. At the
   end of this step, the edges of the Interface graph are sorted in
   decreasing number of particles, and the existing mediated
   interfaces are reported.*/
  inline void step_2_find_interfaces(void);

  /**
   \brief Step 3 (optional): Computes the Buried Surface Area for each reported mediated interface. 

   \details This step is accomplished using the package
   \refPackage{Buried_surface_area}. Since the particles has not
   necessarily a predefined primitive label, the class
   SBL::CSB::T_Buried_surface_area_without_label is used: it takes as
   input a predicate checking that a particle has a given primitive
   label.*/
  inline void step_3_compute_buried_surface_areas(void);
    
  //! Run all the algorithms from Step 1 to Step 2, with optionnaly running step 3.
  inline void run_application(void); 

  //! @}
  //! \name Output Files
  //! @{
    
private:
    
  //! Print statistics on the interfaces graph.
  inline void print_interface_graph(void);
  
  //! Write the interfaces graph in a file with the dot format.
  inline void write_dot_file(void);
  
  //! Serialize the interfaces graph in a file with the xml format.
  inline void write_xml_file(void);

  //! @}
  
};
  
//Implementation
  
template <class SpaceFillingModelInterfaceFinderTraits>
T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::
T_Space_filling_model_interface_finder_manager(const std::string& application_name, const std::string& specific_help)
  :m_dapp(application_name),
   m_specific_help(specific_help),
   m_finder()
{
}

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelInterfaceFinderTraits>
const typename SpaceFillingModelInterfaceFinderTraits::PDB_file_loader& 
T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::get_file_loader(void)const
{
  return this->m_file_loader;
}

template <class SpaceFillingModelInterfaceFinderTraits>
const std::string& 
T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::get_partners_filename(void)const
{
  return this->m_partners_filename;
}

template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();
    
    boost::program_options::options_description options_desc("Options");
    options_desc.add_options()
      ("threshold,t",boost::program_options::value<unsigned>(&this->m_threshold)->default_value(0),"Threshold on the number of atoms at an interface")
      ("buried-surface-area,b",boost::program_options::value<bool>(&this->m_is_bsa)->default_value(false)->implicit_value(true),"Compute the Buried Surface Areas of the partners")
      ("partners,P",boost::program_options::value<std::string>(&this->m_partners_filename),"Partner's Labels Specification File (only for sbl-bif-loaded-labels-atomic.exe)")
      ("extra-interfaces-only,E",boost::program_options::value<bool>(&this->m_extra_interface_only)->implicit_value(true)->default_value(false),"Compute only interfaces between partners with no common ancestor label");
    description.
      add(this->m_file_loader.get_options_description()).
      add(options_desc);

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
    
    
    if (this->m_dapp.is_help())
      {

	std::cout << "sbl-bif is an application to model interfaces within a macro-molecular assembly," << std::endl
		  << "at atomic or coarse grain resolution. The interface particles are reported," << std::endl
		  << "together with a number of geometric, topological and bio-physical statistics describing the interfaces." << std::endl 
		  << this->m_specific_help << std::endl << std::endl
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
    
    
    if(vm["hydrogens"].as<bool>()) 
      {
	std::cerr << "Error: cannot load hydrogens" << std::endl;
	exit(EXIT_FAILURE);
      }
    
    if(vm["xatms"].as<bool>()) 
      {
	std::cerr << "Error: cannot load heteroatoms" << std::endl;
	exit(EXIT_FAILURE);
      }
        
    //Construct output prefix for described options
    std::string prefix = "";
    if(this->m_threshold > 0)
      {
	std::ostringstream oss;
	oss << "_t_" << this->m_threshold << "_";
	prefix += oss.str();
      }
    if(this->m_is_bsa)
      {
	prefix += "_b_";
      }
    if(this->m_partners_filename.compare("") != 0)
      {
	std::ostringstream prefix_oss;
	int i = this->m_partners_filename.find_last_of('/');
	if(i == std::string::npos) i = 0;
	else i+=1;
	int j = this->m_partners_filename.find_last_of('.');
	if(j == std::string::npos)  j = this->m_partners_filename.size();
	std::string sub_file_name = this->m_partners_filename.substr(i, j - i);
	prefix_oss << "_P_" << sub_file_name << "_";
	prefix += prefix_oss.str();
      }
    if(this->m_extra_interface_only)
      prefix += "_E_";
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
//! \endcond



//-------------------------------------------------------------------
//-- Functions of general interest
//-------------------------------------------------------------------

template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::write_dot_file(void)
{
  std::string f_name = this->m_dapp.get_output_prefix() + "_graph.dot";
  std::ofstream out(f_name.c_str());
  this->m_finder.print(this->m_graph, out);
  out.close();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << "See the graph with:  circo -Tpdf " <<  f_name  << " -o " << this->m_dapp.get_output_prefix() << "_graph.pdf" << std::endl;
}


template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::write_xml_file(void)
{
  std::string f_name_xml = this->m_dapp.get_output_prefix() + "_graph.xml";
  std::ofstream out_xml(f_name_xml.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
  *xml << boost::serialization::make_nvp("Binary_interfaces_graph", this->m_graph);
  if(this->m_is_bsa)
    *xml << boost::serialization::make_nvp("Buried_surface_areas", this->m_bsas);
    
  delete xml;
  out_xml.close();
}

template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::step_1_load_particles_from_PDB_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: " << this->m_dapp.get_step_name(1) << "..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build();

  if(!ok)
    {
      std::cerr << "Error: Problem while parsing PDB file." <<std::endl;
      exit (EXIT_FAILURE);
    }

  if(this->m_dapp.verbose())
    this->m_file_loader.statistics(this->m_dapp.log());

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::step_2_find_interfaces(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: " << this->m_dapp.get_step_name(2) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->step_1_load_particles_from_PDB_file();

  std::vector<typename SpaceFillingModelInterfaceFinderTraits::Particle_traits::Atom> particles_ESBTL;
  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_particles_builder(this->m_file_loader.get_data()[i].
			      get_or_create_model(this->m_file_loader.get_model_number()),
			      std::back_inserter(particles_ESBTL));

  this->m_finder.set_only_interchains_contacts(this->m_extra_interface_only);
  this->m_finder(particles_ESBTL.begin(), particles_ESBTL.end(), 
		 this->m_file_loader.get_radius_of_water_probe(), 
		 this->m_graph, 
		 this->m_threshold);

  int n = boost::num_vertices(this->m_graph)*(boost::num_vertices(this->m_graph) - 1)/2 ;
  this->m_dapp.log() << "Found " << boost::num_edges(this->m_graph) << " non empty binary interfaces over " << n << " pairs."<< std::endl;

  if(this->m_dapp.verbose())
    {
      bool is_complete_intervor_analysis = false;
      typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph_edge_set edges(&this->m_graph);
      for(typename boost::graph_traits<typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph>::edge_iterator 
	    it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	edges.insert(*it);

      for(typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph_edge_set::const_iterator it = edges.begin(); it != edges.end(); it++)
	{
	  this->m_dapp.log() << "-- " << boost::get(boost::edge_name, this->m_graph, *it)
			     << ": " << boost::get(boost::edge_weight, this->m_graph, *it) << " atoms defining " 
			     << boost::get(boost::edge_weight2, this->m_graph, *it) << " connected components." 
			     << std::endl;
	  if(boost::get(boost::edge_name, this->m_graph, *it).size() == 2)
	    this->m_dapp.log() << "-- advanced analysis with: sbl-intervor-ABW-atomic.exe" 
			       << " -f " << this->m_file_loader.get_input_file_name() 
			       << " -P " << boost::get(boost::edge_name, this->m_graph, *it)[0] 
			       << " -P " << boost::get(boost::edge_name, this->m_graph, *it)[1]
			       << " -v -o -l -w" << std::endl;
	  else
	    is_complete_intervor_analysis = true;
	}
      if(is_complete_intervor_analysis)
	this->m_dapp.log() << "-- advanced analysis with: sbl-intervor-loaded-labels-atomic.exe" 
			   << " -f " << this->m_file_loader.get_input_file_name() 
			   << " -P " << this->m_partners_filename
			   << " -v -o -l -w" << std::endl;
    }
  
  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::step_3_compute_buried_surface_areas(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: " << this->m_dapp.get_step_name(3) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->step_1_load_particles_from_PDB_file();

  this->m_bsas.clear();

  //construct the whole volume
  std::vector<typename SpaceFillingModelInterfaceFinderTraits::Particle_traits::Atom> particles_ESBTL;
  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_particles_builder(this->m_file_loader.get_data()[i].
			      get_or_create_model(this->m_file_loader.get_model_number()),
			      std::back_inserter(particles_ESBTL));

  typename SpaceFillingModelInterfaceFinderTraits::Buried_surface_area bsa(particles_ESBTL.begin(), particles_ESBTL.end(), 
						       this->m_file_loader.get_radius_of_water_probe());

  for(typename boost::graph_traits<typename SpaceFillingModelInterfaceFinderTraits::Interfaces_graph>::vertex_iterator 
	it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
    {
      typename SpaceFillingModelInterfaceFinderTraits::Is_in_partner is_in_partner(boost::get(boost::vertex_name, this->m_graph, *it));
      double area = CGAL::to_double(bsa(is_in_partner));
      this->m_bsas.insert(std::make_pair(boost::get(boost::vertex_name, this->m_graph, *it), area));
    }
  
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Areas in squared Angstrom: " << std::endl;
      for(typename std::map<typename SpaceFillingModelInterfaceFinderTraits::Get_label_identifier::result_type, double>::const_iterator
	    it = this->m_bsas.begin(); it != this->m_bsas.end(); it++)
	{
	  this->m_dapp.log() << "-- " << it->first << ": " << it->second << std::endl;
	}
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelInterfaceFinderTraits>
void T_Space_filling_model_interface_finder_manager<SpaceFillingModelInterfaceFinderTraits>::run_application(void)
{
  this->m_dapp.add_step_name("Loading the input particles from a PDB file");
  this->m_dapp.add_step_name("Finding the mediated interfaces");
  if(this->m_is_bsa)
    this->m_dapp.add_step_name("Building the Buried Surface Areas");

  this->step_1_load_particles_from_PDB_file();
  this->step_2_find_interfaces();
  if(this->m_is_bsa)
    this->step_3_compute_buried_surface_areas();

  this->write_dot_file();
  this->write_xml_file();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.print_time_summary();
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_COMPARISON_MANAGER_HPP_

/**
   \file Space_filling_model_shelling_diagram_comparison_manager.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class SpaceFillingModelShellingDiagramComparisonTraits> class T_Space_filling_model_shelling_diagram_comparison_manager;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_comparison, T_Space_filling_model_shelling_diagram_comparison_manager,
   Manager for comparing the atom shelling trees of two binding patches,

   \tparam SpaceFillingModelShellingDiagramComparisonTraits Traits class defining
   the types used in Space_filling_model_shelling_diagram_comparison (see 
   T_Space_filling_model_shelling_diagram_comparison_traits).

   }
  */
template <class SpaceFillingModelShellingDiagramComparisonTraits>
class T_Space_filling_model_shelling_diagram_comparison_manager
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                      m_specific_help;

  //! XML file corresponding to the source serialized shelling forest.
  std::string                      m_source_file_name;

  //! XML file corresponding to the target serialized shelling forest.
  std::string                      m_target_file_name;

  //! Cost mode, that is geometric or topological.
  char                             m_mode;
  
  //! Source shelling forest.
  typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest          m_atom_shelling_A;

  //! Target shelling forest.
  typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest          m_atom_shelling_B;

  //! Engine for comparing the shelling forests using the Tree Edit Distance. 
  typename SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance  m_comparator;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_shelling_diagram_comparison_manager(const std::string& application_name,
								   const std::string& specific_help);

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

  //! Step 1: Load the two serialized atom shelling forests.
  inline void step_1_loading_atom_shelling_forests(void);

  //! Step 2: Compare the two atom shelling forests using the Tree Edit Distance.
  inline void step_2_compare_atom_shelling_forests(void);

  //! Run all the algorithms from Step 1 to Step 2.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS 
  //! Statistics over the loaded atom shelling forests.
  inline void print_shelling_diagrams_statistics(void);

  //! Print into a XML file the edit script from the source atom shelling forest to the target.
  template <class InputIterator>
  inline void print_forest_edit_script(InputIterator begin, InputIterator end);

  //! Print into a dot file the matching between the two atom shelling forests.
  template <class InputIterator>
  inline void print_forest_edit_matching(InputIterator begin, InputIterator end);
  //! \endcond

  //! @}
  
};
  
//Implementation
  
template <class SpaceFillingModelShellingDiagramComparisonTraits>
T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::
T_Space_filling_model_shelling_diagram_comparison_manager(const std::string& application_name,
							  const std::string& specific_help)
  :m_dapp(application_name),
   m_specific_help(specific_help),
   m_source_file_name(""),
   m_target_file_name("")
{ 
}

//! \cond INTERNAL_PUBLIC_METHODS 
template <class SpaceFillingModelShellingDiagramComparisonTraits>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::
parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();
    double epsilon;
    boost::program_options::options_description comparison_desc("Shell Comparison");
    comparison_desc.add_options()
      ("s,source",boost::program_options::value<std::string>(&this->m_source_file_name),"Source file name of Atom Shelling Tree")
      ("t,target",boost::program_options::value<std::string>(&this->m_target_file_name),"Target file name of Atom Shelling Tree")
      ("m,mode",boost::program_options::value<char>(&this->m_mode)->default_value('t'),"Mode for the cost calculation: t for topological (default) and g for geometric")
      ("e,epsilon",boost::program_options::value<double>(&epsilon)->default_value(SpaceFillingModelShellingDiagramComparisonTraits::Get_geometric_cost::get_equal_distance_threshold()),"For geometric comparisons, error on the distance comparison");
    
    description.add(comparison_desc);

      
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
    
    
    if (this->m_dapp.is_help())
      {
	std::cout << "Consider a binding patch i.e. the atoms of a complex directly in contact with a partner." << std::endl
		  << "Space_filling_model_shelling_diagram_comparison is an application comparing two binding patches," << std::endl
		  << "using their representation as shelling forests." << std::endl
		  << this->m_specific_help << std::endl << std::endl;
	std::cout << "Copyright INRIA / Algorithms - Biology - Structure, 2009." << std::endl;
	// std::cout << "Version "<< VERSION << std::endl << std::endl;
	std::cout << description << std::endl;
	exit(EXIT_SUCCESS);
      }
    std::string message;
    if(!this->m_dapp.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    
    if(this->m_source_file_name.compare("") == 0)
      {
	std::cerr << "You should provide a source file name." <<std::endl;
	exit(EXIT_FAILURE);
      }
    
    if(this->m_target_file_name.compare("") == 0)
      {
	std::cerr << "You should provide a target file name." <<std::endl;
	exit(EXIT_FAILURE);
      }
    
    if(this->m_mode != 't' && this->m_mode != 'g')
      {
	std::cerr << "Unauthorized mode: should be t or g." <<std::endl;
	exit(EXIT_FAILURE);
      }
    SpaceFillingModelShellingDiagramComparisonTraits::Get_cost::mode = this->m_mode;
    
    if(epsilon < 0)
      {
	std::cerr << "Epsilon should be non negative !" <<std::endl;
	exit(EXIT_FAILURE);
      }

    SpaceFillingModelShellingDiagramComparisonTraits::Get_geometric_cost::set_equal_distance_threshold(epsilon);
    
    //Construct output prefix for described options
    std::string prefix = "";
    if(this->m_source_file_name.compare("") != 0)
      {
	int i = this->m_source_file_name.find_last_of('/');
	if(i == std::string::npos) i = 0;
	else i+=1;
	int j = this->m_source_file_name.find_last_of('.');
	if(j == std::string::npos)  j = this->m_source_file_name.size();
	prefix += "_s_" + this->m_source_file_name.substr(i, j - i) + "_";
      }
    if(this->m_target_file_name.compare("") != 0)
      {
	int i = this->m_target_file_name.find_last_of('/');
	if(i == std::string::npos) i = 0;
	else i+=1;
	int j = this->m_target_file_name.find_last_of('.');
	if(j == std::string::npos)  j = this->m_target_file_name.size();
	prefix += "_t_" + this->m_target_file_name.substr(i, j - i) + "_";
      }
    if(this->m_mode != 't')
      {
	std::ostringstream prefix_oss;
	prefix_oss  << "_" << this->m_mode << "_";
	prefix += prefix_oss.str();
      }
    if(SpaceFillingModelShellingDiagramComparisonTraits::Get_geometric_cost::get_equal_distance_threshold() > 0)
      {
	std::ostringstream prefix_oss;
	prefix_oss  << "_e_" << SpaceFillingModelShellingDiagramComparisonTraits::Get_geometric_cost::get_equal_distance_threshold() << "_";
	prefix += prefix_oss.str();
      }

    this->m_dapp.add_output_prefix(prefix);
    //Open log files here!
    this->m_dapp.open_log();


    // this->m_dapp.log() << "Version "<< VERSION << std::endl;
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

template <class SpaceFillingModelShellingDiagramComparisonTraits>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::step_1_loading_atom_shelling_forests(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: " << this->m_dapp.get_step_name(1) << "..."<< std::endl;
  this->m_dapp.start_timer();

  std::ifstream source_xml_in(this->m_source_file_name.c_str());
  boost::archive::xml_iarchive* xml = new boost::archive::xml_iarchive(source_xml_in);
  *xml >> boost::serialization::make_nvp("atom_shelling_forest", this->m_atom_shelling_A);
  delete xml;
  source_xml_in.close();

  std::ifstream target_xml_in(this->m_target_file_name.c_str());
  xml = new boost::archive::xml_iarchive(target_xml_in);
  *xml >> boost::serialization::make_nvp("atom_shelling_forest", this->m_atom_shelling_B);
  delete xml;
  target_xml_in.close();

  this->print_shelling_diagrams_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelShellingDiagramComparisonTraits>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::step_2_compare_atom_shelling_forests(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: " << this->m_dapp.get_step_name(2) << "..."<< std::endl;
  this->m_dapp.start_timer();
  
  typename SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance ofed;
  std::vector<typename SpaceFillingModelShellingDiagramComparisonTraits::Edit_unit_path> path;
  ofed(this->m_atom_shelling_A.get_graph(), this->m_atom_shelling_B.get_graph(), 
       std::back_inserter(path), 
       typename SpaceFillingModelShellingDiagramComparisonTraits::Get_cost(), 
       typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&this->m_atom_shelling_A), 
       typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&this->m_atom_shelling_B));

  this->print_forest_edit_script(path.begin(), path.end());
  this->print_forest_edit_matching(path.begin(), path.end());

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

//! \cond INTERNAL_PUBLIC_METHODS 
template <class SpaceFillingModelShellingDiagramComparisonTraits>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::print_shelling_diagrams_statistics(void)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Loaded shelling diagrams statistics... " << std::endl;
      this->m_dapp.log() << "-- Source: " << this->m_atom_shelling_A.get_number_of_cells()
			 << " cells in " << this->m_atom_shelling_A.get_number_of_shells() 
			 << " shells of maximal order " << this->m_atom_shelling_A.get_maximal_shelling_order() << std::endl;
      this->m_dapp.log() << "-- Target: " << this->m_atom_shelling_B.get_number_of_cells()
			 << " cells in " << this->m_atom_shelling_B.get_number_of_shells() 
			 << " shells of maximal order " << this->m_atom_shelling_B.get_maximal_shelling_order() << std::endl;
      
      this->m_dapp.log() << std::endl;  
    }
}


template <class SpaceFillingModelShellingDiagramComparisonTraits>
template <class InputIterator>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::print_forest_edit_script(InputIterator begin, InputIterator end)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << "Forest Edit Distance Statistics... " << std::endl;

  std::string xml_file_name = this->m_dapp.get_output_prefix() + "_forest_edit_script.xml";
  std::ofstream xml_out(xml_file_name.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);
  SpaceFillingModelShellingDiagramComparisonTraits::Serialized_edit_unit_path::m_forest_A = &this->m_atom_shelling_A;
  SpaceFillingModelShellingDiagramComparisonTraits::Serialized_edit_unit_path::m_forest_B = &this->m_atom_shelling_B;
  std::list<typename SpaceFillingModelShellingDiagramComparisonTraits::Serialized_edit_unit_path> path;
  typename SpaceFillingModelShellingDiagramComparisonTraits::FT cost = 0;
  unsigned nb_morph = 0;
  unsigned nb_ins = 0;
  unsigned nb_del = 0;
  for(InputIterator it = begin; it != end; it++)
    {
      path.push_back(*it);
      cost += it->get<3>();
      switch(it->get<0>())
	{
	case SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance::MORPHING  : nb_morph++; break;
	case SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance::INSERTION : nb_ins++; break;
	case SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance::DELETION : nb_del++; break;
	}
    }
  *xml << boost::serialization::make_nvp("forest_edit_script", path);
  delete xml;
  xml_out.close();

  typename SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance ofed;
  typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest empty_forest;
  typename SpaceFillingModelShellingDiagramComparisonTraits::FT cost_A = ofed(this->m_atom_shelling_A.get_graph(), empty_forest.get_graph(), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Get_cost(), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&this->m_atom_shelling_A), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&empty_forest));
  typename SpaceFillingModelShellingDiagramComparisonTraits::FT cost_B = ofed(this->m_atom_shelling_B.get_graph(), empty_forest.get_graph(), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Get_cost(), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&this->m_atom_shelling_B), 
					    typename SpaceFillingModelShellingDiagramComparisonTraits::Is_less_shell(&empty_forest));

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "-- Dissimilarity Score: " << CGAL::to_double(cost) / CGAL::to_double(cost_A + cost_B) << std::endl;
      this->m_dapp.log() << "-- Forest Edit Script: " << std::endl;
      this->m_dapp.log() << "-- -- " << nb_morph << " matching" << std::endl;
      this->m_dapp.log() << "-- -- " << nb_ins << " insertions" << std::endl;
      this->m_dapp.log() << "-- -- " << nb_del << " deletions" << std::endl;
    }
  else
    this->m_dapp.log() << "Dissimilarity Score: "  << CGAL::to_double(cost) / CGAL::to_double(cost_A + cost_B) << std::endl;

}

template <class SpaceFillingModelShellingDiagramComparisonTraits>
template <class InputIterator>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::print_forest_edit_matching(InputIterator begin, InputIterator end)
{
  //construct maps from vertices to their names in the dot graph
  std::map<typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest::Shell, unsigned> to_indices_A;
  std::map<typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest::Shell, unsigned> to_indices_B;
  unsigned i = 0;
  for(typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest::Shells_iterator
	it = this->m_atom_shelling_A.shells_begin();
      it != this->m_atom_shelling_A.shells_end(); i++, it++)
    to_indices_A.insert(std::make_pair(*it, i));
  i = 0;
  for(typename SpaceFillingModelShellingDiagramComparisonTraits::Atom_shelling_forest::Shells_iterator
	it = this->m_atom_shelling_B.shells_begin();
      it != this->m_atom_shelling_B.shells_end(); i++, it++)
    to_indices_B.insert(std::make_pair(*it, i));

  std::string dot_file_name = this->m_dapp.get_output_prefix() + "_forest_edit_matching.dot";
  std::ofstream out(dot_file_name.c_str());

  out << "digraph Matching {" << std::endl;
  out << "rankdir=TB" << std::endl;

  std::ostringstream oss_A;
  this->m_atom_shelling_A.print(oss_A);
  std::istringstream iss_A(oss_A.str());
  std::string line;

  std::ostringstream oss_B;
  this->m_atom_shelling_B.print(oss_B);
  std::istringstream iss_B(oss_B.str());
  out << "subgraph cluster_B {" << std::endl;
  out << "label=\"target\"" << std::endl;
  do
    {
      std::getline(iss_B, line);
      if(line.find("}") != std::string::npos)
	continue;
      if(line.find("V") != std::string::npos)
	out << line << std::endl;
    }
  while(line.find("}") == std::string::npos);
  out << "}" << std::endl;

  out << "subgraph cluster_A {" << std::endl;
  out << "label=\"source\"" << std::endl;
  do
    {
      std::getline(iss_A, line);
      if(line.find("}") != std::string::npos)
	continue;
      if(line.find("V") != std::string::npos)
	{
	  while(line.find_first_of("V") != std::string::npos)
	    line = line.replace(line.find_first_of("V"), 1, "U");
	  out << line << std::endl;
	}
    }
  while(line.find("}") == std::string::npos);
  out << "}" << std::endl;

  for(InputIterator it = begin; it != end; it++)
    if(it->get<0>() == SpaceFillingModelShellingDiagramComparisonTraits::Ordered_forest_edit_distance::MORPHING)
    {
      out << "U" << to_indices_A[it->get<1>()] << " -> "
	  << "V" << to_indices_B[it->get<2>()] 
	  << "[constraint=false, style=dashed, label=\""
	  << it->get<3>() << "\"]" << std::endl;
    }

  out << "}" << std::endl;

  out.close();


}
//! \endcond

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelShellingDiagramComparisonTraits>
void T_Space_filling_model_shelling_diagram_comparison_manager<SpaceFillingModelShellingDiagramComparisonTraits>::run_application(void)
{
  this->m_dapp.add_step_name("Loading the atom shelling forests");
  this->m_dapp.add_step_name("Comparing the atom shelling forests");

  this->step_1_loading_atom_shelling_forests();
  this->step_2_compare_atom_shelling_forests();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.print_time_summary();
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

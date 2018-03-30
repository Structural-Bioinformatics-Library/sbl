// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
//
#ifndef _RIGID_BLOCKS_WORKFLOW_HPP_
#define _RIGID_BLOCKS_WORKFLOW_HPP_

/**
   \file Rigid_blocks_workflow.hpp

   \brief Generic workflow of \sbl_ref_package{Rigid_blocks} for reading the command line options of the applications and running the calculations. 
 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_CONDITION_HPP_
#include <SBL/Modules/Module_condition.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#endif

#ifndef _SBL_MODULES_PAIRWISE_STRUCTURAL_ALIGNMENT_MODULE_HPP_
#include <SBL/Modules/Pairwise_structural_alignment_module.hpp>
#endif

#ifndef _SBL_MODULES_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
#endif

#ifndef _SBL_MODULES_RIGID_COMPONENTS_GRAPH_MODULE_HPP_
#include <SBL/Modules/Rigid_components_graph_module.hpp>
#endif

#ifndef _SBL_MODULES_MOTIF_DISTANCE_COMPUTER_MODULE_HPP_
#include <SBL/Modules/Motif_distance_computer_module.hpp>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_OARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_oarchive.hpp>
#endif

#ifndef _ITERATIVE_ALIGNMENT_MODULE_HPP_
#include "Iterative_alignment_module.hpp"
#endif

//Standard libraries

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif

#ifndef _BOOST_FILESYSTEM_PATH_HPP_
#define _BOOST_FILESYSTEM_PATH_HPP_
#include <boost/filesystem/path.hpp>
#endif

#include <sstream>
#include <fstream>
#include <iostream>

#include "Blank_module.hpp"

//List of classes
template <class Traits> 
class T_Rigid_blocks_workflow;

/**
   \class T_Rigid_blocks_workflow
   \brief Generic workflow of \sbl_ref_package{Rigid_blocks} for reading the command line options of the applications and running the calculations.,
  
   \details This workflow instantiates one loader and three types of modules:
  
   \li T_Space_filling_model_surface_volume_workflow::File_loader : loads the input particles from a given file.
   
   \li Pairwise_structural_alignment_module (PSAM): Computes a Pairwise structural alignment between two proteins (if necessary). Then computes the 
   Distance Difference Matrix (DDM) and orders the residues with respect to a their distance differences. Also can compute molecular distances 
   in order to rank results.

   \li Incremental_residue_contact_map_module: Upon inserting residues following the pre-computed order in an Alpha-complex, builds a structure 
   (the so called Incremental residue contact map) which records the apparition and fusion of connected components. 
   
   \li Morse_theory_based_analyzer: Builds a persistence diagram and a disconnectivity forest from the previously computed 
   incremental residue contact map. XRT: Is there a copydoc somewhere?
   
   \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Rigid_blocks} (see T_Rigid_blocks_traits).   
*/
template <class Traits>
class T_Rigid_blocks_workflow
{

  //Types

public:

  typedef T_Rigid_blocks_workflow<Traits>                                                        Self;

  

  //--------------------- Traits requirements -----------------//

  

  //! \copydoc T_Rigid_blocks_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                                    Annotations_loader;

  //! \copydoc T_Rigid_blocks_traits::File_loader  
  typedef typename Traits::File_loader                                                           File_loader;

  //! A builder for the structures used in the alignment
  typedef typename Traits::Structure_builder                                                     Structure_builder;

  //! Residue type 
  typedef typename Traits::Residue                                                               Residue;

  //! A container for residues (usually a vector)
  typedef typename Traits::Structure                                                             Structure;

  //! An iterator over the structure (to build a filter iterator)
  typedef typename Traits::Structure                                                             Structure_iterator;

  //! An ESBTL Molecular model
  typedef typename Traits::Molecular_model                                                       Molecular_model;

  typedef typename Molecular_model::Residues_iterator                                            Residues_iterator;

  //! The so called alpha complex
  typedef typename Traits::Alpha_complex                                                         Alpha_complex;

  // //! The weighted graph used in the Morse Smale complex
  // typedef typename Traits::Incremental_contact_map                                               Graph;

  // //! A vertex of the weighted graph
  // typedef typename boost::graph_traits<Graph>::vertex_descriptor                                 Graph_vertex;

  // //! A connected component of the Morse Smale Complex
  // typedef typename std::vector<Graph_vertex>                                                     Connected_component;

  //! A set containing PDB residue sequence numbers, used to build the so called Hasse diagram
  typedef typename Traits::Residue_set                                                           Residue_set;

  //! A directed acyclic graph (for the representation of the so called Hasse diagram)
  typedef typename Traits::DAG                                                                   DAG;

  //! A small functor to find disulfide bonds in the structures
  typedef typename Traits::Disulfide_bonds_finder                                                Disulfide_bonds_finder;

  //! A structure to store information which can be accessed by any module
  typedef typename Traits::Shelf                                                                 Shelf;

  typedef typename Traits::Alignment_engine                                                      Alignment_engine;

  //--------------------- Modules -----------------------------//

  //! Structural alignment with apurva
  typedef SBL::Modules::T_Pairwise_structural_alignment_module<Traits, Alignment_engine>         Pairwise_structural_alignment_module;

  //! Iterative alignment
  typedef T_Iterative_alignment_module<Traits>                                                   Iterative_alignment_module;

  //! A functor to set the multiple so called rigid blocks which need to be aligned
  class Set_blocks_for_PSAM;

  //! A predicate for filter iterators
  class Filter_residues;

  //! A filter iterator. Filters can be turned on and off. First filters on domains. Also filters on disulfide bonds.
  typedef boost::filter_iterator<Filter_residues, Residues_iterator>                             Residue_filter_iterator; 

  //! To compute the weighted lRMSD between two structures.
  typedef SBL::Modules::T_Motif_distance_computer_module<Traits>                                 Motif_distance_computer_module;

  //! A collection of modules to compute several pairwise structural alignments
  typedef SBL::Modules::T_Modules_collection<Pairwise_structural_alignment_module, 
                                             Set_blocks_for_PSAM>                                PSAM_module_collection;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Rigid_components_graph_module<Traits,
                                                        typename Traits::Rigid_components_graph_builder>  Rigid_components_graph_module;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Rigid_components_graph_module<Traits,
                                                        typename Traits::Incremental_contact_map_builder>  Contact_map_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<Traits,
                                                                                       typename Traits::Incremental_contact_map,
                                                                                       typename Traits::Get_weight_for_ICM> ICM_MTB_analyzer_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module<Traits,
                                                                                typename Traits::Rigid_components_graph,
                                                                                typename Traits::Get_weight_for_RCG> RCG_MTB_analyzer_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<ICM_MTB_analyzer_module, ICM_MTB_analyzer_module>           ICM_MTB_analyzer_modules;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<RCG_MTB_analyzer_module, RCG_MTB_analyzer_module>           RCG_MTB_analyzer_modules;

  //--------------------- Other requirements ------------------//


  // //! The so called Persistence diagram (used to identify interesting motifs)
  // typedef typename MTB_analyzer_module::Morse_theory_based_analyzer::Persistence_diagram         Persistence_diagram;

  // //! A persistence point iterator
  // typedef typename Persistence_diagram::iterator                                                 PD_iterator;

  //! An xml output archive to record the results
  // typedef SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Traits::Atom>         Archive;

  typedef boost::archive::xml_oarchive                                                           Archive;

  //! The input for an individual Pairwise structural alignment module
  struct Individual_PSAM_input
  {
    Structure particles_one;
    Structure particles_two;
    typename Pairwise_structural_alignment_module::run_type run_type;
    std::pair<double, double> persistence_one;
    std::pair<double, double> persistence_two;
  };


private:
  
  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                                   Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow          m_workflow;

  //! File loader. Kept static for access to generic information all accross the workflow
  static File_loader*                          s_file_loader;

  //! Annotations loader. Kept static for access to generic information all accross the workflow
  static Annotations_loader*                   s_annotations_loader;

  //! Alignment module. To compute the intial alignment and DDM.
  Workflow_vertex                              m_alignment;

  //! Alignment module collection. To compute the final results.
  Workflow_vertex                              m_psams;

  //! The distance computer. To report the distance in the same .xml file as other informations.
  Workflow_vertex                              m_distance_computer;

  //! The iterative alignment
  Workflow_vertex                              m_iterative_alignment;

  //! The first structure to be compared.
  Structure                                    m_chain_one;

  //! The second structure to be compared.
  Structure                                    m_chain_two;

  //! The structure to store useful information accessible for any module
  Shelf                                        m_shelf;

  //! Additional program options directly from the workflow
  boost::program_options::options_description* m_options;

  //! The threshold option for comparing persistence diagram points
  static double                                s_threshold;

  //! The maximum accepted size difference between two comparable blocks
  static unsigned                              s_size_diff;

  //! The option to filter disulfide bonds out
  static bool                                  s_disul_filter;

  //! The domains
  static std::vector<string>                   s_domains;

  //! Use the rigid component graph rather than the incremental contact map
  static bool                                  s_graph;

  //! Use Apurva rather than Kpax
  static std::string                           s_alignment_algorithm;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Rigid_blocks_workflow(const std::string& application_name, const std::string& specific_help);

  
  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Reports the persistent motifs found by the PSAM collection
  inline void report_persistent_motifs(void);
  
  //! \endcond

private :

  inline void add_workflow_options();

  //! @}
  //! \name Workflow functions
  //! @{

  //! Sets the loaded annotations of the input particles of the alpha-complex.
  template <class PSAM, class GraphModule>
  static inline void initialize_rigid_components_graph_one(PSAM* alignment_module,
                                                           GraphModule* rigid_components_module);

  template <class PSAM, class GraphModule>
  static inline void initialize_rigid_components_graph_two(PSAM* alignment_module, 
                                                           GraphModule* rigid_components_module);

  template <class PSAM>
  static inline bool use_rigid_component_graph(PSAM* alignment_module) {return Self::s_graph; }

  //! Initialize the Morse Theory based analyzer
  template <class GraphModule, class MTBAnalyzerModule>
  static inline void initialize_MSW(GraphModule* graph_module,
                                    MTBAnalyzerModule* morse_smale_module);
  
  //! Set the input for the final pairwise structural alignment
  template <class MTBAnalyzerModuleConjunction>
  static inline void set_particles_for_psam(MTBAnalyzerModuleConjunction* morse_smale_modules,
                                            PSAM_module_collection* psam_modules);

  //! Explore the persistence diagrams
  template <class MTBAnalyzerModule>
  static inline void compare_persistence_diagrams(MTBAnalyzerModule* MSW_one,
                                                 MTBAnalyzerModule* MSW_two,
                                                 std::vector<Individual_PSAM_input>& inputs);

  //! Compare sublevelsets and initialize PSAMs accordingly
  template <class Graph, class ConnectedComponent>
  static inline void compare_sublevelsets(std::pair<unsigned, unsigned> persistence_one,
                                          std::pair<unsigned, unsigned> persistence_two,
                                          std::vector<ConnectedComponent> sublevelsets_one,
                                          std::vector<ConnectedComponent> sublevelsets_two,
                                          Graph* g_one,
                                          Graph* g_two,
                                          std::vector<Individual_PSAM_input>& inputs);

  //! Fill the given particle container from particles contained in the input weighted graph vertices
  template <class Graph, class InputIterator>
  static inline void fill_particles_container_from_graph(Graph* g,
                                                         InputIterator begin,
                                                         InputIterator end,
                                                         Structure& pc);

  //! Build the motif graph and compute flexible lRMSD
  static inline void prepare_motifs_for_distance_computation(PSAM_module_collection* psam_modules,
                                                             Motif_distance_computer_module* md_module);


  //! Seed the iterative alignment
  static inline void seed_iterative_alignment(Motif_distance_computer_module* md_module,
                                              Iterative_alignment_module* iterative_alignment_module);

  // //! Explore the persistence diagrams
  // static inline void explore_persistence_diagram(MTB_analyzer_module* MSW_one,
  //                                                MTB_analyzer_module* MSW_two,
  //                                                Graph* g_one,
  //                                                Graph* g_two,
  //                                                std::vector<Individual_PSAM_input>& inputs,
  //                                                double ref_lrmsd,
  //                                                std::set<double>& processed_dates);

  //! From a given set of connected components, generate the power set.
  // static inline void instantiate_power_set_from_connected_components(std::vector<Connected_component> connected_components,
  //                                                                    Graph* g,
  //                                                                    std::vector<Structure>& power_set);

  static inline bool check_block_domain_homogeneity(const Structure& s1, const Structure& s2);

  static inline string get_main_domain(const Structure& s);

  //! @}
  //! \name Initialization functions
  //! @{

  //! Loads the two proteins in the m_particles attribute.
  template <class InputIterator>
  inline void load_particles(Structure& pc, Structure_builder builder, InputIterator begin, InputIterator end);

  //! Initialize the workflow
  inline void initialize(void);

public:
  
  //! Build a custom prefix for the output names
  inline string make_prefixed_filename(const string& name);

  //! Annotate the particles (residues) in the given iterator range
  template<class InputIterator>
  void annotate_particles(InputIterator begin, InputIterator end);

  
  // ! Annotate the atoms in the given iterator range
  template <class InputIterator>
  void annotate_atoms(InputIterator begin, InputIterator end);
  
  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);
  
  inline void erase_twin_motifs(std::list<std::pair<unsigned, Residue_set> >& motifs);

  

  //
  //! @}
  //

};//end class T_Rigid_blocks

//Implementation

//Static variable initialiation

template <class Traits>
typename T_Rigid_blocks_workflow<Traits>::File_loader*
T_Rigid_blocks_workflow<Traits>::s_file_loader;

template <class Traits>
typename T_Rigid_blocks_workflow<Traits>::Annotations_loader*
T_Rigid_blocks_workflow<Traits>::s_annotations_loader;

template <class Traits>
double
T_Rigid_blocks_workflow<Traits>::s_threshold = 20;

template <class Traits>
bool
T_Rigid_blocks_workflow<Traits>::s_disul_filter = false;

template <class Traits>
unsigned
T_Rigid_blocks_workflow<Traits>::s_size_diff = 10;

template <class Traits>
std::vector<string>
T_Rigid_blocks_workflow<Traits>::s_domains;

template <class Traits>
bool
T_Rigid_blocks_workflow<Traits>::s_graph = false;

template <class Traits>
std::string
T_Rigid_blocks_workflow<Traits>::s_alignment_algorithm = "kpax";

template <class Traits>
class T_Rigid_blocks_workflow<Traits>::
  Set_blocks_for_PSAM
{
public:
  template <class PSAM>
  void operator()(PSAM& psam_module, Individual_PSAM_input& input) const
  {
    psam_module.get_first_structure() = new Structure(input.particles_one.begin(), input.particles_one.end());
    psam_module.get_second_structure() = new Structure(input.particles_two.begin(), input.particles_two.end());
    psam_module.set_run_type(input.run_type);
    psam_module.set_persistence_one(input.persistence_one);
    psam_module.set_persistence_two(input.persistence_two);
    ostringstream oss;
    oss << "p_one_" << input.persistence_one.first << "-" << input.persistence_one.second 
        << "p_two_" << input.persistence_two.first << "-" << input.persistence_two.second;
    std::string name = oss.str() ;
    while(name.find_first_of(".") != std::string::npos)
      {
        std::size_t pos = name.find_first_of(".");
        name = name.replace(pos, 1, "_dot_");
      }
    psam_module.set_module_instance_name(name);

  }
};

template <class Traits>
class T_Rigid_blocks_workflow<Traits>::
  Filter_residues
{

public:

  std::vector<string> m_domains;

  std::vector<unsigned> m_filtered_residues;

  bool m_filter_disulfides;

  bool m_filter_domains; 

public:

  Filter_residues()
  {
    this->m_filter_disulfides = false;
    this->m_filter_domains = false;
  };

  Filter_residues(std::vector<string> domains)
  {
    this->set_domains(domains);
    this->m_filter_disulfides = false;
    this->m_filter_domains = !(domains[0] == "ALL");
  };
  
  Filter_residues(Filter_residues& other)
  {
    std::copy(other.domains_begin(), other.domains_end(), std::back_inserter(this->m_domains));
    std::copy(other.filtered_residues_begin(), other.filtered_residues_end(), std::back_inserter(this->m_filtered_residues));
    this->m_filter_disulfides = other.m_filter_disulfides;
    this->m_filter_domains = other.m_filter_domains;
  };

  void set_domains(std::vector<string> domains)
  {
    std::copy(domains.begin(), domains.end(), std::back_inserter(this->m_domains));
  };
  
  void add_residue(unsigned resid){this->m_filtered_residues.push_back(resid); };

  template <class InputIterator>
  void add_disulfide_bonds(InputIterator begin, InputIterator end)
  {
    while(begin != end)
      {
        this->m_filtered_residues.push_back(begin->cys_one.resid);
        this->m_filtered_residues.push_back(begin->cys_two.resid);
      }
  }

  void filter_disulfides(){ this->m_filter_disulfides = true; };

  void filter_domains(){this->m_filter_domains = true; };

  typename std::vector<string>::iterator domains_begin() {return this->m_domains.begin(); };

  typename std::vector<string>::iterator domains_end() {return this->m_domains.end(); };
  
  typename std::vector<unsigned>::iterator filtered_residues_begin() {return this->m_filtered_residues.begin(); };

  typename std::vector<unsigned>::iterator filtered_residues_end() {return this->m_filtered_residues.end(); };

  bool operator()(Residue& res) const
  {
    // This functor can filter residues in two manners:
    //1) keep only residues in certain domains
    //2) keep residues do not form a disulfide bond
    //By default we do not filter
    bool keep_residue = true;

    //1)domain filter
    if(this->m_filter_domains)
      {
        // We have to check if the residue is in the correct domain. We assume it is not
        keep_residue = false;
        for(typename std::vector<string>::const_iterator it = this->m_domains.begin();
            it != this->m_domains.end();
            it++)
          if(res.atoms_begin()->get_annotations().domain == *it) keep_residue = true;

        //If the residue is not kept, then return now
        if(!keep_residue)
          return false;
      }

    //2) disulfide bond filter
    if(this->m_filter_disulfides)
      {
        //We assume the residue is not a disulfide bond (in which case we keep it)
        keep_residue = true;
        for(typename std::vector<unsigned>::const_iterator it = this->m_filtered_residues.begin();
            it != this->m_filtered_residues.end();
            it++)
          if (res.residue_sequence_number() == *it) keep_residue = false;
      }

    //We have gone through all stages of filtering. 
    return keep_residue; 
  }

};

//Constructors

template <class Traits>
T_Rigid_blocks_workflow<Traits>::
T_Rigid_blocks_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Rigid_blocks is an application to compare two protein structures and find blocks of increased rigidity.\n" + specific_help);
  
  this->build();
}

//! \cond INTERNAL_PUBLIC_METHODS


template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
add_workflow_options()
{
  this->m_options = new boost::program_options::options_description("Motif options"); 
  this->m_options->add_options()
    ("dist-threshold",
     boost::program_options::value<double>(&this->s_threshold)->default_value(20),
     "The maximum distance between two comparable points in the persistence diagrams. ")
    ("size-diff",
     boost::program_options::value<unsigned>(&this->s_size_diff)->default_value(10),
     "The maximum size difference between two comparable blocks"
     )
    ("filter-disulfides",
     boost::program_options::bool_switch(&this->s_disul_filter)->default_value(false),
     "Filter the disulfides out. ")
    ("domains",
     boost::program_options::value<std::vector<string> >(&this->s_domains)->multitoken()->default_value(std::vector<string>{"ALL"}, "ALL"),
     "Keep only the specified domains for the comparison. By default takes all.")
    ("alignment-algorithm",
     boost::program_options::value<std::string>(&this->s_alignment_algorithm)->default_value("kpax"),
     "Choose which alignment algorithm to use (kpax or apurva). ")
    ("use-rigid-component-graph",
     boost::program_options::bool_switch(&this->s_graph)->default_value(false),
     "Use the rigid component graph rather than the incremental contact map. ");
  this->m_workflow.add_options(this->m_options, false);
  
}

template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
start(int argc, char *argv[])
{
  this->add_workflow_options();
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void 
T_Rigid_blocks_workflow<Traits>::
report_persistent_motifs()
{
  //Create the xml archive to report the motifs in 
  std::ofstream out(this->make_prefixed_filename("persistent_motifs.xml").c_str());

  //Create two Hasse diagrams
  std::ofstream graph_out_one(this->make_prefixed_filename("hasse_diagram_one.dot").c_str());
  std::ofstream graph_out_two(this->make_prefixed_filename("hasse_diagram_two.dot").c_str());
  DAG H1(DAG::MAXIMAL_ROOT_ORIENTATION);
  DAG H2(DAG::MAXIMAL_ROOT_ORIENTATION);

  //Residue sets for the Hasse diagrams
  list<std::pair<unsigned, Residue_set> > motifs_one, motifs_two;

  { // To make sure the archive closes
    Archive ar(out);    
    PSAM_module_collection& psams = (PSAM_module_collection&) this->m_workflow.get_module(this->m_psams);
    Pairwise_structural_alignment_module& ref_alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(this->m_alignment);
    Motif_distance_computer_module& distance = (Motif_distance_computer_module&) this->m_workflow.get_module(this->m_distance_computer);
    Iterative_alignment_module& final_alignment = (Iterative_alignment_module&) this->m_workflow.get_module(this->m_iterative_alignment);
    

    double ref_lRMSD = ref_alignment.get_alignment_lRMSD();
    double ref_sim = ref_alignment.get_similarity_percentage();
    double ref_id = ref_alignment.get_identity_percentage();
    double motif_distance = distance.get_combined_motif_lRMSD();

    double final_lRMSD = final_alignment.get_alignment_engine()->get_lRMSD();
    double final_sim = final_alignment.get_alignment_engine()->get_similarity_percentage();
    double final_id = final_alignment.get_alignment_engine()->get_identity_percentage();
    double final_length = final_alignment.get_alignment_engine()->get_alignment().size();
    double final_score = final_alignment.get_alignment_engine()->get_score();

    ar & boost::serialization::make_nvp("reference_lrmsd", ref_lRMSD);
    ar & boost::serialization::make_nvp("reference_similarity", ref_sim);
    ar & boost::serialization::make_nvp("reference_identity", ref_id);

    ar & boost::serialization::make_nvp("motif_distance", motif_distance);
    ar & boost::serialization::make_nvp("final_lrmsd", final_lRMSD);
    ar & boost::serialization::make_nvp("final_similarity", final_sim);
    ar & boost::serialization::make_nvp("final_identity", final_id);
    ar & boost::serialization::make_nvp("final_alignment_length", final_length);
    ar & boost::serialization::make_nvp("final_score", final_score);

    for(unsigned i = 0; i < psams.get_number_of_modules(); i++)
      {

        if(psams.get_module(i)->is_structural_motif()) // If these conditions are met, we consider this motif interesting
          { 
            Residue_set r1, r2;
            r1 = psams.get_module(i)->get_first_chain_motif_as_residue_set();
            r2 = psams.get_module(i)->get_second_chain_motif_as_residue_set();
            ar & boost::serialization::make_nvp("persistent_motif", *psams.get_module(i));
            motifs_one.push_back(std::make_pair(r1.residues.size(), r1));
            motifs_two.push_back(std::make_pair(r2.residues.size(), r2));
          }
      }
  } // To make sure the archive closes

  erase_twin_motifs(motifs_one);
  erase_twin_motifs(motifs_two);
  
  H1.build_from_partially_ordered_set(motifs_one.begin(), motifs_one.end(), typename Traits::Is_included());
  H2.build_from_partially_ordered_set(motifs_two.begin(), motifs_two.end(), typename Traits::Is_included());

  H1.print_in_dot_format(graph_out_one);
  H2.print_in_dot_format(graph_out_two);

  out.close();
  graph_out_one.close();
  graph_out_two.close(); 
};

template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
erase_twin_motifs(std::list<std::pair<unsigned, Residue_set> >& motifs)
{
  typename std::list<std::pair<unsigned, Residue_set> >::iterator it, jt;
  typename Traits::Is_included includes;
  it = motifs.begin();
  while(it != motifs.end())
    {
      jt = it;
      jt++;
      while(jt != motifs.end())
        {
          if(it->first == jt->first)
            {
              if(includes(it->second, jt->second))
                {
                  it->second.push_back_indices(jt->second.indices);
                  jt = motifs.erase(jt);
                }
              else jt++;
            }
          else jt++;
        }
      it++;
    }
};

//! \endcond

template <class Traits>
template <class PSAM, class GraphModule>
void
T_Rigid_blocks_workflow<Traits>::
initialize_rigid_components_graph_one(PSAM* alignment_module, 
                                      GraphModule* rigid_components_module)
{
  rigid_components_module->get_structure() = alignment_module->get_aligned_structure_1();
  alignment_module->get_first_structure_score_ordering(std::back_inserter(rigid_components_module->get_ordered_residue_pairs()));
  //contact_map_module->set_file_name(s_file_loader->get_input_file_name(0));
}

template <class Traits>
template <class PSAM, class GraphModule>
void
T_Rigid_blocks_workflow<Traits>::
initialize_rigid_components_graph_two(PSAM* alignment_module, 
                                      GraphModule* rigid_components_module)
{
  rigid_components_module->get_structure() = alignment_module->get_aligned_structure_2();
  alignment_module->get_second_structure_score_ordering(std::back_inserter(rigid_components_module->get_ordered_residue_pairs()));
  //contact_map_module->set_file_name(s_file_loader->get_input_file_name(1));
}

template <class Traits>
template <class GraphModule, class MTBAnalyzerModule>
void
T_Rigid_blocks_workflow<Traits>::
initialize_MSW(GraphModule* graph_module,
               MTBAnalyzerModule* morse_smale_module)
{
  morse_smale_module->get_weighted_graph() = graph_module->get_graph();
  morse_smale_module->get_Morse_function() = new typename MTBAnalyzerModule::Morse_function();
}

template <class Traits>
template <class MTBAnalyzerModuleConjunction>
void
T_Rigid_blocks_workflow<Traits>::
set_particles_for_psam(MTBAnalyzerModuleConjunction* morse_smale_modules, 
                       PSAM_module_collection* psam_modules)
{

  std::vector<Individual_PSAM_input> inputs;
  // MTB_analyzer_module* MSW_one = 
  // MTB_analyzer_module* MSW_two = 
  
  Self::compare_persistence_diagrams(morse_smale_modules->get_conjunction_1(), morse_smale_modules->get_conjunction_2(), inputs);
  if(!inputs.empty())
    psam_modules->set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits>
template <class MTBAnalyzerModule>
void
T_Rigid_blocks_workflow<Traits>::
compare_persistence_diagrams(MTBAnalyzerModule* MSW_one,
                            MTBAnalyzerModule* MSW_two,
                            std::vector<Individual_PSAM_input>& inputs)
{
  //needs to be generic so we get the types from the module
  typedef typename MTBAnalyzerModule::Graph Graph;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor Graph_vertex;
  typedef std::vector<Graph_vertex> Connected_component;
  typedef typename MTBAnalyzerModule::Morse_theory_based_analyzer::Persistence_diagram::iterator PD_iterator;

  PD_iterator it_one, it_two;
  //Explore both persistence diagrams
  it_one = MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().begin();
  for(;it_one != MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().end(); it_one++)
    {
      double birth_one = MSW_one->get_Morse_theory_based_analyzer().get_Morse_function_value(it_one->first);
      double death_one = MSW_one->get_Morse_theory_based_analyzer().get_Morse_function_value(it_one->second);

      it_two  = MSW_two->get_Morse_theory_based_analyzer().get_persistence_diagram().begin();

      for(;it_two != MSW_two->get_Morse_theory_based_analyzer().get_persistence_diagram().end(); it_two++)
        {
          double birth_two = MSW_two->get_Morse_theory_based_analyzer().get_Morse_function_value(it_two->first);
          double death_two = MSW_two->get_Morse_theory_based_analyzer().get_Morse_function_value(it_two->second);

          //If the points are within threshold distance of one another, instantiate the modules
          if((death_one - birth_one > 1) && (death_two - birth_two > 1) &&
             ((birth_one - birth_two) * (birth_one - birth_two) +
              (death_one - death_two) * (death_one - death_two) <= s_threshold * s_threshold)) 
            {
              std::vector<Connected_component> v_one, v_two;

              //Get all the connected components before the merge event
              MSW_one->get_Morse_theory_based_analyzer().
                get_sublevelsets_connected_components(death_one, std::back_inserter(v_one));
              MSW_two->get_Morse_theory_based_analyzer().
                get_sublevelsets_connected_components(death_two, std::back_inserter(v_two));

              Self::compare_sublevelsets(std::make_pair(birth_one, death_one),
                                         std::make_pair(birth_two, death_two),
                                         v_one, v_two,
                                         MSW_one->get_weighted_graph(), MSW_two->get_weighted_graph(),
                                         inputs);
            }
        }
    }
  
}



template <class Traits>
template <class Graph, class ConnectedComponent>
void
T_Rigid_blocks_workflow<Traits>::
compare_sublevelsets(std::pair<unsigned, unsigned> persistence_one,
                     std::pair<unsigned, unsigned> persistence_two,
                     std::vector<ConnectedComponent> sublevelsets_one,
                     std::vector<ConnectedComponent> sublevelsets_two,
                     Graph* g_one,
                     Graph* g_two,
                     std::vector<Individual_PSAM_input>& inputs)
{

  typename std::vector<ConnectedComponent>::iterator cc_it_one, cc_it_two;

  // For the moment we compare components of similar sizes
  unsigned min_size = Pairwise_structural_alignment_module::get_size_threshold();
  for(cc_it_one = sublevelsets_one.begin(); cc_it_one != sublevelsets_one.end(); cc_it_one++)
    for(cc_it_two = sublevelsets_two.begin(); cc_it_two != sublevelsets_two.end(); cc_it_two++)
      if(cc_it_one->size() >= min_size && cc_it_two->size() >= min_size
         && std::abs(static_cast<int>(cc_it_one->size()) - static_cast<int>(cc_it_two->size())) < s_size_diff)
        {

          Structure pc_one, pc_two;
          Self::fill_particles_container_from_graph(g_one, cc_it_one->begin(), cc_it_one->end(), pc_one);
          Self::fill_particles_container_from_graph(g_two, cc_it_two->begin(), cc_it_two->end(), pc_two); 
          if(!Self::check_block_domain_homogeneity(pc_one, pc_two)) continue;
          inputs.push_back(Individual_PSAM_input());
          inputs.back().particles_one = pc_one; 
          inputs.back().particles_two = pc_two;
          inputs.back().run_type = Pairwise_structural_alignment_module::LRMSD;
          inputs.back().persistence_one = persistence_one;
          inputs.back().persistence_two = persistence_two;
        }
}


template <class Traits>
template <class Graph, class InputIterator> 
void
T_Rigid_blocks_workflow<Traits>::
fill_particles_container_from_graph(Graph* g, InputIterator begin, InputIterator end, Structure& pc)
{
  //Extract relevant particles from a residue contact history map represented as a graph.
  //The particles are given as a list of graph vertices
  //We are only interested in Carbon alpha particles
  for(; begin != end; begin++)
    pc.push_back((*g)[*begin]); //The particles are now residues
}

template <class Traits>
void 
T_Rigid_blocks_workflow<Traits>::
prepare_motifs_for_distance_computation(PSAM_module_collection* psam_modules,
                                        Motif_distance_computer_module* md_module)
{

  //md_module = new Motif_distance_computer_module();
  for(unsigned i = 0; i < psam_modules->get_number_of_modules(); i++)
    {
      if(psam_modules->get_module(i)->is_structural_motif()) // If these conditions are met, we consider this motif interesting
        {
          Structure* r1;
          Structure* r2;
          r1 = psam_modules->get_module(i)->get_aligned_structure_1();
          r2 = psam_modules->get_module(i)->get_aligned_structure_2();
          if(!Self::check_block_domain_homogeneity(*r1, *r2)) continue;
          md_module->add_motif_pair(std::make_pair(r1, r2));
        }
    }
}

template <class Traits>
void 
T_Rigid_blocks_workflow<Traits>::
seed_iterative_alignment(Motif_distance_computer_module* md_module,
                         Iterative_alignment_module* iterative_alignment_module)
{
  typedef std::pair<int, int> Aligned_pair;
  typedef std::vector<Aligned_pair> Motif;

  std::vector<Motif> motifs;
  md_module->get_all_motifs(std::back_inserter(motifs));

  for(typename std::vector<Motif>::iterator it = motifs.begin();
      it != motifs.end();
      it++)
    {
      std::vector<std::pair<double, Aligned_pair> > seed;
      for(typename Motif::iterator jt = it->begin();
          jt != it->end();
          jt++)
        seed.push_back(std::make_pair(1, *jt));
      iterative_alignment_module->get_seeds().push_back(seed);
    }
};

template <class Traits>
bool
T_Rigid_blocks_workflow<Traits>::
check_block_domain_homogeneity(const Structure& s1, const Structure& s2)
{
  string domain_one = Self::get_main_domain(s1);
  string domain_two = Self::get_main_domain(s2);
  return (domain_one.compare(domain_two) == 0);
}

template <class Traits>
string
T_Rigid_blocks_workflow<Traits>::
get_main_domain(const Structure& s)
{
  std::map<string, unsigned> domain_map;
  unsigned max_domain = 0;
  string largest_domain = "";

  //For each domain create a key: domain, value: num residues map
  for(typename Structure::const_iterator it = s.begin(); it != s.end(); it++)
    {
      string domain = it->get_domain();
      if(domain_map.find(domain) != domain_map.end())
        domain_map[domain]++;
      else
        domain_map[domain] = 1;
    }

  //find the largest represented domain
  for(typename std::map<string, unsigned>::iterator it = domain_map.begin(); it != domain_map.end(); it++)
    if(it->second > max_domain)
      {
        max_domain = it->second;
        largest_domain = it->first;
      }
  return largest_domain;

}


template <class Traits>
template <class InputIterator>
void
T_Rigid_blocks_workflow<Traits>::
load_particles(Structure& pc, Structure_builder builder, InputIterator begin, InputIterator end)
{
  if(!s_disul_filter)
    {
      //Initialize the structures. Filter by domain
      Filter_residues predicate(this->s_domains);
      Residue_filter_iterator f_it_begin(predicate, begin, end);
      Residue_filter_iterator f_it_end(predicate, end, end);
      builder(f_it_begin, f_it_end, pc);
    }
  else
    {
      Filter_residues predicate(this->s_domains);
      //We also wish to filter disulfide bonds in this case
      predicate.filter_disulfides();

      //Locate all disulfide bonds and add them to the filter
      Disulfide_bonds_finder dbf;
      typename Disulfide_bonds_finder::Disulfide_bonds::const_iterator it;
      dbf.add_residues(begin, end);
      dbf.find_disulfide_bonds();
      predicate.add_disulfide_bonds(dbf.get_disulfide_bonds().begin(), dbf.get_disulfide_bonds().end());

      Residue_filter_iterator f_it_begin(predicate, begin, end);
      Residue_filter_iterator f_it_end(predicate, end, end);

      //build the chain
      builder(f_it_begin, f_it_end, pc);
    }
}

template <class Traits>
template <class InputIterator>
void
T_Rigid_blocks_workflow<Traits>::
annotate_particles(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      this->annotate_atoms(begin->atoms_begin(), begin->atoms_end());
      begin++;
    }
};


template <class Traits>
template <class InputIterator>
void
T_Rigid_blocks_workflow<Traits>::
annotate_atoms(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      (*Self::s_annotations_loader)(*begin);
      begin++;
    }
};


template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
initialize(void)
{
  //This function loads and annotates the particles and then initializes the initial PSAM module

  //The module in question
  Pairwise_structural_alignment_module& initial_alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);

  Iterative_alignment_module& final_alignment = (Iterative_alignment_module&) this->m_workflow.get_module(m_iterative_alignment);

  Motif_distance_computer_module& motif_distance_module = (Motif_distance_computer_module&) this->m_workflow.get_module(m_distance_computer);

  //Prepare the domain annotator
  boost::filesystem::path p1(Self::s_file_loader->get_input_file_name(0));
  p1.replace_extension("dom");
  boost::filesystem::path p2(Self::s_file_loader->get_input_file_name(1));
  p2.replace_extension("dom");
  if(boost::filesystem::exists(p1.string()))
    Self::s_annotations_loader->get_second_annotator().add_path(p1.string());
  if(boost::filesystem::exists(p2.string()))
    Self::s_annotations_loader->get_second_annotator().add_path(p2.string());

  //I have to reload because the file name was added only at this point... (above)
  if(boost::filesystem::exists(p1.string()) && boost::filesystem::exists(p2.string()))
    Self::s_annotations_loader->load(this->m_workflow.verbose(), this->m_workflow.log());

  //First annotate the particles!
  Self::s_annotations_loader->get_second_annotator().set_current_molecule(0);
  this->annotate_particles(Self::s_file_loader->get_protein(0).chains_begin()->second.residues_begin(),
                           Self::s_file_loader->get_protein(0).chains_begin()->second.residues_end());

  Self::s_annotations_loader->get_second_annotator().set_current_molecule(1);
  this->annotate_particles(Self::s_file_loader->get_protein(1).chains_begin()->second.residues_begin(),
                           Self::s_file_loader->get_protein(1).chains_begin()->second.residues_end());
  
  //Load the particles
  Structure_builder builder_one(Self::s_file_loader->get_protein(0).chains_begin()->second);
  Structure_builder builder_two(Self::s_file_loader->get_protein(1).chains_begin()->second);
  load_particles(this->m_chain_one,
                 builder_one,
                 Self::s_file_loader->get_protein(0).chains_begin()->second.residues_begin(),
                 Self::s_file_loader->get_protein(0).chains_begin()->second.residues_end());
  load_particles(this->m_chain_two,
                 builder_two,
                 Self::s_file_loader->get_protein(1).chains_begin()->second.residues_begin(),
                 Self::s_file_loader->get_protein(1).chains_begin()->second.residues_end());

  //Store useful information for the rest of the modules
  this->m_shelf.file_name_one = Self::s_file_loader->get_input_file_name(0);
  this->m_shelf.file_name_two = Self::s_file_loader->get_input_file_name(1);
  this->m_shelf.chain_one = Self::s_file_loader->get_protein(0).chains_begin()->first;
  this->m_shelf.chain_two = Self::s_file_loader->get_protein(1).chains_begin()->first;

  //Store reference to the shelf (static)
  Pairwise_structural_alignment_module::get_shelf() = &m_shelf;

  //Initialize the modules
  initial_alignment.get_first_structure() = &this->m_chain_one;
  initial_alignment.get_second_structure() = &this->m_chain_two;
  final_alignment.get_first_structure() = &this->m_chain_one;
  final_alignment.get_second_structure() = &this->m_chain_two;
  motif_distance_module.get_first_structure() = &this->m_chain_one;
  motif_distance_module.get_second_structure() = &this->m_chain_two;

  //All the alignment options are the same
  Iterative_alignment_module::get_substition_matrix_type() = Pairwise_structural_alignment_module::get_substition_matrix_type();
  Iterative_alignment_module::get_alignment_viewer_name() = Pairwise_structural_alignment_module::get_alignment_viewer_name();
  //Iterative_alignment_module::get_percentage_length_type() = Pairwise_structural_alignment_module::get_percentage_length_type();

}

template <class Traits>
string
T_Rigid_blocks_workflow<Traits>::
make_prefixed_filename(const string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
build(void)
{

  // Member module declaration
  Self::s_annotations_loader = this->m_workflow.template add_loader<Annotations_loader>("Annotations Loader");
  Self::s_file_loader = this->m_workflow.template add_loader<File_loader>("Molecule File Loader");
  this->m_alignment = this->m_workflow.template register_module<Pairwise_structural_alignment_module>("Alignment");
  this->m_psams = this->m_workflow. template register_module<PSAM_module_collection>("Alignment");
  this->m_distance_computer = this->m_workflow.template register_module<Motif_distance_computer_module>("Motif distance computer");
  this->m_iterative_alignment = this->m_workflow.template register_module<Iterative_alignment_module>("Iterative alignment");

  // Module declaration

  //two types of contact maps
  Workflow_vertex rcg_one = this->m_workflow.template register_module<Rigid_components_graph_module>("Rigid components graph");
  Workflow_vertex rcg_two = this->m_workflow.template register_module<Rigid_components_graph_module>("Rigid components graph");
  Workflow_vertex contact_map_one = this->m_workflow.template register_module<Contact_map_module>("Incremental residue contact map");
  Workflow_vertex contact_map_two = this->m_workflow.template register_module<Contact_map_module>("Incremental residue contact map");

  //two types of MSWs
  Workflow_vertex MSW_ICM_one = this->m_workflow.template register_module<ICM_MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSW_ICM_two = this->m_workflow.template register_module<ICM_MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSWs_ICM = this->m_workflow.template make_conjunction<ICM_MTB_analyzer_module, ICM_MTB_analyzer_module>(MSW_ICM_one, MSW_ICM_two);

  Workflow_vertex MSW_RCG_one = this->m_workflow.template register_module<RCG_MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSW_RCG_two = this->m_workflow.template register_module<RCG_MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSWs_RCG = this->m_workflow.template make_conjunction<RCG_MTB_analyzer_module, RCG_MTB_analyzer_module>(MSW_RCG_one, MSW_RCG_two);

  // Module set up and flow
  this->m_workflow.get_module(m_psams).set_report_mode(std::ios_base::app);

  //conditional flow
  this->m_workflow.template make_condition<Pairwise_structural_alignment_module,
                                           Rigid_components_graph_module,
                                           Contact_map_module>
    (m_alignment, &Self::use_rigid_component_graph<Pairwise_structural_alignment_module>, //if the user has specified that we should use the rigid component graph
     rcg_one, &Self::initialize_rigid_components_graph_one<Pairwise_structural_alignment_module, Rigid_components_graph_module>, //use that module
     contact_map_one, &Self::initialize_rigid_components_graph_one<Pairwise_structural_alignment_module, Contact_map_module>, //otherwise use the residue contact map module
     "Use rigid component graph", 
     "Ordered set of residue pairs");

  //conditional flow
  this->m_workflow.make_condition<Pairwise_structural_alignment_module,
                                  Rigid_components_graph_module,
                                  Contact_map_module>
    (m_alignment, &Self::use_rigid_component_graph<Pairwise_structural_alignment_module>, //if the user has specified that we should use the rigid component graph
     rcg_two, &Self::initialize_rigid_components_graph_two<Pairwise_structural_alignment_module, Rigid_components_graph_module>, //use that module
     contact_map_two, &Self::initialize_rigid_components_graph_two<Pairwise_structural_alignment_module, Contact_map_module>, //otherwise use the residue contact map module
     "Use rigid component graph", 
     "Ordered set of residue pairs"); 


  //plug the correct graphs in the correct MSW modules
  this->m_workflow.make_module_flow(contact_map_one, MSW_ICM_one, &Self::initialize_MSW<Contact_map_module, ICM_MTB_analyzer_module>, "Graph induced from the Residue contact history map");
  this->m_workflow.make_module_flow(contact_map_two, MSW_ICM_two, &Self::initialize_MSW<Contact_map_module, ICM_MTB_analyzer_module>, "Graph induced from the residue contact history map");

  this->m_workflow.make_module_flow(rcg_one, MSW_RCG_one, &Self::initialize_MSW<Rigid_components_graph_module, RCG_MTB_analyzer_module>, "Graph induced from the rigid components graph");
  this->m_workflow.make_module_flow(rcg_two, MSW_RCG_two, &Self::initialize_MSW<Rigid_components_graph_module, RCG_MTB_analyzer_module>, "Graph induced from the rigid components graph");

  //plug all conditional branches back in
  this->m_workflow.make_module_flow(MSWs_ICM, m_psams, &Self::set_particles_for_psam<ICM_MTB_analyzer_modules>, "Interesting blocks from the Persistence Diagram");
  this->m_workflow.make_module_flow(MSWs_RCG, m_psams, &Self::set_particles_for_psam<RCG_MTB_analyzer_modules>, "Interesting blocks from the Persistence Diagram");

  //finish the flow
  this->m_workflow.make_module_flow(this->m_psams, this->m_distance_computer, &prepare_motifs_for_distance_computation, "Structural motifs.");
  this->m_workflow.make_module_flow(this->m_distance_computer, m_iterative_alignment, &seed_iterative_alignment, "Structural motifs as seeds.");

  // End modules
  this->m_workflow.set_end_module(m_alignment); 
  this->m_workflow.set_end_module(m_psams);
  this->m_workflow.set_end_module(MSW_ICM_one);
  this->m_workflow.set_end_module(MSW_ICM_two);
  this->m_workflow.set_end_module(MSW_RCG_one);
  this->m_workflow.set_end_module(MSW_RCG_two);
  this->m_workflow.set_end_module(m_distance_computer);
  this->m_workflow.set_end_module(m_iterative_alignment);
  this->m_workflow.set_start_module(m_alignment);
}

#endif

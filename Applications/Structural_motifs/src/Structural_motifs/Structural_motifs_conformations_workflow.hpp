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
#ifndef _STRUCTURAL_MOTIFS_CONFORMATIONS_WORKFLOW_HPP_
#define _STRUCTURAL_MOTIFS_CONFORMATIONS_WORKFLOW_HPP_

/**
   \file Structural_motifs_conformations_workflow.hpp

   \brief Generic workflow of \sbl_ref_package{Structural_motifs} for reading the command line options of the applications and running the calculations. 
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

#ifndef _SBL_MODULES_RMSD_COMB_EDGE_WEIGHTED_MODULE_HPP_
#include <SBL/Modules/RMSD_comb_edge_weighted_module.hpp>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_OARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_oarchive.hpp>
#endif

#ifndef _ITERATIVE_ALIGNMENT_MODULE_HPP_
#include "Iterative_alignment_module.hpp"
#endif

#ifndef _SBL_MODULES_FILTRATION_GRAPH_MODULE_HPP_
#include "Filtration_graph_module.hpp"
#endif

#ifndef _SBL_MODULES_PAIRWISE_STRUCTURAL_ALIGNMENT_MODULE_HPP_
#include "Pairwise_structural_alignment_module.hpp"
#endif

#ifndef _SBL_MODULES_D_FAMILY_MATCHING_FOR_CONFORMATIONS_MODULE_HPP_
#include "D_Family_matching_for_conformations_module.hpp"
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

//List of classes
template <class Traits> 
class T_Structural_motifs_conformations_workflow;

/**
   \sbl_add_package_main_class{Structural_motifs, T_Structural_motifs_conformations_workflow,
   Generic workflow of \sbl_ref_package{Structural_motifs} for reading the command line options of the applications and running the calculations.,

  
   \details This workflow instantiates one loader and three types of modules:
  
   \li T_Structural_motifs_conformations_workflow_workflow::File_loader : loads the input particles from a given file. The two structures should be
   the same protein in two different conformations
   
   \li Pairwise_structural_alignment_module (PSAM): Finds all common residues between the two conformations. Then computes the 
   Distance Difference Matrix (DDM) and orders the residues with respect to a their distance differences. Also can compute molecular distances 
   in order to rank results.

   \li Incremental_residue_contact_map_module: Upon inserting residues following the pre-computed order in an Alpha-complex\, builds a structure 
   (the so called Incremental residue contact map) which records the apparition and fusion of connected components. 

   \li Morse_theory_based_analyzer: Builds a persistence diagram and a disconnectivity forest from the previously computed 
   incremental residue contact map. XRT: Is there a copydoc somewhere?

   \li D_Family_matching_for_conformations_module : Computes the D family matching between two sets of connected components. 
   
   \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Structural_motifs} (see T_Structural_motifs_conformations_traits).   
   
   }
*/
template <class Traits>
class T_Structural_motifs_conformations_workflow
{

  //Types

public:

  typedef T_Structural_motifs_conformations_workflow<Traits>                                                                   Self;

  

  //--------------------- Traits requirements -----------------//

  

  //! Follows the concept \sbl_ref_package{ParticleAnnotator} 
  typedef typename Traits::Annotations_loader                                                                                  Annotations_loader;

  //! Follows the concept \sbl_ref_package{MolecularGeometryLoader} and it can be either SBL::IO::T_Molecular_system_loader when the input is a PDB file\, or SBL::Models::T_Spheres_3_file_loader when the input is a file listing spheres.
  typedef typename Traits::File_loader                                                                                         File_loader;

  //XRT: Useless or depreciated?
  typedef typename Traits::Residue                                                                                             Residue;

  //! A container for residues (usually a vector)
  typedef typename Traits::Structure                                                                                           Structure;

  //! An Molecular model
  typedef typename Traits::Molecular_model                                                                                     Molecular_model;

  typedef typename Molecular_model::Chain::Residues_iterator                                                                          Residues_iterator;

  typedef typename Traits::Intersection_graph                                                                                  Intersection_graph;

  typedef typename boost::graph_traits<Intersection_graph>::vertex_descriptor                                                  Intersection_graph_vertex;

  //! The so called alpha complex
  typedef typename Traits::Alpha_complex                                                                                       Alpha_complex;

  //! A set containing PDB residue sequence numbers, used to build the so called Hasse diagram
  typedef typename Traits::Residue_set                                                                                         Residue_set;

  //! A directed acyclic graph (for the representation of the so called Hasse diagram)
  typedef typename Traits::DAG                                                                                                 DAG;

  //! A small functor to find disulfide bonds in the structures
  typedef typename Traits::Disulfide_bonds_finder                                                                              Disulfide_bonds_finder;

  //! A structure to store information which can be accessed by any module
  typedef typename Traits::Shelf                                                                                               Shelf;

  typedef typename Traits::Alignment_residue                                                                                   Alignment_residue;

  typedef typename Traits::Alignment_engine                                                                                    Alignment_engine;

  //! A builder for the structures used in the alignment
  typedef typename Traits::Structure_builder                                                                                   Structure_builder;

  //--------------------- Modules -----------------------------//


  //! A functor to set the multiple so called rigid blocks which need to be aligned
  class Set_blocks_for_PSAM;

  //! A functor to set the rigid blocks found in the PD comparison phase to be compared using the D family matching algorithm
  class Set_clusters_for_DFM;

  //! A functor to set the seeds for the iterative alignment modules
  class Set_seeds_for_iterative_alignment;

  //! Iterative alignment
  typedef SBL::Modules::T_Iterative_alignment_module<Traits>                                                                                 Iterative_alignment_module;

  typedef typename Iterative_alignment_module::Seed_type                                                                       Seed_type;

  typedef SBL::Modules::T_Modules_collection<Iterative_alignment_module,
                                             Set_seeds_for_iterative_alignment>                                                Iterative_alignment_module_collection;

  //! Structural alignment
  typedef SBL::Modules::T_Pairwise_structural_alignment_module<Traits, Alignment_engine>                                       Pairwise_structural_alignment_module;

  //! D family matching
  typedef SBL::Modules::T_D_Family_matching_for_conformations_module<Traits>                                                   D_Family_matching_module;

  //! A collection of modules to compute several D-fam matchings
  typedef SBL::Modules::T_Modules_collection<D_Family_matching_module, 
                                             Set_clusters_for_DFM>                                                             DFM_module_collection;

  //! A collection of modules to compute several pairwise structural alignments
  typedef SBL::Modules::T_Modules_collection<Pairwise_structural_alignment_module, 
                                             Set_blocks_for_PSAM>                                                              PSAM_module_collection;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Filtration_graph_module<Traits,
                                                  typename Traits::Filtration_graph_builder_CD>                                Filtration_graph_CD_module;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Filtration_graph_module<Traits,
                                                  typename Traits::Filtration_graph_builder_SFD>                               Filtration_graph_SFD_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<Traits,
                                                                                       typename Traits::Filtration_graph_SFD,
                                                                                       typename Traits::Get_weight_for_SFD>    MTB_analyzer_SFD_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module<Traits,
                                                                                typename Traits::Filtration_graph_CD,
                                                                                typename Traits::Get_weight_for_CD>            MTB_analyzer_CD_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<MTB_analyzer_SFD_module, MTB_analyzer_SFD_module>                                 MTB_analyzer_SFD_modules;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<MTB_analyzer_CD_module, MTB_analyzer_CD_module>                                   MTB_analyzer_CD_modules;

  //! To compute the weighted lRMSD between two structures.
  typedef SBL::Modules::T_RMSD_comb_edge_weighted_module<Traits>                                                                  RMSD_comb_module;

  //--------------------- Other requirements ------------------//


  //! A predicate for filter iterators
  class Filter_residues;

  //! A filter iterator to remove disulfide bonds from the comparison
  typedef boost::filter_iterator<Filter_residues, Residues_iterator>                                                           Residue_filter_iterator; 

  //! An xml output archive to record the results
  // typedef SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Traits::Atom>         Archive;

  typedef boost::archive::xml_oarchive                                                                                         Archive;

  //! The input for an individual Pairwise structural alignment module
  struct Individual_PSAM_input
  {
    Structure particles_one;
    Structure particles_two;
    std::pair<double, double> persistence_one;
    std::pair<double, double> persistence_two;    
  };

  //! The input for an individual Pairwise structural alignment module
  struct Individual_DFM_input
  {
    std::vector<Structure> connected_components_one;
    std::vector<Structure> connected_components_two;
    std::pair<double, double> persistence_one;
    std::pair<double, double> persistence_two;    
  };

  struct Individual_IA_input
  {
    std::vector<Seed_type> seeds;
    Structure* struct_1;
    Structure* struct_2;
  };


private:
  
  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                                                                 Workflow_vertex;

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

  //! Alignment module collection. To compute the final results
  Workflow_vertex                              m_psams; 

  //! The distance computer. To report the distance in the same .xml file as other informations.
  Workflow_vertex                              m_distance_computer;

  //! The local iterative alignments
  Workflow_vertex                              m_iterative_aligners;

  //! The first structure to be compared.
  static Structure                             s_chain_one;

  //! The second structure to be compared.
  static Structure                             s_chain_two;

  //! The structure to store useful information accessible for any module
  static Shelf                                 s_shelf;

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

  //! The max intersection for the d-fam matching
  static unsigned                              s_intersection_threshold;

  //! Use the rigid component graph rather than the incremental contact map
  static bool                                  s_sfd_filtration;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Structural_motifs_conformations_workflow(const std::string& application_name, const std::string& specific_help);

  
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
  template <class GraphModule>
  static inline void initialize_filtration_graph_one(Pairwise_structural_alignment_module* alignment_module,
                                                     GraphModule* filtration_graph_module);

  template <class GraphModule>
  static inline void initialize_filtration_graph_two(Pairwise_structural_alignment_module* alignment_module, 
                                                     GraphModule* filtration_graph_module);

  static inline bool use_sfd_filtration(Pairwise_structural_alignment_module* alignment_module) {return Self::s_sfd_filtration; };

  //! Initialize the Morse Theory based analyzer
  template <class GraphModule, class MTBAnalyzerModule>
  static inline void initialize_MSW(GraphModule* graph_module,
                                    MTBAnalyzerModule* morse_smale_module);

  template <class MTBAnalyzerModule>
  static inline void set_inputs_for_dfm(MTBAnalyzerModule* morse_smale_modules, 
                                        DFM_module_collection* dfm_modules);

  template <class MTBAnalyzerModule>
  static inline void compare_persistence_diagrams(MTBAnalyzerModule* MSW_one,
                                                  MTBAnalyzerModule* MSW_two,
                                                  std::vector<Individual_DFM_input>& inputs);

  //! Fill the given particle container from particles contained in the input weighted graph vertices
  template <class Graph, class InputIterator>
  static inline void fill_particles_container_from_graph(Graph* g,
                                                         InputIterator begin, InputIterator end, 
                                                         Structure& pc);

  //! Get the connected component sublevel sets of a Persistence diagram
  // as a vector of structures
  template <class MTBAnalyzerModule>
  inline static void get_sublevelsets_as_structures(MTBAnalyzerModule* MSW, double death_date,
                                                    std::vector<Structure>& structures); 

  //! Set the input for the final pairwise structural alignment
  static inline void set_inputs_for_psam(DFM_module_collection* dfm_modules,
                                         PSAM_module_collection* psam_modules);

  //! Build the motif graph and compute flexible lRMSD
  static inline void prepare_motifs_for_distance_computation(PSAM_module_collection* psam_modules,
                                                             RMSD_comb_module* md_module);
 
  static inline void seed_iterative_alignments(RMSD_comb_module* md_module,
                                               Iterative_alignment_module_collection* iterative_alignment_module);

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
  template <class InputIterator>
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

};//end class T_Structural_motifs_conformations

//Implementation

//Static variable initialiation

template <class Traits>
typename T_Structural_motifs_conformations_workflow<Traits>::File_loader*
T_Structural_motifs_conformations_workflow<Traits>::s_file_loader;

template <class Traits>
typename T_Structural_motifs_conformations_workflow<Traits>::Annotations_loader*
T_Structural_motifs_conformations_workflow<Traits>::s_annotations_loader;

template <class Traits>
typename T_Structural_motifs_conformations_workflow<Traits>::Shelf
T_Structural_motifs_conformations_workflow<Traits>::s_shelf;

template <class Traits>
double
T_Structural_motifs_conformations_workflow<Traits>::s_threshold = 20;

template <class Traits>
bool
T_Structural_motifs_conformations_workflow<Traits>::s_disul_filter = false;

template <class Traits>
unsigned
T_Structural_motifs_conformations_workflow<Traits>::s_size_diff = 10;

template <class Traits>
unsigned
T_Structural_motifs_conformations_workflow<Traits>::s_intersection_threshold = 0;

template <class Traits>
typename T_Structural_motifs_conformations_workflow<Traits>::
Structure
T_Structural_motifs_conformations_workflow<Traits>::s_chain_one;

template <class Traits>
typename T_Structural_motifs_conformations_workflow<Traits>::
Structure
T_Structural_motifs_conformations_workflow<Traits>::s_chain_two;

template <class Traits>
std::vector<string>
T_Structural_motifs_conformations_workflow<Traits>::s_domains;

template <class Traits>
bool
T_Structural_motifs_conformations_workflow<Traits>::s_sfd_filtration = false;


template <class Traits>
class T_Structural_motifs_conformations_workflow<Traits>::
  Set_seeds_for_iterative_alignment
{
public:
  void operator()(Iterative_alignment_module& ia_module, Individual_IA_input& input) const
  {
    //add the seeds
    std::copy(input.seeds.begin(), input.seeds.end(), std::back_inserter(ia_module.get_seeds()));
    //add the references to the full structures
    ia_module.get_first_structure() = input.struct_1;
    ia_module.get_second_structure() = input.struct_2;
    ia_module.get_shelf() = &Self::s_shelf;
  }
};


template <class Traits>
class T_Structural_motifs_conformations_workflow<Traits>::
  Set_clusters_for_DFM
{
public:
  void operator()(D_Family_matching_module& dfm_module, Individual_DFM_input& input) const
  {
    //Get the module intersection graph
    Intersection_graph*& g = dfm_module.get_graph();
    g = new Intersection_graph();

    //add the vertices of the first graph part
    this->add_vertices(g, input.connected_components_one, 1);

    //add the vertices of the second graph part
    this->add_vertices(g, input.connected_components_two, 2);

    //add the edges
    this->add_edges(g);

    dfm_module.set_persistence_one(input.persistence_one);
    dfm_module.set_persistence_two(input.persistence_two);

    ostringstream oss;
    oss << "p_one_" << input.persistence_one.first << "-" << input.persistence_one.second 
        << "p_two_" << input.persistence_two.first << "-" << input.persistence_two.second;
    std::string name = oss.str() ;
    while(name.find_first_of(".") != std::string::npos)
      {
        std::size_t pos = name.find_first_of(".");
        name = name.replace(pos, 1, "_dot_");
      }
    dfm_module.set_module_instance_name(name);
  }

private:

  void add_vertices(Intersection_graph* g, std::vector<Structure> connected_components, unsigned part) const
  {
    unsigned cluster_index = 0;
    typename std::vector<Structure>::iterator it;
    for(it = connected_components.begin(); it != connected_components.end(); it++)
      {
        Intersection_graph_vertex u = boost::add_vertex(*g);
        (*g)[u].structure = *it;
        (*g)[u].cluster_index = cluster_index;
        (*g)[u].part = part;
        (*g)[u].meta_index = -1;
        cluster_index++;
      }
  }

  void add_edges(Intersection_graph* g) const
  {
    typename boost::graph_traits <Intersection_graph>::vertex_iterator
      vi_one, vend_one, vi_two, vend_two;
          
    for (boost::tie(vi_one, vend_one) = boost::vertices(*g); vi_one != vend_one; ++vi_one)
      {
        //vi_one iterates over the first part of the graph
        if((*g)[*vi_one].part == 2) continue;

        for (boost::tie(vi_two, vend_two) = boost::vertices(*g); vi_two != vend_two; ++vi_two)
          {
            //vi_two iterates over the second part of the graph
            if((*g)[*vi_two].part == 1) continue;

            //if the weight is greater than the threshold, we add the edge
            unsigned weight = this->get_weight((*g)[*vi_one].structure, (*g)[*vi_two].structure);
            if (weight > s_intersection_threshold)
              boost::add_edge(*vi_one, *vi_two, weight, *g);
          }
      }
  }

  unsigned get_weight(const Structure& struct_one, const Structure& struct_two) const
  {
    unsigned weight = 0;

    for(typename Structure::const_iterator it_one = struct_one.begin(); it_one != struct_one.end(); it_one++)
      for(typename Structure::const_iterator it_two = struct_two.begin(); it_two != struct_two.end(); it_two++)
        if(it_one->residue_sequence_number() == it_two->residue_sequence_number())
          weight++;

    return weight;
  }
};

template <class Traits>
class T_Structural_motifs_conformations_workflow<Traits>::
  Set_blocks_for_PSAM
{
public:
  void operator()(Pairwise_structural_alignment_module& psam_module, Individual_PSAM_input& input) const
  {
    psam_module.get_first_structure() = new Structure(input.particles_one.begin(), input.particles_one.end());
    psam_module.get_second_structure() = new Structure(input.particles_two.begin(), input.particles_two.end());
    psam_module.set_run_type(Pairwise_structural_alignment_module::LRMSD);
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
class T_Structural_motifs_conformations_workflow<Traits>::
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
  
  Filter_residues(const Filter_residues& other)
  {
    std::copy(other.domains_cbegin(), other.domains_cend(), std::back_inserter(this->m_domains));
    std::copy(other.filtered_residues_cbegin(), other.filtered_residues_cend(), std::back_inserter(this->m_filtered_residues));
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
  typename std::vector<string>::const_iterator domains_cbegin() const {return this->m_domains.cbegin(); };
  typename std::vector<string>::const_iterator domains_cend() const {return this->m_domains.cend(); };
  
  typename std::vector<unsigned>::iterator filtered_residues_begin() {return this->m_filtered_residues.begin(); };
  typename std::vector<unsigned>::iterator filtered_residues_end() {return this->m_filtered_residues.end(); };
  typename std::vector<unsigned>::const_iterator filtered_residues_cbegin() const {return this->m_filtered_residues.cbegin(); };
  typename std::vector<unsigned>::const_iterator filtered_residues_cend() const {return this->m_filtered_residues.cend(); };
  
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

};//end class Filter_residues


//Constructors

template <class Traits>
T_Structural_motifs_conformations_workflow<Traits>::
T_Structural_motifs_conformations_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Structural_motifs is an application to compare two protein structures and find blocks of increased rigidity.\n" + specific_help);
  
  this->build();
}

//! \cond INTERNAL_PUBLIC_METHODS


template <class Traits>
void
T_Structural_motifs_conformations_workflow<Traits>::
add_workflow_options()
{
  this->m_options = new boost::program_options::options_description("Motif options"); 
  this->m_options->add_options()
    ("dist-threshold",
     boost::program_options::value<double>(&this->s_threshold)->default_value(20),
     "The maximum distance between two comparable points in the persistence diagrams (only for SFD filtration).")
    ("size-diff",
     boost::program_options::value<unsigned>(&this->s_size_diff)->default_value(10),
     "The maximum size difference between two comparable blocks"
     )
    ("intersection-threshold",
     boost::program_options::value<unsigned>(&this->s_intersection_threshold)->default_value(0),
     "Intersection threshold for edges in the intersection graph. ")
    ("filter-disulfides",
     boost::program_options::bool_switch(&this->s_disul_filter)->default_value(false),
     "Filter the disulfides out. ")
    ("domains",
     boost::program_options::value<std::vector<string> >(&this->s_domains)->multitoken()->default_value(std::vector<string>{"ALL"}, "ALL"),
     "Keep only the specified domains for the comparison. By default takes all.")
    ("use-sfd-filtration",
     boost::program_options::bool_switch(&this->s_sfd_filtration)->default_value(false),
     "Use the space filling model filtration rather than the conserved distances. ");
  this->m_workflow.add_options_xrt(this->m_options, false);

}

template <class Traits>
void
T_Structural_motifs_conformations_workflow<Traits>::
start(int argc, char *argv[])
{
  this->add_workflow_options();
  this->m_workflow.parse_command_line(argc, argv);

  if(!Self::s_sfd_filtration) {
    Self::s_threshold = 0;
  }

  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void 
T_Structural_motifs_conformations_workflow<Traits>::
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
    PSAM_module_collection& psams = (PSAM_module_collection&) this->m_workflow.get_module(m_psams);
    Pairwise_structural_alignment_module& ref_alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);
    RMSD_comb_module& distance = (RMSD_comb_module&) this->m_workflow.get_module(this->m_distance_computer);
    double ref_lRMSD = ref_alignment.get_alignment_lRMSD();
    double ref_sim = ref_alignment.get_similarity_percentage();
    double ref_id = ref_alignment.get_identity_percentage();
    double RMSD_comb = distance.get_combined_motif_lRMSD();

    ar & boost::serialization::make_nvp("reference_lrmsd", ref_lRMSD);
    ar & boost::serialization::make_nvp("reference_similarity", ref_sim);
    ar & boost::serialization::make_nvp("reference_identity", ref_id);
    ar & boost::serialization::make_nvp("RMSD_comb", RMSD_comb);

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
T_Structural_motifs_conformations_workflow<Traits>::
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
template <class GraphModule> 
void
T_Structural_motifs_conformations_workflow<Traits>::
initialize_filtration_graph_one(Pairwise_structural_alignment_module* alignment_module, 
                                      GraphModule* rigid_components_module)
{
  rigid_components_module->get_structure() = alignment_module->get_aligned_structure_1();
  alignment_module->get_first_structure_score_ordering(std::back_inserter(rigid_components_module->get_ordered_residue_pairs()));
  //contact_map_module->set_file_name(s_file_loader->get_loaded_file_paths()[0]);
}

template <class Traits>
template <class GraphModule>
void
T_Structural_motifs_conformations_workflow<Traits>::
initialize_filtration_graph_two(Pairwise_structural_alignment_module* alignment_module, 
                                      GraphModule* rigid_components_module)
{
  rigid_components_module->get_structure() = alignment_module->get_aligned_structure_2();
  alignment_module->get_second_structure_score_ordering(std::back_inserter(rigid_components_module->get_ordered_residue_pairs()));
  //contact_map_module->set_file_name(s_file_loader->get_input_file_name(1));
}

template <class Traits>
template <class GraphModule, class MTBAnalyzerModule>
void
T_Structural_motifs_conformations_workflow<Traits>::
initialize_MSW(GraphModule* contact_map_module,
               MTBAnalyzerModule* morse_smale_module)
{
  morse_smale_module->get_weighted_graph() = contact_map_module->get_graph();
  morse_smale_module->get_Morse_function() = new typename MTBAnalyzerModule::Morse_function();
}

template <class Traits>
template <class MTBAnalyzerModules>
void
T_Structural_motifs_conformations_workflow<Traits>::
set_inputs_for_dfm(MTBAnalyzerModules* morse_smale_modules, 
                   DFM_module_collection* dfm_modules)
{
  std::vector<Individual_DFM_input> inputs;

  Self::compare_persistence_diagrams(morse_smale_modules->get_conjunction_1(), morse_smale_modules->get_conjunction_2(), inputs);

  if(!inputs.empty())
    dfm_modules->set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits>
template <class MTBAnalyzerModule>
void
T_Structural_motifs_conformations_workflow<Traits>::
compare_persistence_diagrams(MTBAnalyzerModule* MSW_one,
                             MTBAnalyzerModule* MSW_two,
                             std::vector<Individual_DFM_input>& inputs)
{
  typedef typename MTBAnalyzerModule::Morse_theory_based_analyzer::Persistence_diagram::iterator PD_iterator;

  PD_iterator it_one, it_two;

  it_one = MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().begin();
  for(;it_one != MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().end(); it_one++)
    {
      double birth_one = MSW_one->get_Morse_theory_based_analyzer().
        get_Morse_function_value(it_one->first);
      double death_one = MSW_one->get_Morse_theory_based_analyzer().
        get_Morse_function_value(it_one->second);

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
              std::vector<Structure> connected_components_one;
              std::vector<Structure> connected_components_two;
              get_sublevelsets_as_structures(MSW_one, death_one, connected_components_one);
              get_sublevelsets_as_structures(MSW_two, death_two, connected_components_two);
              inputs.push_back(Individual_DFM_input());
              inputs.back().connected_components_one = connected_components_one;
              inputs.back().connected_components_two = connected_components_two;
              inputs.back().persistence_one = std::make_pair(birth_one, death_one);
              inputs.back().persistence_two = std::make_pair(birth_two, death_two);
            }
        }
    }
  
}

template <class Traits>
void 
T_Structural_motifs_conformations_workflow<Traits>::
set_inputs_for_psam(DFM_module_collection* dfm_modules, 
                    PSAM_module_collection* psam_modules)
{
  std::vector<Individual_PSAM_input> inputs;

  for(unsigned i = 0; i < dfm_modules->get_number_of_modules(); i++)
    {
      std::pair<double, double> persistence_one = dfm_modules->get_module(i)->get_persistence_one();
      std::pair<double, double> persistence_two = dfm_modules->get_module(i)->get_persistence_two();
      typename D_Family_matching_module::Comparable_structures cs = dfm_modules->get_module(i)->get_comparable_structures();
      for(typename D_Family_matching_module::Comparable_structures::iterator it = cs.begin();
          it != cs.end();
          it++)
        {
          //No use performing an alignment if the blocks are too small... 
          if((it->first).size() < Pairwise_structural_alignment_module::get_size_threshold()
             || (it->second).size() < Pairwise_structural_alignment_module::get_size_threshold())
            continue;

          inputs.push_back(Individual_PSAM_input());
          inputs.back().particles_one = it->first;
          inputs.back().particles_two = it->second;
          inputs.back().persistence_one = persistence_one;
          inputs.back().persistence_two = persistence_two;
        }
    }

  //set the inputs of the pairwise structural alignment modules (if there are any)
  if(!inputs.empty())
    psam_modules->set_individual_inputs(inputs.begin(), inputs.end());

}

template <class Traits>
void 
T_Structural_motifs_conformations_workflow<Traits>::
prepare_motifs_for_distance_computation(PSAM_module_collection* psam_modules,
                                        RMSD_comb_module* md_module)
{

  for(unsigned i = 0; i < psam_modules->get_number_of_modules(); i++)

    {
      if(psam_modules->get_module(i)->is_structural_motif()) // If these conditions are met, we consider this motif interesting
        {
          Structure* r1;
          Structure* r2;
          r1 = psam_modules->get_module(i)->get_aligned_structure_1();
          r2 = psam_modules->get_module(i)->get_aligned_structure_2();
          md_module->add_motif_pair(std::make_pair(r1, r2));
        }
    }
}

template <class Traits>
void
T_Structural_motifs_conformations_workflow<Traits>::
seed_iterative_alignments(RMSD_comb_module* md_module,
                          Iterative_alignment_module_collection* ia_modules)
{
  typedef std::pair<int, int> Aligned_pair;
  typedef std::vector<Aligned_pair> Motif;

  std::vector<Individual_IA_input> inputs;

  for(std::size_t i = 0; i < md_module->get_num_components(); i++)
    { 
      inputs.push_back(Individual_IA_input());

      std::vector<Motif> motifs;
      md_module->get_component_motifs(i, std::back_inserter(motifs));
      for(typename std::vector<Motif>::iterator it = motifs.begin();
          it != motifs.end();
          it++)
        {
          Seed_type seed;
          for(typename Motif::iterator jt = it->begin();
              jt != it->end();
              jt++)
            seed.push_back(std::make_pair(1.0, *jt));

          inputs.back().seeds.push_back(seed);
        }

      inputs.back().struct_1 = &s_chain_one;
      inputs.back().struct_2 = &s_chain_two;
    }

  if(!inputs.empty())
    ia_modules->set_individual_inputs(inputs.begin(), inputs.end());
};


template <class Traits>
template <class MTBAnalyzerModule>
void
T_Structural_motifs_conformations_workflow<Traits>::
get_sublevelsets_as_structures(MTBAnalyzerModule* MSW, double death_date,
                               std::vector<Structure>& structures)  
{
  typedef typename MTBAnalyzerModule::Graph Graph;
  typedef typename boost::graph_traits<Graph>::vertex_descriptor Graph_vertex;
  typedef std::vector<Graph_vertex> Connected_component;

  Graph* g = MSW->get_weighted_graph();
  std::vector<Connected_component> sublevelsets_cc;

  MSW->get_Morse_theory_based_analyzer().
    get_sublevelsets_connected_components(death_date, std::back_inserter(sublevelsets_cc));

  for(typename std::vector<Connected_component>::const_iterator cc_it = sublevelsets_cc.begin();
      cc_it != sublevelsets_cc.end();
      cc_it++)
    {
      Structure pc;
      fill_particles_container_from_graph(g, cc_it->begin(), cc_it->end(), pc);
      structures.push_back(pc);
    }
}

template <class Traits>
template <class Graph, class InputIterator> 
void
T_Structural_motifs_conformations_workflow<Traits>::
fill_particles_container_from_graph(Graph* g, InputIterator begin, InputIterator end, Structure& pc)
{
  //Extract relevant particles from a residue contact history map represented as a graph.
  //The particles are given as a list of graph vertices
  //We are only interested in Carbon alpha particles
  for(; begin != end; begin++)
    pc.push_back((*g)[*begin]); //The particles are now residues
}

// template <class Traits>
// template <
// void
// T_Structural_motifs_conformations_workflow<Traits>::
// fill_particles_container_from_graph(Contact_history_map* g, const Connected_component& vertices, Structure& pc)
// {
//   //Extract relevant residues from a residue contact history map represented as a graph.
//   //The residues are given as a list of graph vertices
//   typename Connected_component::const_iterator it;
//   for(it = vertices.begin(); it != vertices.end(); it++)
//     pc.push_back((*g)[*it]); 
// }

template <class Traits>
template <class InputIterator>
void
T_Structural_motifs_conformations_workflow<Traits>::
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
T_Structural_motifs_conformations_workflow<Traits>::
annotate_particles(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      this->annotate_atoms(begin->residue()->atoms_begin(), begin->residue()->atoms_end());
      begin++;
    }
};


template <class Traits>
template <class InputIterator>
void
T_Structural_motifs_conformations_workflow<Traits>::
annotate_atoms(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      // Use the functor to annotate atoms
      (*s_annotations_loader)(*begin);
      begin++;
    }
};


template <class Traits>
void
T_Structural_motifs_conformations_workflow<Traits>::
initialize(void)
{
  //This function loads and annotates the particles and then initializes the initial PSAM module

  //The module in question
  Pairwise_structural_alignment_module& alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);
  RMSD_comb_module& md_module = (RMSD_comb_module&) this->m_workflow.get_module(m_distance_computer);


  //Load the particles
  Structure_builder builder_one(Self::s_file_loader->get_protein_representations()[0]->chains_begin()->second);
  Structure_builder builder_two(Self::s_file_loader->get_protein_representations()[1]->chains_begin()->second);
  load_particles(Self::s_chain_one, builder_one,
                 Self::s_file_loader->get_protein_representations()[0]->chains_begin()->second.residues_begin(),
                 Self::s_file_loader->get_protein_representations()[0]->chains_begin()->second.residues_end());
  load_particles(Self::s_chain_two, builder_two,
                 Self::s_file_loader->get_protein_representations()[1]->chains_begin()->second.residues_begin(),
                 Self::s_file_loader->get_protein_representations()[1]->chains_begin()->second.residues_end());

  //Store useful information for the rest of the modules
  this->s_shelf.file_name_one = Self::s_file_loader->get_molecular_system_loader().get_loaded_file_paths()[0];
  this->s_shelf.file_name_two = Self::s_file_loader->get_molecular_system_loader().get_loaded_file_paths()[1];
  this->s_shelf.chain_one = Self::s_file_loader->get_protein_representations()[0]->chains_begin()->first;
  this->s_shelf.chain_two = Self::s_file_loader->get_protein_representations()[1]->chains_begin()->first;

  //Store reference to the shelf (static)
  alignment.get_shelf() = &s_shelf;


  //Annotate the particles
  boost::filesystem::path p1(Self::s_file_loader->get_molecular_system_loader().get_loaded_file_paths()[0]);
  p1.replace_extension("dom");
  boost::filesystem::path p2(Self::s_file_loader->get_molecular_system_loader().get_loaded_file_paths()[1]);
  p2.replace_extension("dom");
  if(boost::filesystem::exists(p1.string()))
    s_annotations_loader->get_second_annotator().add_path(p1.string());
  if(boost::filesystem::exists(p2.string()))
    s_annotations_loader->get_second_annotator().add_path(p2.string());
  
  //I have to reload because the file name was added only at this point... (above)
  if(boost::filesystem::exists(p1.string()) && boost::filesystem::exists(p2.string()))
    s_annotations_loader->load(this->m_workflow.verbose(), this->m_workflow.log());

  s_annotations_loader->get_second_annotator().set_current_molecule(0);
  this->annotate_particles(Self::s_chain_one.begin(), Self::s_chain_one.end());
  s_annotations_loader->get_second_annotator().set_current_molecule(1);
  this->annotate_particles(Self::s_chain_two.begin(), Self::s_chain_two.end());

  //Initialize the module
  alignment.get_first_structure() = &Self::s_chain_one;
  alignment.get_second_structure() = &Self::s_chain_two;
  md_module.get_first_structure() = &Self::s_chain_one;
  md_module.get_second_structure() = &Self::s_chain_two;
}

template <class Traits>
string
T_Structural_motifs_conformations_workflow<Traits>::
make_prefixed_filename(const string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Structural_motifs_conformations_workflow<Traits>::
build(void)
{

  // Member module declaration
  this->s_annotations_loader = this->m_workflow.template add_loader<Annotations_loader>("Annotations Loader");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Molecule File Loader");
  this->m_alignment = this->m_workflow.template register_module<Pairwise_structural_alignment_module>("Alignment");
  this->m_psams = this->m_workflow. template register_module<PSAM_module_collection>("Alignment");
  this->m_distance_computer = this->m_workflow.template register_module<RMSD_comb_module>("Motif distance computer");
  this->m_iterative_aligners = this->m_workflow.template register_module<Iterative_alignment_module_collection>("Iterative alignment");

  // Module declaration

  //two types of contact maps
  Workflow_vertex cd_one = this->m_workflow.template register_module<Filtration_graph_CD_module>("CD");
  Workflow_vertex cd_two = this->m_workflow.template register_module<Filtration_graph_CD_module>("CD");
  Workflow_vertex sfd_one = this->m_workflow.template register_module<Filtration_graph_SFD_module>("SFD");
  Workflow_vertex sfd_two = this->m_workflow.template register_module<Filtration_graph_SFD_module>("SFD");

  //two types of MSWs
  Workflow_vertex MSW_SFD_one = this->m_workflow.template register_module<MTB_analyzer_SFD_module>("Morse Theory Based Analysis");
  Workflow_vertex MSW_SFD_two = this->m_workflow.template register_module<MTB_analyzer_SFD_module>("Morse Theory Based Analysis");
  Workflow_vertex MSWs_SFD = this->m_workflow.template make_conjunction<MTB_analyzer_SFD_module, MTB_analyzer_SFD_module>(MSW_SFD_one, MSW_SFD_two);

  Workflow_vertex MSW_CD_one = this->m_workflow.template register_module<MTB_analyzer_CD_module>("Morse Theory Based Analysis");
  Workflow_vertex MSW_CD_two = this->m_workflow.template register_module<MTB_analyzer_CD_module>("Morse Theory Based Analysis");
  Workflow_vertex MSWs_CD = this->m_workflow.template make_conjunction<MTB_analyzer_CD_module, MTB_analyzer_CD_module>(MSW_CD_one, MSW_CD_two);


  Workflow_vertex DFMs = this->m_workflow.template register_module<DFM_module_collection>("D-Family matching");

  // Module set up and flow
  this->m_workflow.get_module(m_psams).set_report_mode(std::ios_base::app);

  //conditional flow: PSAM -> if TRUE go to Rigid component graph ELSE go to Contact map
  this->m_workflow.template make_condition<Pairwise_structural_alignment_module,
                                           Filtration_graph_SFD_module,
                                           Filtration_graph_CD_module>
    (m_alignment, &Self::use_sfd_filtration, //if the user has specified that we should use the space filling model filtration
     sfd_one, &Self::initialize_filtration_graph_one<Filtration_graph_SFD_module>, //use that module
     cd_one, &Self::initialize_filtration_graph_one<Filtration_graph_CD_module>, //otherwise use the conserved distances module
     "Use SFD filtration", 
     "Ordered set of residue pairs");

  //conditional flow: PSAM -> if TRUE go to Rigid component graph ELSE go to Contact map
  this->m_workflow.template make_condition<Pairwise_structural_alignment_module,
					   Filtration_graph_SFD_module,
					   Filtration_graph_CD_module>
    (m_alignment, &Self::use_sfd_filtration, //if the user has specified that we should use the space filling model filtration
     sfd_two, &Self::initialize_filtration_graph_two<Filtration_graph_SFD_module>, //use that module
     cd_two, &Self::initialize_filtration_graph_two<Filtration_graph_CD_module>, //otherwise use the conserved distances module
     "Use SFD filtration", 
     "Ordered set of residue pairs"); 

  //plug the correct graphs in the correct MSW modules
  this->m_workflow.make_module_flow(sfd_one, MSW_SFD_one, &Self::initialize_MSW<Filtration_graph_SFD_module, MTB_analyzer_SFD_module>, "SFD filtration graph");
  this->m_workflow.make_module_flow(sfd_two, MSW_SFD_two, &Self::initialize_MSW<Filtration_graph_SFD_module, MTB_analyzer_SFD_module>, "SFD filtration graph");

  this->m_workflow.make_module_flow(cd_one, MSW_CD_one, &Self::initialize_MSW<Filtration_graph_CD_module, MTB_analyzer_CD_module>, "CD filtration graph");
  this->m_workflow.make_module_flow(cd_two, MSW_CD_two, &Self::initialize_MSW<Filtration_graph_CD_module, MTB_analyzer_CD_module>, "CD filtration graph");

  //plug all conditional branches back in
  this->m_workflow.make_module_flow(MSWs_SFD, DFMs, &Self::set_inputs_for_dfm<MTB_analyzer_SFD_modules>, "Sublevel sets of comparable points in the Persistence Diagram");
  this->m_workflow.make_module_flow(MSWs_CD, DFMs, &Self::set_inputs_for_dfm<MTB_analyzer_CD_modules>, "Sublevel sets of comparable points in the Persistence Diagram");

  //finish the flow
  this->m_workflow.make_module_flow(DFMs, m_psams, &Self::set_inputs_for_psam, "Meta clusters found by the D-fam matching algorithm");
  this->m_workflow.make_module_flow(this->m_psams, this->m_distance_computer, &Self::prepare_motifs_for_distance_computation, "Structural motifs.");
  this->m_workflow.make_module_flow(this->m_distance_computer, this->m_iterative_aligners, &Self::seed_iterative_alignments, "Structural motifs as seeds.");

  // End modules
  this->m_workflow.set_end_module(m_alignment); 
  this->m_workflow.set_end_module(m_psams);
  this->m_workflow.set_end_module(MSW_SFD_one);
  this->m_workflow.set_end_module(MSW_SFD_two);
  this->m_workflow.set_end_module(MSW_CD_one);
  this->m_workflow.set_end_module(MSW_CD_two);
  this->m_workflow.set_end_module(m_distance_computer);
  this->m_workflow.set_end_module(m_iterative_aligners);
  this->m_workflow.set_start_module(m_alignment);
}

#endif

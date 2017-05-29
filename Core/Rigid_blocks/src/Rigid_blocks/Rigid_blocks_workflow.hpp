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
#ifndef RIGID_BLOCKS_WORKFLOW_HPP_
#define RIGID_BLOCKS_WORKFLOW_HPP_

/**
   \file Rigid_blocks_workflow.hpp

   \brief Generic workflow of \refPackage{Rigid_blocks} for reading the command line options of the applications and running the calculations. 
 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif


#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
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

#ifndef _SBL_MODULES_INCREMENTAL_RESIDUE_CONTACT_MAP_MODULE_HPP_
#include <SBL/Modules/Incremental_residue_contact_map_module.hpp>
#endif

#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_OARCHIVE_HPP_
#include <SBL/IO/Multiple_archives_serialization_xml_oarchive.hpp>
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
class T_Rigid_blocks_workflow;

/**
   \addPackageComponent{Rigid_blocks, T_Rigid_blocks_workflow,
   Generic workflow of \refPackage{Rigid_blocks} for reading the command line options of the applications and running the calculations.,

  
   \details This workflow instantiates one loader and three types of modules:
  
   \li T_Space_filling_model_surface_volume_workflow::File_loader : loads the input particles from a given file.
   
   \li Pairwise_structural_alignment_module (PSAM): Computes a Pairwise structural alignment between two proteins (if necessary). Then computes the 
   Distance Difference Matrix (DDM) and orders the residues with respect to a their distance differences. Also can compute molecular distances 
   in order to rank results.

   \li Incremental_residue_contact_map_module: Upon inserting residues following the pre-computed order in an Alpha-complex, builds a structure 
   (the so called Incremental residue contact map) which records the apparition and fusion of connected components. 
   
   \li Morse_theory_based_analyzer: Builds a persistence diagram and a disconnectivity forest from the previously computed 
   incremental residue contact map. XRT: Is there a copydoc somewhere?
   
   \tparam Traits Traits class defining the types used in the applications of \refPackage{Rigid_blocks} (see T_Rigid_blocks_traits).   
   
   }
*/
template <class Traits>
class T_Rigid_blocks_workflow
{

  //Types

public:

  typedef T_Rigid_blocks_workflow<Traits> Self;

  

  //--------------------- Traits requirements -----------------//

  

  //! \copydoc T_Space_filling_model_surface_volume_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                                    Annotations_loader;

  //! \copydoc T_Space_filling_model_surface_volume_traits::File_loader  
  typedef typename Traits::File_loader                                                           File_loader;

  //XRT: Useless or depreciated?
  typedef typename Traits::Residue                                                               Residue;

  //! A container for residues (usually a vector)
  typedef typename Traits::Structure                                                             Structure;

  //! An ESBTL Molecular model
  typedef typename Traits::Molecular_model                                                       Molecular_model;

  typedef typename Molecular_model::Residues_iterator                                            Residues_iterator;

  //! The so called alpha complex
  typedef typename Traits::Alpha_complex                                                         Alpha_complex;

  //! The weighted graph used in the Morse Smale complex
  typedef typename Traits::Graph                                                                 Graph;

  //! A vertex of the weighted graph
  typedef typename boost::graph_traits<Graph>::vertex_descriptor                                 Graph_vertex;

  //! A connected component of the Morse Smale Complex
  typedef typename std::vector<Graph_vertex>                                                     Connected_component;

  //! A set containing PDB residue sequence numbers, used to build the so called Hasse diagram
  typedef typename Traits::Residue_set                                                           Residue_set;

  //! A directed acyclic graph (for the representation of the so called Hasse diagram)
  typedef typename Traits::DAG                                                                   DAG;

  //! A small functor to find disulfide bonds in the structures
  typedef typename Traits::Disulfide_bonds_finder                                                Disulfide_bonds_finder;

  //! A structure to store information which can be accessed by any module
  typedef typename Traits::Shelf                                                                 Shelf;

  typedef typename Traits::Alignment_residue                                                     Alignment_residue;
  //--------------------- Modules -----------------------------//

  

  //! Structural alignment
  typedef SBL::Modules::T_Pairwise_structural_alignment_module<Traits>                           Pairwise_structural_alignment_module;

  //! A functor to set the multiple so called rigid blocks which need to be aligned
  class Set_blocks_for_PSAM;

  //! A predicate for filter iterators
  class Is_disulfide_bond;


  //! A filter iterator to remove disulfide bonds from the comparison
  typedef boost::filter_iterator<Is_disulfide_bond, Residues_iterator>                           No_disulfide_bonds_iterator; 

  //! A collection of modules to compute several pairwise structural alignments
  typedef SBL::Modules::T_Modules_collection<Pairwise_structural_alignment_module, 
                                             Set_blocks_for_PSAM>                                PSAM_module_collection;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Incremental_residue_contact_map_module<Traits>                         Residue_contact_map_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_weighted_graph_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<Traits>   MTB_analyzer_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<MTB_analyzer_module, MTB_analyzer_module>           MTB_analyzer_modules;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Pairwise_structural_alignment_module,
                                             MTB_analyzer_modules>                               Ref_PSAM_and_MTB_analyzer_modules;

  

  //--------------------- Other requirements ------------------//


 
  
  //! The so called Persistence diagram (used to identify interesting motifs)
  typedef typename MTB_analyzer_module::Morse_theory_based_analyzer::Persistence_diagram         Persistence_diagram;

  //! A persistence point iterator
  typedef typename Persistence_diagram::iterator                                                 PD_iterator;

  //! An xml output archive to record the results
  // typedef SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Traits::Atom>         Archive;

  typedef boost::archive::xml_oarchive                                                           Archive;
  
  //! The input for an individual Pairwise structural alignment module
  struct Individual_PSAM_input
  {
    Structure particles_one;
    Structure particles_two;
    typename Pairwise_structural_alignment_module::run_type run_type;
    double lrmsd;
    string file_name_one;
    string file_name_two;
    string chain_one;
    string chain_two;
    double date;
    std::pair<unsigned, unsigned> persistence_one;
    std::pair<unsigned, unsigned> persistence_two;    
  };


private:
  
  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                                   Workflow_vertex;



  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  //! File loader. Kept static for access to generic information all accross the workflow
  static File_loader*                         s_file_loader;

  //! Annotations loader. Kept static for access to generic information all accross the workflow
  static Annotations_loader*                  s_annotations_loader;

  //! Alignment module. To compute the intial alignment and DDM.
  Workflow_vertex                             m_alignment;

  //! Alignment module collection. To compute the final results
  Workflow_vertex                             m_psams; 

  //! The first structure to be compared.
  Structure                                   m_chain_one;

  //! The second structure to be compared.
  Structure                                   m_chain_two;

  //! The structure to store useful information accessible for any module
  Shelf                                       m_shelf;

  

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

  //! @}
  //! \name Workflow functions
  //! @{


  //! Sets the loaded annotations of the input particles of the alpha-complex.
  static inline void initialize_contact_map_one(Pairwise_structural_alignment_module* alignment_module, 
						Residue_contact_map_module* contact_map_module);

  static inline void initialize_contact_map_two(Pairwise_structural_alignment_module* alignment_module, 
						Residue_contact_map_module* contact_map_module);

  //! Initialize the Morse Theory based analyzer
  static inline void initialize_MSW(Residue_contact_map_module* contact_map_module,
				    MTB_analyzer_module* morse_smale_module);

  //! Set the input for the final pairwise structural alignment
  static inline void set_particles_for_psam(Ref_PSAM_and_MTB_analyzer_modules* morse_smale_modules, 
					    PSAM_module_collection* psam_modules);

  //! Explore the persistence diagrams
  static inline void explore_persistence_diagram(MTB_analyzer_module* MSW_one,
						 MTB_analyzer_module* MSW_two,
						 Graph* g_one,
						 Graph* g_two,
						 std::vector<Individual_PSAM_input>& inputs,
						 double ref_lrmsd,
						 std::set<double>& processed_dates);


  //! Compare sublevelsets and initialize PSAMs accordingly
  static inline void compare_sublevelsets(std::pair<unsigned, unsigned> persistence_one,
                                          std::pair<unsigned, unsigned> persistence_two,
                                          std::vector<Connected_component> sublevelsets_one,
                                          std::vector<Connected_component> sublevelsets_two,
                                          Graph* g_one,
                                          Graph* g_two,
                                          std::vector<Individual_PSAM_input>& inputs,
                                          double ref_lrmsd);

  //! Fill the given particle container from particles contained in the input weighted graph vertices
  static inline void fill_particles_container_from_graph(Graph* g, 
							 std::vector<Graph_vertex>& vertices, 
							 Structure& pc);

  //! From a given set of connected components, generate the power set.
  static inline void instantiate_power_set_from_connected_components(std::vector<Connected_component> connected_components,
								     Graph* g,
								     std::vector<Structure>& power_set);

  //! @}
  //! \name Initialization functions
  //! @{

  //! Loads the two proteins in the m_particles attribute.
  template <class InputIterator>
  inline void load_particles(Structure& pc, InputIterator begin, InputIterator end);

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
class T_Rigid_blocks_workflow<Traits>::
  Set_blocks_for_PSAM
{
public:
  void operator()(Pairwise_structural_alignment_module& psam_module, Individual_PSAM_input& input) const
  {
    psam_module.get_first_structure() = new Structure(input.particles_one.begin(), input.particles_one.end());
    psam_module.get_second_structure() = new Structure(input.particles_two.begin(), input.particles_two.end());
    psam_module.set_run_type(input.run_type);
    psam_module.set_reference_lrmsd(input.lrmsd);
    psam_module.set_file_name_one(input.file_name_one);
    psam_module.set_file_name_two(input.file_name_two);
    psam_module.set_chain_one(input.chain_one);
    psam_module.set_chain_two(input.chain_two);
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
  Is_disulfide_bond
{

public:

  std::vector<unsigned> filtered_residues;

public:

  Is_disulfide_bond(){};

  Is_disulfide_bond(Is_disulfide_bond& other)
  {
    std::copy(other.filtered_residues_begin(), other.filtered_residues_end(), std::back_inserter(this->filtered_residues));
  };

  void add_residue(unsigned resid){this->filtered_residues.push_back(resid); };

  typename std::vector<unsigned>::iterator filtered_residues_begin() {return this->filtered_residues.begin(); };

  typename std::vector<unsigned>::iterator filtered_residues_end() {return this->filtered_residues.end(); };

  bool operator()(Residue& res) const
  {
    for(typename std::vector<unsigned>::const_iterator it = this->filtered_residues.begin();
        it != this->filtered_residues.end();
        it++)
      if (res.residue_sequence_number() == *it) return false;

    return true;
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
start(int argc, char *argv[])
{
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
    PSAM_module_collection& psams = (PSAM_module_collection&) this->m_workflow.get_module(m_psams);
    Pairwise_structural_alignment_module& ref_alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);
    double ref_lRMSD = ref_alignment.get_alignment_lRMSD();

    ar & boost::serialization::make_nvp("reference_lrmsd", ref_lRMSD);
    
    for(unsigned i = 0; i < psams.get_number_of_modules(); i++)
      {
        double lRMSD =  psams.get_module(i)->get_alignment_lRMSD();
        unsigned alignment_size = psams.get_module(i)->get_size();
        std::cout << (lRMSD / ref_lRMSD) << " " << alignment_size << std::endl; 
        if((lRMSD / ref_lRMSD) <= 0.8 && alignment_size >= 10) // If these conditions are met, we consider this motif interesting
          { //XRT: ADD OPTIONS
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
void
T_Rigid_blocks_workflow<Traits>::
initialize_contact_map_one(Pairwise_structural_alignment_module* alignment_module, 
			   Residue_contact_map_module* contact_map_module)
{
  contact_map_module->get_particles() = alignment_module->get_aligned_structure_1();
  contact_map_module->set_file_name(s_file_loader->get_input_file_name(0));
}

template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
initialize_contact_map_two(Pairwise_structural_alignment_module* alignment_module, 
			   Residue_contact_map_module* contact_map_module)
{
  contact_map_module->get_particles() = alignment_module->get_aligned_structure_2();
  contact_map_module->set_file_name(s_file_loader->get_input_file_name(1));
}

template <class Traits>
void 
T_Rigid_blocks_workflow<Traits>::
initialize_MSW(Residue_contact_map_module* contact_map_module,
	       MTB_analyzer_module* morse_smale_module)
{
  morse_smale_module->get_weighted_graph() = &contact_map_module->get_residue_contact_map();
  morse_smale_module->get_Morse_function() = new typename MTB_analyzer_module::Morse_function();
}

// THIS WAS IMPLEMENTED AS A FAILED TEST.... KEPT HERE FOR REFERENCE
// template <class Traits>
// void 
// T_Rigid_blocks_workflow<Traits>::
//  set_particles_for_psam(Ref_PSAM_and_MTB_analyzer_modules* morse_smale_modules, 
// 			PSAM_module_collection* psam_modules)
// {
//   std::vector<Individual_PSAM_input> inputs;
//   MTB_analyzer_module* MSW_one = morse_smale_modules->get_conjunction_2()->get_conjunction_1();
//   MTB_analyzer_module* MSW_two = morse_smale_modules->get_conjunction_2()->get_conjunction_2();
//   Pairwise_structural_alignment_module* ref_alignment = morse_smale_modules->get_conjunction_1();
//   double ref_lrmsd = ref_alignment->get_alignment_lRMSD();
//   Graph* g_one = MSW_one->get_weighted_graph();
//   Graph* g_two = MSW_two->get_weighted_graph();
//   std::set<double> processed_dates; 

//   //explore the first persistence diagram and instantiate comparisons
//   explore_persistence_diagram(MSW_one, MSW_two, g_one, g_two, inputs, ref_lrmsd, processed_dates);

//   //explore the second persistence diagram and instantiate comparisons
//   explore_persistence_diagram(MSW_two, MSW_one, g_one, g_two, inputs, ref_lrmsd, processed_dates);
  
//   //set the inputs of the pairwise structural alignment modules (if there are any)
//   if(!inputs.empty())
//     psam_modules->set_individual_inputs(inputs.begin(), inputs.end());
// }

// template <class Traits>
// void 
// T_Rigid_blocks_workflow<Traits>::
// explore_persistence_diagram(MTB_analyzer_module* MSW_one,
// 			    MTB_analyzer_module* MSW_two,
// 			    Graph* g_one,
// 			    Graph* g_two,
// 			    std::vector<Individual_PSAM_input>& inputs,
// 			    double ref_lrmsd,
// 			    std::set<double>& processed_dates)
// {
//   PD_iterator it = MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().begin();
  
//   for(;it != MSW_one->get_Morse_theory_based_analyzer().get_persistence_diagram().end(); it++)
//     {
//       double birth = MSW_one->get_Morse_theory_based_analyzer().get_Morse_function_value(it->first);
//       double death = MSW_one->get_Morse_theory_based_analyzer().get_Morse_function_value(it->second);

//       //Not persistent enough
//       if(death - birth < 10) continue;

//       //Since we go through two PDs, it is possible that one date has already been processed
//       if(processed_dates.find(death) != processed_dates.end()) continue;
      
//       std::vector<Connected_component> v_one, v_two;
     
//       //Get all the connected components before the merge event
//       MSW_one->get_Morse_theory_based_analyzer().
// 	get_sublevelsets_connected_components(death, std::back_inserter(v_one));
//       MSW_two->get_Morse_theory_based_analyzer().
// 	get_sublevelsets_connected_components(death, std::back_inserter(v_two));

//       //Initiate interesting comparisons
//       compare_sublevelsets(death, v_one, v_two, g_one, g_two, inputs, ref_lrmsd);

//       processed_dates.insert(death);
//     }
// };


//XRT: THIS NEEDS TO BE RE-IMPLEMENTED CORRECLTY.... 
template <class Traits>
void 
T_Rigid_blocks_workflow<Traits>::
 set_particles_for_psam(Ref_PSAM_and_MTB_analyzer_modules* morse_smale_modules, 
 			PSAM_module_collection* psam_modules)
{
  std::vector<Individual_PSAM_input> inputs;
  PD_iterator it_one, it_two;
  MTB_analyzer_module* MSW_one = morse_smale_modules->get_conjunction_2()->get_conjunction_1();
  MTB_analyzer_module* MSW_two = morse_smale_modules->get_conjunction_2()->get_conjunction_2();
  Pairwise_structural_alignment_module* ref_alignment = morse_smale_modules->get_conjunction_1();
  double ref_lrmsd = ref_alignment->get_alignment_lRMSD();
  Graph* g_one = MSW_one->get_weighted_graph();
  Graph* g_two = MSW_two->get_weighted_graph();
  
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
	      (death_one - death_two) * (death_one - death_two) <= 20*20)) //XRT: ADD THRESHOLD OPTION
	    {
	      std::vector<Connected_component> v_one, v_two;

	      //Get all the connected components before the merge event
	      MSW_one->get_Morse_theory_based_analyzer().
		get_sublevelsets_connected_components(death_one, std::back_inserter(v_one));
	      MSW_two->get_Morse_theory_based_analyzer().
		get_sublevelsets_connected_components(death_two, std::back_inserter(v_two));

	      compare_sublevelsets(std::make_pair(birth_one, death_one), std::make_pair(birth_two, death_two),
				   v_one, v_two, g_one, g_two, inputs, ref_lrmsd);
	      
	    }
	}
    }
  if(!inputs.empty())
    psam_modules->set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
compare_sublevelsets(std::pair<unsigned, unsigned> persistence_one,
                     std::pair<unsigned, unsigned> persistence_two,
                     std::vector<Connected_component> sublevelsets_one,
                     std::vector<Connected_component> sublevelsets_two,
                     Graph* g_one,
                     Graph* g_two,
                     std::vector<Individual_PSAM_input>& inputs,
                     double ref_lrmsd)
{
  
  typename std::vector<Connected_component>::iterator cc_it_one, cc_it_two;
  
  // For the moment we compare components of similar sizes
  for(cc_it_one = sublevelsets_one.begin(); cc_it_one != sublevelsets_one.end(); cc_it_one++)
    for(cc_it_two = sublevelsets_two.begin(); cc_it_two != sublevelsets_two.end(); cc_it_two++)
      if(cc_it_one->size() >= 10 && cc_it_two->size() >= 10
	 && std::abs(static_cast<int>(cc_it_one->size()) - static_cast<int>(cc_it_two->size())) < 10)
	{
	  
	  Structure pc_one, pc_two;
	  fill_particles_container_from_graph(g_one, *cc_it_one, pc_one);
	  fill_particles_container_from_graph(g_two, *cc_it_two, pc_two); 
	  inputs.push_back(Individual_PSAM_input());
	  inputs.back().particles_one = pc_one; 
	  inputs.back().particles_two = pc_two;
	  inputs.back().run_type = Pairwise_structural_alignment_module::LRMSD;
	  inputs.back().lrmsd = ref_lrmsd;
	  inputs.back().file_name_one = s_file_loader->get_input_file_name(0);
	  inputs.back().file_name_two = s_file_loader->get_input_file_name(1);
	  inputs.back().chain_one = s_file_loader->get_loaded_chains(0);
	  inputs.back().chain_two = s_file_loader->get_loaded_chains(1);
	  inputs.back().persistence_one = persistence_one;
	  inputs.back().persistence_two = persistence_two;
	}
}


template <class Traits>
void
T_Rigid_blocks_workflow<Traits>::
fill_particles_container_from_graph(Graph* g, std::vector<Graph_vertex>& vertices, Structure& pc)
{
  //Extract relevant particles from a residue contact history map represented as a graph.
  //The particles are given as a list of graph vertices
  //We are only interested in Carbon alpha particles
  typename std::vector<Graph_vertex>::iterator it;
  for(it = vertices.begin(); it != vertices.end(); it++)
    pc.push_back((*g)[*it]); //The particles are now residues
}

template <class Traits>
template <class InputIterator>
void
T_Rigid_blocks_workflow<Traits>::
load_particles(Structure& pc, InputIterator begin, InputIterator end)
{
  Disulfide_bonds_finder dbf;
  Is_disulfide_bond predicate;
  typename Disulfide_bonds_finder::Disulfide_bonds::const_iterator it;
  dbf.add_residues(begin, end);
  dbf.find_disulfide_bonds();
  for(it = dbf.get_disulfide_bonds().begin();
      it != dbf.get_disulfide_bonds().end();
      it++)
    {
      std::cout << "DB: " << it->cys_one.resid << " " << it->cys_two.resid << std::endl;
      predicate.add_residue(it->cys_one.resid);
      predicate.add_residue(it->cys_two.resid);
    }

  No_disulfide_bonds_iterator ndb_it_begin(predicate, begin, end);
  No_disulfide_bonds_iterator ndb_it_end(predicate, end, end);
  pc.initialize(ndb_it_begin, ndb_it_end);
}

template <class Traits>
template <class InputIterator>
void
T_Rigid_blocks_workflow<Traits>::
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
T_Rigid_blocks_workflow<Traits>::
annotate_atoms(InputIterator begin, InputIterator end)
{
  while(begin != end)
    {
      
      (*s_annotations_loader)(*begin);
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
  Pairwise_structural_alignment_module& alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);

  //Load the particles
  load_particles(m_chain_one, 
		 this->s_file_loader->get_geometric_model(0).residues_begin(),
		 this->s_file_loader->get_geometric_model(0).residues_end());
  load_particles(m_chain_two, 
		 this->s_file_loader->get_geometric_model(1).residues_begin(),
		 this->s_file_loader->get_geometric_model(1).residues_end());

  //Annotate the particles
  boost::filesystem::path p1(s_file_loader->get_input_file_name(0));
  p1.replace_extension("dom");
  boost::filesystem::path p2(s_file_loader->get_input_file_name(1));
  p2.replace_extension("dom");
  s_annotations_loader->get_second_annotator().add_path(p1.string());
  s_annotations_loader->get_second_annotator().add_path(p2.string());
  
  //I have to reload because the file name was added only at this point... (above)
  s_annotations_loader->load(this->m_workflow.verbose(), this->m_workflow.log());

  s_annotations_loader->get_second_annotator().set_current_molecule(0);
  this->annotate_particles(this->m_chain_one.begin(), this->m_chain_one.end());
  s_annotations_loader->get_second_annotator().set_current_molecule(1);
  this->annotate_particles(this->m_chain_two.begin(), this->m_chain_two.end());

  //Initialize the module
  alignment.get_first_structure() = &m_chain_one;
  alignment.get_second_structure() = &m_chain_two;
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
  this->s_annotations_loader = this->m_workflow.template add_loader<Annotations_loader>("Annotations Loader");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Molecule File Loader");
  this->m_alignment = this->m_workflow.template register_module<Pairwise_structural_alignment_module>("Alignment");
  this->m_psams = this->m_workflow. template register_module<PSAM_module_collection>("PSAM");

  // Module declaration
  Workflow_vertex contact_map_one = this->m_workflow.template register_module<Residue_contact_map_module>("Residue contact history map");
  Workflow_vertex contact_map_two = this->m_workflow.template register_module<Residue_contact_map_module>("Residue contact history map");
  Workflow_vertex MSW_one = this->m_workflow.template register_module<MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSW_two = this->m_workflow.template register_module<MTB_analyzer_module>("Morse Theory Based Analysis");
  Workflow_vertex MSWs = this->m_workflow.template make_conjunction<MTB_analyzer_module, MTB_analyzer_module>(MSW_one, MSW_two);
  Workflow_vertex PSAM_and_MSWs = this->m_workflow.template make_conjunction<Pairwise_structural_alignment_module, MTB_analyzer_modules>(m_alignment, MSWs);
  
  // Module set up and flow
  this->m_workflow.get_module(m_psams).set_report_mode(std::ios_base::app);
  this->m_workflow.make_module_flow(m_alignment, contact_map_one, &initialize_contact_map_one, "Ordered set of particles");
  this->m_workflow.make_module_flow(m_alignment, contact_map_two, &initialize_contact_map_two, "Ordered set of particles");
  this->m_workflow.make_module_flow(contact_map_one, MSW_one, &initialize_MSW, "Graph induced from the Residue contact history map");
  this->m_workflow.make_module_flow(contact_map_two, MSW_two, &initialize_MSW, "Graph induced from the Residue contact history map");
  this->m_workflow.make_module_flow(PSAM_and_MSWs, m_psams, &set_particles_for_psam, "Interesting block from the Persistence Diagram");

  // End modules
  this->m_workflow.set_end_module(m_alignment); 
  this->m_workflow.set_end_module(m_psams);
  this->m_workflow.set_end_module(MSW_one);
  this->m_workflow.set_end_module(MSW_two);
  this->m_workflow.set_start_module(m_alignment);
}

#endif

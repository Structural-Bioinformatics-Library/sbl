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

   \brief Generic workflow of \sbl_ref_package{Rigid_blocks} for reading the command line options of the applications and running the calculations. 
 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif


#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_PAIRWISE_STRUCTURAL_ALIGNMENT_MODULE_HPP_
#include <SBL/Modules/Pairwise_structural_alignment_module.hpp>
#endif

#ifndef _SBL_MODULES_RANDOM_RESIDUE_CONTACT_MAP_MODULE_HPP_
#include <SBL/Modules/Random_residue_contact_map_module.hpp>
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
class T_Random_blocks_workflow;

/**
   \class T_Random_blocks_workflow,
   \brief Generic workflow of \sbl_ref_package{Rigid_blocks} for reading the command line options of the applications and running the calculations. 
   \details This workflow instantiates one loader and three types of modules:
  
   \li T_Space_filling_model_surface_volume_workflow::File_loader : loads the input particles from a given file.
   
   \li Pairwise_structural_alignment_module (PSAM): Computes a Pairwise structural alignment between two proteins (if necessary). Then computes the 
   Distance Difference Matrix (DDM) and orders the residues with respect to a their distance differences. Also can compute molecular distances 
   in order to rank results.

   \li Random_residue_contact_map_module: Upon inserting residues following the pre-computed order in an Alpha-complex, builds a structure 
   (the so called Incremental residue contact map) which records the apparition and fusion of connected components. 
  
   \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Rigid_blocks} (see T_Random_blocks_traits).   
   
   }
*/
template <class Traits>
class T_Random_blocks_workflow
{

  //Types

public:

  typedef T_Random_blocks_workflow<Traits> Self;

  

  //--------------------- Traits requirements -----------------//

  

  //! \copydoc T_Rigid_blocks_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                                    Annotations_loader;

  //! \copydoc T_Rigid_blocks_traits::File_loader  
  typedef typename Traits::File_loader                                                           File_loader;

  //! A molecular residue
  typedef typename Traits::Residue                                                               Residue;

  //! A container for residues (usually a vector)
  typedef typename Traits::Structure                                                             Structure;

  //! An ESBTL Molecular model
  typedef typename Traits::Molecular_model                                                       Molecular_model;

  typedef typename Molecular_model::Residues_iterator                                            Residues_iterator;

  //! The weighted graph used in the Morse Smale complex
  typedef typename Traits::Graph                                                                 Graph;

  //! A vertex of the weighted graph
  typedef typename boost::graph_traits<Graph>::vertex_descriptor                                 Graph_vertex;

  //! A connected component of the Morse Smale Complex
  typedef typename std::vector<Graph_vertex>                                                     Connected_component;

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
  class Filter_residues;

  //! A filter iterator. Filters can be turned on and off. First filters on domains. Also filters on disulfide bonds.
  typedef boost::filter_iterator<Filter_residues, Residues_iterator>                             Residue_filter_iterator; 

  //XRT: KEEP THIS IN CASE!
  // //! A predicate for filter iterators
  // class Is_disulfide_bond;

  // //! A filter iterator to remove disulfide bonds from the comparison
  // typedef boost::filter_iterator<Is_disulfide_bond, Residues_iterator>                           No_disulfide_bonds_iterator; 

  //! A collection of modules to compute several pairwise structural alignments
  typedef SBL::Modules::T_Modules_collection<Pairwise_structural_alignment_module, 
                                             Set_blocks_for_PSAM>                                PSAM_module_collection;

  //! A module to compute the so called Historical Residue contact map of an ordered set of a.a
  typedef SBL::Modules::T_Random_residue_contact_map_module<Traits>                              Random_CM_module;

  
  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Random_CM_module, Random_CM_module>                 RCM_modules;


  //--------------------- Other requirements ------------------//

  //! An xml output archive to record the results
  // typedef SBL::IO::T_Multiple_archives_serialization_xml_oarchive<typename Traits::Atom>         Archive;

  typedef boost::archive::xml_oarchive                                                           Archive;
  
  //! The input for an individual Pairwise structural alignment module
  struct Individual_PSAM_input
  {
    Structure particles_one;
    Structure particles_two;
    typename Pairwise_structural_alignment_module::run_type run_type;
    string file_name_two;
    string chain_one;
    string chain_two;
    unsigned index;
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

  //! Alignment module collection. To compute the final results
  Workflow_vertex                              m_psams; 

  //! The first structure to be compared.
  Structure                                    m_chain_one;

  //! The second structure to be compared.
  Structure                                    m_chain_two;

  //! The structure to store useful information accessible for any module
  Shelf                                        m_shelf;

  //! Additional program options directly from the workflow
  boost::program_options::options_description* m_options;

  //! The option to filter disulfide bonds out
  static bool                                  s_disul_filter;

  //! The domains
  static std::vector<string>                   s_domains;


  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Random_blocks_workflow(const std::string& application_name, const std::string& specific_help);

  
  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Reports the persistent motifs found by the PSAM collection
  inline void report_random_motifs(void);
  
  //! \endcond

private :

  inline void add_workflow_options();

  //! @}
  //! \name Workflow functions
  //! @{

  //! Sets the loaded annotations of the input particles of the alpha-complex.
  static inline void initialize_contact_map_one(Pairwise_structural_alignment_module* alignment_module, 
                                                Random_CM_module* contact_map_module);

  static inline void initialize_contact_map_two(Pairwise_structural_alignment_module* alignment_module, 
                                                Random_CM_module* contact_map_module);
  
  //! Set the input for the final pairwise structural alignment
  static inline void set_particles_for_psam(RCM_modules* random_cm_modules, 
                                            PSAM_module_collection* psam_modules);

  //! Fill the given particle container from particles contained in the input weighted graph vertices
  static inline void fill_particles_container_from_graph(Graph* g, 
                                                         std::vector<Graph_vertex>& vertices, 
                                                         Structure& pc);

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

  

  //
  //! @}
  //

};//end class T_Random_blocks

//Implementation

//Static variable initialiation

template <class Traits>
typename T_Random_blocks_workflow<Traits>::File_loader*
T_Random_blocks_workflow<Traits>::s_file_loader;

template <class Traits>
typename T_Random_blocks_workflow<Traits>::Annotations_loader*                  
T_Random_blocks_workflow<Traits>::s_annotations_loader;

template <class Traits>
bool
T_Random_blocks_workflow<Traits>::s_disul_filter = false;

template <class Traits>
std::vector<string>
T_Random_blocks_workflow<Traits>::s_domains;


template <class Traits>
class T_Random_blocks_workflow<Traits>::
  Set_blocks_for_PSAM
{
public:
  void operator()(Pairwise_structural_alignment_module& psam_module, Individual_PSAM_input& input) const
  {
    psam_module.get_first_structure() = new Structure(input.particles_one.begin(), input.particles_one.end());
    psam_module.get_second_structure() = new Structure(input.particles_two.begin(), input.particles_two.end());
    psam_module.set_run_type(input.run_type);
    psam_module.set_chain_one(input.chain_one);
    psam_module.set_chain_two(input.chain_two);
    ostringstream oss;
    oss << "random_block_" << input.index;
    std::string name = oss.str() ;
    psam_module.set_module_instance_name(name);
  }
};

template <class Traits>
class T_Random_blocks_workflow<Traits>::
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

// template <class Traits>
// class T_Random_blocks_workflow<Traits>::
//   Is_disulfide_bond
// {

// public:

//   std::vector<unsigned> filtered_residues;

// public:

//   Is_disulfide_bond(){};

//   Is_disulfide_bond(Is_disulfide_bond& other)
//   {
//     std::copy(other.filtered_residues_begin(), other.filtered_residues_end(), std::back_inserter(this->filtered_residues));
//   };

//   void add_residue(unsigned resid){this->filtered_residues.push_back(resid); };

//   typename std::vector<unsigned>::iterator filtered_residues_begin() {return this->filtered_residues.begin(); };

//   typename std::vector<unsigned>::iterator filtered_residues_end() {return this->filtered_residues.end(); };

//   bool operator()(Residue& res) const
//   {
//     for(typename std::vector<unsigned>::const_iterator it = this->filtered_residues.begin();
//         it != this->filtered_residues.end();
//         it++)
//       if (res.residue_sequence_number() == *it) return false;

//     return true;
//   }
// };


//Constructors

template <class Traits>
T_Random_blocks_workflow<Traits>::
T_Random_blocks_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Random_blocks is an application to build random blocks from comparing two structures in order to assess the statistical significance of motifs found with Rigid_blocks.\n" + specific_help);
  
  this->build();
}

//! \cond INTERNAL_PUBLIC_METHODS


template <class Traits>
void
T_Random_blocks_workflow<Traits>::
add_workflow_options()
{
  this->m_options = new boost::program_options::options_description("Motif options"); 
  this->m_options->add_options()
    ("filter-disulfides",
     boost::program_options::bool_switch(&this->s_disul_filter)->default_value(false),
     "Filter the disulfides out. ")
    ("domains",
     boost::program_options::value<std::vector<string> >(&this->s_domains)->multitoken()->default_value(std::vector<string>{"ALL"}, "ALL"),
     "Keep only the specified domains for the comparison. By default takes all.");
  this->m_workflow.add_options(this->m_options, false);

}

template <class Traits>
void
T_Random_blocks_workflow<Traits>::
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
T_Random_blocks_workflow<Traits>::
report_random_motifs()
{
  //Create the xml archive to report the motifs in 
  std::ofstream out(this->make_prefixed_filename("persistent_motifs.xml").c_str());
  
  { // To make sure the archive closes
    Archive ar(out);    
    PSAM_module_collection& psams = (PSAM_module_collection&) this->m_workflow.get_module(m_psams);
    Pairwise_structural_alignment_module& ref_alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);
    double ref_lRMSD = ref_alignment.get_alignment_lRMSD();
    double ref_sim = ref_alignment.get_similarity_percentage();
    double ref_id = ref_alignment.get_identity_percentage();

    ar & boost::serialization::make_nvp("reference_lrmsd", ref_lRMSD);
    ar & boost::serialization::make_nvp("reference_similarity", ref_sim);
    ar & boost::serialization::make_nvp("reference_identity", ref_id);

    for(unsigned i = 0; i < psams.get_number_of_modules(); i++)
      ar & boost::serialization::make_nvp("persistent_motif", *psams.get_module(i));
    
  } // To make sure the archive closes
};

//! \endcond

template <class Traits>
void
T_Random_blocks_workflow<Traits>::
initialize_contact_map_one(Pairwise_structural_alignment_module* alignment_module, 
                           Random_CM_module* contact_map_module)
{
  contact_map_module->get_structure() = alignment_module->get_aligned_structure_1();
}

template <class Traits>
void
T_Random_blocks_workflow<Traits>::
initialize_contact_map_two(Pairwise_structural_alignment_module* alignment_module, 
                           Random_CM_module* contact_map_module)
{
  contact_map_module->get_structure() = alignment_module->get_aligned_structure_2();
}

template <class Traits>
void 
T_Random_blocks_workflow<Traits>::
 set_particles_for_psam(RCM_modules* random_cm_modules, 
                        PSAM_module_collection* psam_modules)
{
  std::vector<Individual_PSAM_input> inputs;
  Random_CM_module* RCM_one = random_cm_modules->get_conjunction_1();
  Random_CM_module* RCM_two = random_cm_modules->get_conjunction_2();

  std::vector<Structure> rb_one = RCM_one->get_random_blocks();
  std::vector<Structure> rb_two = RCM_two->get_random_blocks();

  assert(rb_one.size() == rb_two.size());

  for(unsigned i = 0; i < rb_one.size(); i++)
    {
      inputs.push_back(Individual_PSAM_input());
      inputs.back().particles_one = rb_one[i]; 
      inputs.back().particles_two = rb_two[i];
      inputs.back().run_type = Pairwise_structural_alignment_module::RANDOM;
      inputs.back().chain_one = s_file_loader->get_loaded_chains(0);
      inputs.back().chain_two = s_file_loader->get_loaded_chains(1);
      inputs.back().index = i;
    }

  if(!inputs.empty())
    psam_modules->set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits>
template <class InputIterator>
void
T_Random_blocks_workflow<Traits>::
load_particles(Structure& pc, InputIterator begin, InputIterator end)
{
  if(!s_disul_filter)
    {
      //Initialize the structures. Filter by domain
      Filter_residues predicate(this->s_domains);
      Residue_filter_iterator f_it_begin(predicate, begin, end);
      Residue_filter_iterator f_it_end(predicate, end, end);
      pc.initialize(f_it_begin, f_it_end);
    }
  else
    {
      Filter_residues predicate(this->s_domains);
      //We also wish to filter disulfide bonds in this case
      predicate.filter_disulfides();
      
      //Locate all disulfide bonds
      Disulfide_bonds_finder dbf;
      typename Disulfide_bonds_finder::Disulfide_bonds::const_iterator it;
      dbf.add_residues(begin, end);
      dbf.find_disulfide_bonds();

      //XRT: NEED TO ADD THE DISULFIDE BOND RESIDUES IN THE PREDICATE HERE


      Residue_filter_iterator f_it_begin(predicate, begin, end);
      Residue_filter_iterator f_it_end(predicate, end, end);
      pc.initialize(f_it_begin, f_it_end);          
    }
}

template <class Traits>
template <class InputIterator>
void
T_Random_blocks_workflow<Traits>::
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
T_Random_blocks_workflow<Traits>::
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
T_Random_blocks_workflow<Traits>::
initialize(void)
{
  //This function loads and annotates the particles and then initializes the initial PSAM module

  //The module in question
  Pairwise_structural_alignment_module& alignment = (Pairwise_structural_alignment_module&) this->m_workflow.get_module(m_alignment);

  //Prepare the domain annotator
  boost::filesystem::path p1(s_file_loader->get_input_file_name(0));
  p1.replace_extension("dom");
  boost::filesystem::path p2(s_file_loader->get_input_file_name(1));
  p2.replace_extension("dom");
  if(boost::filesystem::exists(p1.string()))
    s_annotations_loader->get_second_annotator().add_path(p1.string());
  if(boost::filesystem::exists(p2.string()))
    s_annotations_loader->get_second_annotator().add_path(p2.string());
  
  //I have to reload because the file name was added only at this point... (above)
  if(boost::filesystem::exists(p1.string()) && boost::filesystem::exists(p2.string()))
    s_annotations_loader->load(this->m_workflow.verbose(), this->m_workflow.log());

  //First annotate the particles!
  s_annotations_loader->get_second_annotator().set_current_molecule(0);
  this->annotate_particles(this->s_file_loader->get_geometric_model(0).residues_begin(),
                           this->s_file_loader->get_geometric_model(0).residues_end());

  s_annotations_loader->get_second_annotator().set_current_molecule(1);
  this->annotate_particles(this->s_file_loader->get_geometric_model(1).residues_begin(),
                           this->s_file_loader->get_geometric_model(1).residues_end());


  //Load the particles
  load_particles(m_chain_one, 
                 this->s_file_loader->get_geometric_model(0).residues_begin(),
                 this->s_file_loader->get_geometric_model(0).residues_end());
  load_particles(m_chain_two, 
                 this->s_file_loader->get_geometric_model(1).residues_begin(),
                 this->s_file_loader->get_geometric_model(1).residues_end());

  //Initialize the module
  alignment.get_first_structure() = &m_chain_one;
  alignment.get_second_structure() = &m_chain_two;
}

template <class Traits>
string
T_Random_blocks_workflow<Traits>::
make_prefixed_filename(const string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Random_blocks_workflow<Traits>::
build(void)
{

  // Member module declaration
  this->s_annotations_loader = this->m_workflow.template add_loader<Annotations_loader>("Annotations Loader");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Molecule File Loader");
  this->m_alignment = this->m_workflow.template register_module<Pairwise_structural_alignment_module>("Alignment");
  this->m_psams = this->m_workflow. template register_module<PSAM_module_collection>("Alignment");

  // Module declaration
  Workflow_vertex random_contact_map_one = this->m_workflow.template register_module<Random_CM_module>("Residue contact history map");
  Workflow_vertex random_contact_map_two = this->m_workflow.template register_module<Random_CM_module>("Residue contact history map");
  Workflow_vertex RCMs = this->m_workflow.template make_conjunction<Random_CM_module, Random_CM_module>(random_contact_map_one, random_contact_map_two);
  
  // Module set up and flow
  this->m_workflow.get_module(m_psams).set_report_mode(std::ios_base::app);
  this->m_workflow.make_module_flow(m_alignment, random_contact_map_one, &initialize_contact_map_one, "Ordered set of particles");
  this->m_workflow.make_module_flow(m_alignment, random_contact_map_two, &initialize_contact_map_two, "Ordered set of particles");
  
  this->m_workflow.make_module_flow(RCMs, m_psams, &set_particles_for_psam, "Interesting block from the Persistence Diagram");

  // End modules
  this->m_workflow.set_end_module(m_alignment); 
  this->m_workflow.set_end_module(m_psams);
  this->m_workflow.set_start_module(m_alignment);
}

#endif

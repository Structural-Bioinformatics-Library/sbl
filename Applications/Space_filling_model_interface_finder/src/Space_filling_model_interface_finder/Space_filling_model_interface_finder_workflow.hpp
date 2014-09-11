#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_WORKFLOW_HPP_

/**
   \file Space_filling_model_interface_finder_workflow.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_interface_finder} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_
#include "Space_filling_model_interface_finder_module.hpp"
#endif

#ifndef _SBL_MODELS_SYSTEM_PRIMITIVE_LABELS_LOOP_SPECIFIER_HPP_
#include <SBL/Models/System_primitive_labels_loop_specifier.hpp>
#endif


//List of classes
template <class Traits>
class T_Space_filling_model_interface_finder_workflow;

  /**
     \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_workflow, 
     Generic workflow of \refPackage{Space_filling_model_interface_finder} for reading the command line options of the applications and running the calculations.,

   \details This workflow instantiates two loaders and two modules:

   \li T_Space_filling_model_interface_finder_workflow::File_loader : loads the input particles from a given file.
   
   \li T_Space_filling_model_interface_finder_workflow::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Space_filling_model_interface_finder_workflow::BIF_module: computes the Interfaces Graph of the input molecule\, w.r.t the input labels.

    \li T_Space_filling_model_interface_finder_workflow::BSA_module (optional): computes the Buried Surface Area of each input partner.
   

    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_interface_finder} (see T_Space_filling_model_interface_finder_traits).  
     } 
  */
template <class Traits>
class T_Space_filling_model_interface_finder_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_interface_finder_traits::File_loader  
  typedef typename Traits::File_loader                                     File_loader;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                   Labels_loader;

  //! \copydoc T_Space_filling_model_interface_finder_module 
  typedef T_Space_filling_model_interface_finder_module<Traits>            BIF_module;

  //! \copydoc SBL::Modules::T_Buried_surface_area_without_label_module
  typedef SBL::Modules::T_Buried_surface_area_without_label_module<Traits> BSA_module;

private:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Set_label_identifier_for_BSA;
  //! \endcond

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particles_builder
  typedef typename Traits::Particles_builder                               Particles_builder;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Partner_label_traitse
  typedef typename Traits::Partner_label_traits                            Partner_label_traits;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Space_filling_model_interface_finder_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the input particles for the alpha-complex.
  static inline void set_particles(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  //! Sets the water probe radius.
  static inline void set_added_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  //! Sets the label identifier of the BIF module.
  static inline void set_label_identifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end class T_Space_filling_model_interface_finder_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
//! \brief Module loop specifier for iterating over primitive labels, and setting the input of the BSA_module.
template <class Traits>
struct T_Space_filling_model_interface_finder_workflow<Traits>::
  Set_label_identifier_for_BSA : SBL::Models::T_System_primitive_labels_loop_specifier<BSA_module, typename Traits::Partner_label_traits>
{
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    BIF_module&  bif_module  = (BIF_module&)module_in;
    BSA_module&  bsa_module  = (BSA_module&)module_out;

    bsa_module.get_alpha_complex() = bif_module.get_alpha_complex();
    bsa_module.get_is_in_partner().set_label_identifier(bif_module.get_label_identifier());
    bsa_module.get_is_in_partner().set_identifier(Traits::Partner_label_traits::to_string(this->get_system_label()));
  }
};//end struct Set_label_identifier_for_BSA


template <class Traits>
T_Space_filling_model_interface_finder_workflow<Traits>::
T_Space_filling_model_interface_finder_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
    this->m_workflow.add_helper(application_name + " is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);

  this->initialize(); 
}
//! \endcond

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
set_particles(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  File_loader& file_loader = (File_loader&)loader;
  BIF_module&  bif_module  = (BIF_module&)module;

  Particles_builder()(file_loader.get_data().get_model(file_loader.get_model_number()),
		      std::back_inserter(bif_module.get_particles()));
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
set_added_radius(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  File_loader& file_loader = (File_loader&)loader;
  BIF_module&  bif_module  = (BIF_module&)module;

  bif_module.get_added_radius() = file_loader.get_radius_of_water_probe();
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
set_label_identifier(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  Labels_loader& labels_loader = (Labels_loader&)loader;
  BIF_module&  bif_module  = (BIF_module&)module;

  bif_module.get_label_identifier().set_label_classifier(labels_loader.get_partner_classifier());
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
initialize(void)
{
  Workflow_vertex pdb_loader = this->m_workflow.template register_loader<File_loader>("PDB File Loader");
  Workflow_vertex labels_loader = this->m_workflow.template register_loader<Labels_loader>("Labels Loader");

  Workflow_vertex bif = this->m_workflow.template register_module<BIF_module>("BIF");
  this->m_workflow.make_loader_flow(pdb_loader, bif, &set_particles, "particles");
  this->m_workflow.make_loader_flow(pdb_loader, bif, &set_added_radius, "water probe radius");
  this->m_workflow.make_loader_flow(labels_loader, bif, &set_label_identifier, "label identifier");

  Workflow_vertex bsa = this->m_workflow.template register_module<BSA_module>("BSA");
  this->m_workflow.make_optional_module(bsa, "bsa", "Run BSA calculations");
  this->m_workflow.make_module_loop_flow(bif, bsa, Set_label_identifier_for_BSA(), "alpha-complex and partner's labels");

  this->m_workflow.set_end_module(bif);
  this->m_workflow.set_end_module(bsa);
}



  // /**
  //  \brief Step 1: Loads the particles from the input file. 

  //  \details This step is accomplished by the <a
  //  HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see also
  //  \cite lcb-estbl-10 . Note that this library allows defining highly
  //  parameterized PDB parsers, more or less stringent on the PDB
  //  format.  In particular, it is possible to load all the particles
  //  sharing a label into a C++ container. This step is taken care of by
  //  the class SBL::Models::T_PDB_file_loader.*/
  // inline void step_1_load_particles_from_PDB_file(void);


  // /**
  //  \brief Step 2: Finds the mediated interfaces defined by the primitive labels.

  //  \details This step is accomplished by the class
  //  T_Space_filling_model_interface_finder. For all possible pairs of
  //  different primitive labels, it looks for an existing mediated
  //  interface, counts the number of particles at the interface if any,
  //  and report the interface as an edge in the Interface graph. At the
  //  end of this step, the edges of the Interface graph are sorted in
  //  decreasing number of particles, and the existing mediated
  //  interfaces are reported.*/
  // inline void step_2_find_interfaces(void);

  // /**
  //  \brief Step 3 (optional): Computes the Buried Surface Area for each reported mediated interface. 

  //  \details This step is accomplished using the package
  //  \refPackage{Buried_surface_area}. Since the particles has not
  //  necessarily a predefined primitive label, the class
  //  SBL::CSB::T_Buried_surface_area_without_label is used: it takes as
  //  input a predicate checking that a particle has a given primitive
  //  label.*/
  // inline void step_3_compute_buried_surface_areas(void);
    

// //-------------------------------------------------------------------
// //-- Functions of general interest
// //-------------------------------------------------------------------

// template <class Traits>
// void T_Space_filling_model_interface_finder_workflow<Traits>::write_dot_file(void)
// {
//   std::string f_name = this->m_dapp.get_output_prefix() + "_graph.dot";
//   std::ofstream out(f_name.c_str());
//   this->m_finder.print(this->m_graph, out);
//   out.close();

//   if(this->m_dapp.verbose())
//     this->m_dapp.log() << "See the graph with:  circo -Tpdf " <<  f_name  << " -o " << this->m_dapp.get_output_prefix() << "_graph.pdf" << std::endl;
// }


// template <class Traits>
// void T_Space_filling_model_interface_finder_workflow<Traits>::write_xml_file(void)
// {
//   std::string f_name_xml = this->m_dapp.get_output_prefix() + "_graph.xml";
//   std::ofstream out_xml(f_name_xml.c_str());
//   boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);
//   *xml << boost::serialization::make_nvp("Binary_interfaces_graph", this->m_graph);
//   if(this->m_is_bsa)
//     *xml << boost::serialization::make_nvp("Buried_surface_areas", this->m_bsas);
    
//   delete xml;
//   out_xml.close();
// }


// template <class Traits>
// void T_Space_filling_model_interface_finder_workflow<Traits>::step_2_find_interfaces(void)
// {
//   if(this->m_dapp.verbose())
//     this->m_dapp.log() << std::endl << "Step 2: " << this->m_dapp.get_step_name(2) << "..."<< std::endl;

//   this->m_dapp.start_timer();

//   if(this->m_file_loader.get_data().empty())
//     this->step_1_load_particles_from_PDB_file();

//   std::vector<typename Traits::Particle_traits::Atom> particles_ESBTL;
//   for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
//     this->m_particles_builder(this->m_file_loader.get_data()[i].
// 			      get_or_create_model(this->m_file_loader.get_model_number()),
// 			      std::back_inserter(particles_ESBTL));

//   this->m_finder.set_only_interchains_contacts(this->m_extra_interface_only);
//   this->m_finder(particles_ESBTL.begin(), particles_ESBTL.end(), 
// 		 this->m_file_loader.get_radius_of_water_probe(), 
// 		 this->m_graph, 
// 		 this->m_threshold);

//   int n = boost::num_vertices(this->m_graph)*(boost::num_vertices(this->m_graph) - 1)/2 ;
//   this->m_dapp.log() << "Found " << boost::num_edges(this->m_graph) << " non empty binary interfaces over " << n << " pairs."<< std::endl;

//   if(this->m_dapp.verbose())
//     {
//       bool is_complete_intervor_analysis = false;
//       typename Traits::Interfaces_graph_edge_set edges(&this->m_graph);
//       for(typename boost::graph_traits<typename Traits::Interfaces_graph>::edge_iterator 
// 	    it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
// 	edges.insert(*it);

//       for(typename Traits::Interfaces_graph_edge_set::const_iterator it = edges.begin(); it != edges.end(); it++)
// 	{
// 	  this->m_dapp.log() << "-- " << boost::get(boost::edge_name, this->m_graph, *it)
// 			     << ": " << boost::get(boost::edge_weight, this->m_graph, *it) << " atoms defining " 
// 			     << boost::get(boost::edge_weight2, this->m_graph, *it) << " connected components." 
// 			     << std::endl;
// 	  if(boost::get(boost::edge_name, this->m_graph, *it).size() == 2)
// 	    this->m_dapp.log() << "-- advanced analysis with: sbl-intervor-ABW-atomic.exe" 
// 			       << " -f " << this->m_file_loader.get_input_file_name() 
// 			       << " -P " << boost::get(boost::edge_name, this->m_graph, *it)[0] 
// 			       << " -P " << boost::get(boost::edge_name, this->m_graph, *it)[1]
// 			       << " -v -o -l -w" << std::endl;
// 	  else
// 	    is_complete_intervor_analysis = true;
// 	}
//       if(is_complete_intervor_analysis)
// 	this->m_dapp.log() << "-- advanced analysis with: sbl-intervor-loaded-labels-atomic.exe" 
// 			   << " -f " << this->m_file_loader.get_input_file_name() 
// 			   << " -P " << this->m_partners_filename
// 			   << " -v -o -l -w" << std::endl;
//     }
  
//   this->m_dapp.stop_timer();
//   this->m_dapp.reset_timer();

// }

// template <class Traits>
// void T_Space_filling_model_interface_finder_workflow<Traits>::step_3_compute_buried_surface_areas(void)
// {
//   if(this->m_dapp.verbose())
//     this->m_dapp.log() << std::endl << "Step 3: " << this->m_dapp.get_step_name(3) << "..."<< std::endl;

//   this->m_dapp.start_timer();

//   if(this->m_file_loader.get_data().empty())
//     this->step_1_load_particles_from_PDB_file();

//   this->m_bsas.clear();

//   //construct the whole volume
//   std::vector<typename Traits::Particle_traits::Atom> particles_ESBTL;
//   for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
//     this->m_particles_builder(this->m_file_loader.get_data()[i].
// 			      get_or_create_model(this->m_file_loader.get_model_number()),
// 			      std::back_inserter(particles_ESBTL));

//   typename Traits::Buried_surface_area bsa(particles_ESBTL.begin(), particles_ESBTL.end(), 
// 						       this->m_file_loader.get_radius_of_water_probe());

//   for(typename boost::graph_traits<typename Traits::Interfaces_graph>::vertex_iterator 
// 	it = boost::vertices(this->m_graph).first; it != boost::vertices(this->m_graph).second; it++)
//     {
//       typename Traits::Is_in_partner is_in_partner(boost::get(boost::vertex_name, this->m_graph, *it));
//       double area = CGAL::to_double(bsa(is_in_partner));
//       this->m_bsas.insert(std::make_pair(boost::get(boost::vertex_name, this->m_graph, *it), area));
//     }
  
//   if(this->m_dapp.verbose())
//     {
//       this->m_dapp.log() << "Areas in squared Angstrom: " << std::endl;
//       for(typename std::map<typename Traits::Get_label_identifier::result_type, double>::const_iterator
// 	    it = this->m_bsas.begin(); it != this->m_bsas.end(); it++)
// 	{
// 	  this->m_dapp.log() << "-- " << it->first << ": " << it->second << std::endl;
// 	}
//     }

//   this->m_dapp.stop_timer();
//   this->m_dapp.reset_timer();

// }

#endif

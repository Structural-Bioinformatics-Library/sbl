#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_MANAGER_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_manager.hpp

   \brief Manager for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits> class T_Space_filling_model_shelling_diagram_surface_encoding_manager;

/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_manager,
   Manager for running the construction of the atom shelling trees of the binding patches of two input partners,

    \details The class is designed such that all the defined
   operations are independent from the particle model (atom or
   pseudo-atom)\, allowing to construct the binding patches of two
   partners in a molecular structure made of atoms or pseudo-atoms.

   \tparam SpaceFillingModelShellingDiagramSurfaceEncodingTraits
   Traits class defining the main data structures and algorithms used
   in the application (see
   T_Space_filling_model_shelling_diagram_surface_encoding_traits).

   }
*/
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
class T_Space_filling_model_shelling_diagram_surface_encoding_manager
{

  //Types

public:

  typedef T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits> Self;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                      m_specific_help;
  
  //! Alpha value of the alpha-complex.
  double                           m_alpha;

  //! Tag checking that shells with no boundary are included in the shelling forest.
  bool                             m_no_boundary_shell;

  //! Tag checking that the atom shelling forest is not cut to a simple tree.
  bool                             m_atom_shelling_forest;

  //! Threshold fore removing all shells in the shelling forests having less than a number of cells.
  int                              m_treshold_remove_shells;

  //! List of partners, represented by the concatenation of the chains' ids.
  std::vector<std::string>         m_partners;

  //! Load from a file the atoms of a molecule.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::PDB_file_loader               m_file_loader;
  
  //! Builder of particles from atoms (usefull for creating pseudo-atoms).
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::ESBTL_particles_builder       m_particles_builder;

  //! Classifier of the geometric model of the input molecule.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Model_classifier*             m_model_classifier;

  //! Classifier of the input molecular structure, i.e classify the particles following their labels and geometry..
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier*         m_structure_classifier;

  //! Builder of the boundary of the molecule from its alpha-complex.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary_builder              m_boundary_builder;

  //! alpha-complex of the input molecule.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex*                m_alpha_complex;

  //! alpha-complex of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex*                m_alpha_complex_A;

  //! Boundary data structure of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary                      m_boundary_A;

  //! Union-Find data structure for the halfedges of the boundary of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges m_uf_halfedges_A;

  //! Union-Find data structure for the faces of the boundary of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces     m_uf_faces_A;

  //! Shelling forest of the faces of the particles of binding patches of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest          m_face_shelling_A;

  //! Shelling forest of the particles of binding patches of the first partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest          m_atom_shelling_A;

  //! alpha-complex of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex*                m_alpha_complex_B;

  //! Boundary data structure of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary                      m_boundary_B;

  //! Union-Find data structure for the halfedges of the boundary of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges m_uf_halfedges_B;

  //! Union-Find data structure for the faces of the boundary of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces     m_uf_faces_B;

  //! Shelling forest of the faces of the particles of binding patches of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest          m_face_shelling_B;

  //! Shelling forest of the particles of binding patches of the second partner.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest          m_atom_shelling_B;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name,
									 const std::string& specific_help);

  //! \cond INTERNAL_PUBLIC_METHODS
  //! Destruct the classifiers and the alpha-complexes.
  inline ~T_Space_filling_model_shelling_diagram_surface_encoding_manager(void);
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
    
private:

  //! Identify the atoms with the first label at the interfaces between the given partners, and construct the corresponding alpha-complex and boundary.
  inline void identify_interface_particles(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label_1,
					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label_2);

  //! Compute the CCBS of binding patches of the input partner using Union-Find over the halfedges.
  inline void compute_CCB_of_patches(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary& boundary,
				      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges& uf_halfedges)const;

  //! Compute the CCS of binding patches of the input partner using Union-Find over the faces.
  inline void compute_CC_of_patches(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary& boundary,
				     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces& uf_faces)const;

  //! Mark the largest CCB for each binding patch of the input partner.
  inline void mark_largest_CCB_per_connected_component(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges& uf_halfedges,
							typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces& uf_faces)const;

  //! Compute the cc of the input shelling forest with the largest number of shells.
  template <class ShellingForest>
  inline typename ShellingForest::Shell get_root_of_largest_cc_of_shelling_forest(ShellingForest& shelling)const;

  //! Build the Atom Shelling Forest of the input partner by editing its Face Shelling Forest.
  inline void build_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest& face_shelling,
				       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling)const;
    
public:

  /**
   \brief Step 1: Load the atoms from the input file. 

   \details This step is accomplished by the <a
   HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see also
   \cite lcb-estbl-10 . Note that this library allows defining highly
   parameterized PDB parsers, more or less stringent on the PDB
   format.  In particular, it is possible to load all the particles
   sharing a label into a C++ container. This step is taken care of by
   the class SBL::Models::T_PDB_file_loader.*/
  inline void step_1_load_particles_from_PDB_file(void);

  /**
   \brief Step 2: Build the alpha-complex of the input molecular structure.

   \details In \vorshellE, the geometric model of a structure is
   represented using the \eql{\alpha}-complex of its atoms. The
   \refPackage{Alpha_complex_of_molecular_model} package defines the
   SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>
   class: each vertex of this \eql{\alpha}-complex is an atom as
   defined in the \refPackage{ParticleTraits} concept. Since
   \vorshellE is only used with atoms, only the model
   Default_atom_with_epick_traits is used. However, if one wishes to
   use \vorshellE with coarse grain models, the model
   Coarse_atom_with_epick_traits is also available.*/

  inline void step_2_build_alpha_complex(void);

  /**
   \brief Step 3: Identify the atoms at the interfaces between the two partners using the alpha-complex classifier.

   \details Classifying atoms and contacts between atoms has two
   aspects:

   \li the geometric models level: one wishes to find all the contacts
   in a molecular model. The \refPackage{Molecular_model_classifier}
   provides different geometric model classifiers. In particular, the
   SBL::CSB::T_Molecular_model_classifier_for_alpha_complex class is used
   when the geometric model is an \eql{\alpha}-complex.

   \li the systems level: one wishes to find all the atoms belonging
   to a given partner, or all contacts between atoms of two different
   partners. The \refPackage{Molecular_structure_classifier} provides
   the
   SBL::CSB::T_Molecular_structure_classifier<\TParam{ParticleWithSystemLabelTraits},
   \TParam{MolecularModelClassifier}> class to classify the atoms
   endowed with a partner's label. The second template parameter is a
   model classifier used to classify the contacts in the molecular
   model.*/
  inline void step_3_identify_interface_particles(void);

  /**
   \brief Step 4: Build the boundary data structure of the binding patche of each partner.

   \details As mentioned in section \ref sec-vorshell-defining-patches
   , the boundary of each partner is represented using the half-edge
   data structure (HDS) from the CGAL library. The package
   \refPackage{Union_of_balls_boundary_3} provides enriched data
   structures and algorithms for representing the boundary of a union
   of balls in 3D. In particular, the class
   SBL::GT::T_Union_of_balls_boundary_3_data_structure<\TParam{WeightedAlphaComplex3},
   \TParam{IS_CCW}, \TParam{HalfedgeDSBase}> encapsulates the HDS. The
   template parameters are as follows:
 
   \li \TParam{WeightedAlphaComplex3} is a 3D weighted
   \eql{\alpha}-complex of a set of balls. In \vorshellE, it is
   instantiated with a geometric model of a molecule using the class
   SBL::CSB::T_Alpha_complex_of_molecular_model.

   \li \TParam{IS_CCW} is a tag to orientate the half-edges of the HDS
   in the counter-clockwise orientation, or the opposite
   orientation. The default value is true.

   \li \TParam{HalfedgeDSBase} is the base representation of the
   HDS. It is by default the class
   CGAL::Halfedge_data_structure_default provided by the CGAL
   library. In \vorshellE, a slightly different model is used for
   improving the fifth step which requires intensively Union-Find
   operations: each half-edge and face of the HDS is also represented
   as a vertex of a Union-Find engine, allowing to use the class
   SBL::CADS::T_Union_find_specializes instead of
   SBL::CADS::T_Union_find_contains_with_map. Using
   SBL::CADS::T_Union_find_specializes yields faster Union-Find
   operations.*/
  inline void step_4_build_binding_patches_boundaries(void);

  /**
   \brief Step 5: Compute the CCBS of binding patches of the two partners using Union-Find over the halfedges.

   \details The CCBs are simply computed using Union-Find operations
   over the half-edges bounding the binding patch.  As mentioned in
   T_Space_filling_model_shelling_diagram_surface_encoding_manager::step_4_build_binding_patches_boundaries
   , the class SBL::CADS::T_Union_find_specializes<\TParam{T}> is
   used, where \TParam{T} is the base half-edge type of the HDS. The
   vertices of the Union-Find structure inherits from this base
   half-edge type and then are used as half-edges themselves.*/
  inline void step_5_compute_CCB_of_patches(void);

  /**
   \brief Step 6: Compute the CCS of binding patches of the two partners using Union-Find over the faces.

   \details The CCs are also computed using Union-Find operations by
   connecting all the faces of the HDS in a patch sharing opposite
   half-edges. Again, the class
   SBL::CADS::T_Union_find_specializes<\TParam{T}> is used, where
   \TParam{T} is the base face type of the HDS.*/
  inline void step_6_compute_CC_of_patches(void);

  /**
   \brief Step 7: Mark the largest CCB for each binding patch of the two partners.

   \details The largest CCB of each CC is marked as the boundary of
   the CC, all other CCBs being considered as holes. As mentionned in
   section \ref sec-patches-properties, only marking the faces of the
   largest CCB is not sufficient for computing the shelling
   forest. This step is done as follows:

   \li for each CC, we find the largest CCB bounding the CC;

   \li we glue together the CCBS having each one halfedge bounding the
   same particle: in this way, we glue the holes to larger CCBS
   sharing a common particle;

   \li we mark the faces bounding a halfedge in the recorded largest
   CCBS as at the boundary of its CC;

   \li if a binding patch has no boundary, we mark all the faces of
   the corresponding CC as at the boundary of this CC;
*/
  inline void step_7_mark_largest_CCB_per_connected_component(void);
  
  /**
   \brief Step 8: Build the Face Shelling Forests of the two partners using the SBL::CADS::T_Cell_complex_shelling_diagram builder.

   \details The face shelling forest is computed using the package
   \refPackage{Cell_complex_shelling_diagram}. This package provides
   data structures and algorithms for computing the shelling order
   diagram of the (d,d-1)-skeleton of a cell complex of dimension
   d. In particular, the class
   SBL::CADS::T_Cell_complex_shelling_diagram<\TParam{Cell},\TParam{IsLowerCell}>
   allows to construct such a diagram from a given cell complex. The
   parameter \TParam{Cell} is the representation of the cell in the
   cell-complex, that is a face of the HDS in this case. The parameter
   \TParam{IsLowerCell} is a less-operator for the cells and is set by
   default to the default less operator, if any. (NB: this operator is
   a <em>less</em> operator, not an operator checking that a cell is a
   face of codimension one of another cell.)`

   The construction of the shelling order diagram is done with the
   method
   SBL::CADS::T_Cell_complex_shelling_diagram::build <\TParam{CellComplexTraits}>(CellComplexTraits::Cell_complex)
   that performs the following operations:

   \li compute the dual graph of the (d,d-1)-skeleton of the input
   cell complex, where all cells located on the boundary are glued
   into a unique vertex called the boundary vertex.

   \li compute the distance of all vertices of the dual graph from the
   boundary vertex and set the shelling order of each cell following
   this distance,

   \li compute the connected components of cells having the same
   shelling order using Union-Find operations, and create one shell
   per connected component,

   \li link the shells of consecutive orders that are incident, i.e
   having at least two cells that are neighbors in the cell complex.

   For the requirements of the template parameter
   \TParam{CellComplexTraits}, see the package
   \refPackage{Cell_complex_shelling_diagram}. */
  inline void step_8_build_face_shelling_forests(void);

  /**
   \brief Step 9: Build the Atom Shelling Forests of the two partners by editing the corresponding Face Shelling Forests.

   \details The atom shelling tree is also computed using the package
   \refPackage{Cell_complex_shelling_diagram}. However, since the
   topology of the atom shelling tree can be deduced from the topology
   of the face shelling forest, we use the edit properties of the
   class SBL::CADS::T_Cell_complex_shelling_diagram. In particular, one
   can:

   \li copy a tree rooted at a given shell into a new
   SBL::CADS::T_Cell_complex_shelling_diagram (note that the shells in
   the new diagram will be empty, only the topology is copied),

   \li add any cell to a given shell,
   
   \li remove the empty shells that are not incident to any shell of
   higher order,
   
   \li reorder all the shells incident to a given shell of lower order
   by increasing size of cells,

   These four operations yield the atom shelling tree.*/
  inline void step_9_build_atom_shelling_trees(void);

  //! Run all the algorithms from Step 1 to Step 9.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS
  //! Print high level statistics on the shelling forests (for atoms or faces).
  template <class ShellingForest>
  inline void print_shelling_forest_statistics(const ShellingForest& shelling);
  
  //! Write in a VMD visualization state file the info for visualizing the partners.
  inline void write_VMD_partners(std::ostream& out);
  
  //! Write in a VMD visualization state file the info for visualizing the input atom shelling forest.
  inline void write_VMD_atom_shelling_tree(const std::string& file_name,
					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
					   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
					   std::ostream& out);

  //! Write in a Pymol script file the info for visualizing the partners.
  inline void write_pymol_partners(std::ostream& out);

  //! Write in a Pymol script file the info for visualizing the input atom shelling forest.
  inline void write_pymol_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
					     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
					     std::ostream& out);
  //! \endcond


  //! @}
  
};//end class T_Space_filling_model_shelling_diagram_surface_encoding_manager
  
//Implementation
  
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
T_Space_filling_model_shelling_diagram_surface_encoding_manager(const std::string& application_name,
								const std::string& specific_help)
  :m_dapp(application_name),
   m_specific_help(specific_help),
   m_alpha_complex(NULL),
   m_model_classifier(NULL),
   m_structure_classifier(NULL),
   m_alpha_complex_A(NULL),
   m_alpha_complex_B(NULL)
{ 
}

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
~T_Space_filling_model_shelling_diagram_surface_encoding_manager(void)
{
  if(this->m_alpha_complex != NULL) delete this->m_alpha_complex;
  if(this->m_model_classifier != NULL) delete this->m_model_classifier;
  if(this->m_structure_classifier != NULL) delete this->m_structure_classifier;
  if(this->m_alpha_complex_A != NULL) delete this->m_alpha_complex_A;
  if(this->m_alpha_complex_B != NULL) delete this->m_alpha_complex_B;
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost::program_options::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost::program_options::options_description interfaces_desc("Interfaces");
    interfaces_desc.add_options()
      ("partners,P",boost::program_options::value<std::vector<std::string> >(&this->m_partners),"Specifying a partner: regexp  [A-Z]+");

    boost::program_options::options_description shells_desc("Shells");
    shells_desc.add_options()
      ("treshold-remove-shells,T",boost::program_options::value<int>(&this->m_treshold_remove_shells)->default_value(15),"Remove from the atom shelling forest all shells at the root having less than the input treshold")
      ("atom-shelling-forest,F",boost::program_options::value<bool>(&this->m_atom_shelling_forest)->default_value(false)->implicit_value(true),"Take all patches rather than the largest for the atom shelling")
      ("no-boundary-shell",boost::program_options::value<bool>(&this->m_no_boundary_shell)->default_value(false)->implicit_value(true),"Make a shell for each patch with no boundary");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(interfaces_desc).
      add(shells_desc);

      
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
		  << "Space_filling_model_shelling_diagram_surface_encoding is an application providing several encoding of a binding patch," << std::endl
		  << "and notably the atom shelling tree, which generalized core-rim models." << std::endl
		  << "Binding patches can be compared using the Compatch application." << std::endl 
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
    if(!this->m_file_loader.is_valid_options(message)) 
      {
	std::cerr << message << std::endl;
	exit(EXIT_FAILURE);
      }
    
    if(this->m_partners.size() != 2)
      {
	std::cerr << "Incorrect number of input partners." <<std::endl;
	exit(EXIT_FAILURE);
      }
    
    
    //Construct output prefix for described options
    std::string prefix = "";
    for(unsigned i = 0; i < this->m_partners.size(); i++)
      prefix += "_P_" + this->m_partners[i] + "_";
    if(this->m_no_boundary_shell)
      prefix += "_B_";
    if(this->m_atom_shelling_forest)
      prefix += "_F_";
    if(this->m_treshold_remove_shells != 15)
      {
	std::ostringstream t_oss;
	t_oss << this->m_treshold_remove_shells;
	prefix += "_T_" + t_oss.str() + "_";
      }

    if(this->m_alpha != 0)
      {
	std::ostringstream alpha_oss;
	alpha_oss << this->m_alpha;
	std::string alpha = alpha_oss.str();
	int i = alpha.find_first_of('.');
	if(i != std::string::npos)
	  alpha = alpha.replace(i, 1, "_dot_");
	prefix += "_alpha_" + alpha + "_";
      }
    this->m_dapp.add_output_prefix(this->m_file_loader.get_output_prefix());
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

//-------------------------------------------------------------------
//-- Functions of general interest
//-------------------------------------------------------------------

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
write_VMD_partners
(std::ostream& out)
{ 
  std::string file_name = this->m_file_loader.get_input_file_name();
  int i = file_name.find_last_of('/');
  if(i == std::string::npos) i = 0;
  else i+=1;
  int j = file_name.find_last_of('.');
  if(j == std::string::npos)  j = file_name.size();
  std::string sub_file_name = file_name.substr(i, j - i);

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_molecule_from_pdb(this->m_file_loader.get_input_file_name(), out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_name_of_molecule(sub_file_name + ": Complex + Interfacial water", out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_cartoon_representation(out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("blue", out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_chains_selection(this->m_partners[0], this->m_file_loader.is_loaded_hydrogen(), out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_cartoon_representation(out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("red", out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_chains_selection(this->m_partners[1], this->m_file_loader.is_loaded_hydrogen(), out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);



  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
  this->m_structure_classifier->get_particles_at_interface(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Mediator_labels_traits::W_LABEL, 
							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL, 
							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
							   std::back_inserter(particles));
  if(!particles.empty())
    { 
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_VDW_representation(out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color("gray", out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_atom_selection(particles.begin(), particles.end(), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);
    }

  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> alpha_complex_particles;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Finite_vertices_iterator 
	it = this->m_alpha_complex->finite_vertices_begin(); it != this->m_alpha_complex->finite_vertices_end(); it++)
    alpha_complex_particles.push_back(it);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_radii_of_atoms(alpha_complex_particles.begin(),
						       alpha_complex_particles.end(),
						       this->m_file_loader.get_radius_of_water_probe(), out);
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
write_VMD_atom_shelling_tree
(const std::string& file_name,
 typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
 typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
 typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
 std::ostream& out)
{ 
  int i = this->m_file_loader.get_input_file_name().find_last_of('/');
  if(i == std::string::npos) i = 0;
  else i+=1;
  int j = this->m_file_loader.get_input_file_name().find_last_of('.');
  if(j == std::string::npos)  j = this->m_file_loader.get_input_file_name().size();
  std::string sub_file_name = this->m_file_loader.get_input_file_name().substr(i, j - i);
  std::string mol_name = sub_file_name + ": Binding Patches " + SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::to_string(label);

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_molecule_from_pdb(file_name, out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_name_of_molecule(mol_name, out);

  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> all_particles;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
	it = atom_shelling.shells_begin(); it != atom_shelling.shells_end(); it++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell s = *it;
      std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
      for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
       	    jt = atom_shelling.cells_begin(s); jt != atom_shelling.cells_end(s); jt++)
	{
	  particles.push_back(jt->particle);
	  all_particles.push_back(jt->particle);
	}

      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_VDW_representation(out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_representation_color(atom_shelling.get_color_of_shell(s), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_atom_selection(particles.begin(), particles.end(), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::add_new_representation(out);
    }
  
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_new_radii_of_atoms(all_particles.begin(),
						       all_particles.end(),
						       this->m_file_loader.get_radius_of_water_probe(), out);
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
write_pymol_partners(std::ostream& out)
{ 
  std::string file_name = this->m_file_loader.get_input_file_name();
  int i = file_name.find_last_of('/');
  if(i == std::string::npos) i = 0;
  else i+=1;
  int j = file_name.find_last_of('.');
  if(j == std::string::npos)  j = file_name.size();
  std::string sub_file_name = file_name.substr(i, j - i);

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_molecule_from_pdb(this->m_file_loader.get_input_file_name(), out);


  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_chains_selection("partnerA", this->m_partners[0], this->m_file_loader.is_loaded_hydrogen(), out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("partnerA", "blue", out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_cartoon_representation("partnerA", out);

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_chains_selection("partnerB", this->m_partners[1], this->m_file_loader.is_loaded_hydrogen(), out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("partnerB", "red", out);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_cartoon_representation("partnerB", out);


  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
  this->m_structure_classifier->get_particles_at_interface(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Mediator_labels_traits::W_LABEL, 
							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL, 
							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
							   std::back_inserter(particles));
  if(!particles.empty())
    { 
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_atom_selection("InterfacialWater", particles.begin(), particles.end(), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color("InterfacialWater", "gray", out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_VDW_representation("InterfacialWater", out);
    }
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
write_pymol_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling,
			       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex&  alpha_complex,
			       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label,
			       std::ostream& out)
{ 
  unsigned index = 0;
  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> all_particles;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
  	it = atom_shelling.shells_begin(); it != atom_shelling.shells_end(); it++, index++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell s = *it;
      std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles;
      for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
       	    jt = atom_shelling.cells_begin(s); jt != atom_shelling.cells_end(s); jt++)
  	{
  	  particles.push_back(jt->particle);
  	  all_particles.push_back(jt->particle);
  	}

      std::ostringstream oss;
      oss << "Shell" << SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::to_string(label) << index;
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_atom_selection(oss.str(), particles.begin(), particles.end(), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_VDW_representation(oss.str(), out);
      SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_representation_color(oss.str(), atom_shelling.get_color_of_shell(s), out);
    }
}
//! \endcond

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_1_load_particles_from_PDB_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: Loading and parsing the PDB file..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build(this->m_partners.begin(), 
				      this->m_partners.end());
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


template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_2_build_alpha_complex(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: Building the alpha-complex..."<< std::endl;

  if(this->m_file_loader.get_data().empty())
    this->step_1_load_particles_from_PDB_file();

  this->m_dapp.start_timer();

  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;

  std::vector<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Atom> particles_ESBTL;
  for(unsigned i = 0; i < this->m_file_loader.get_data().size(); i++)
    this->m_particles_builder(this->m_file_loader.get_data()[i].
			      get_or_create_model(this->m_file_loader.get_model_number()),
			      std::back_inserter(particles_ESBTL));

  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Triangulation  T(particles_ESBTL.begin(), particles_ESBTL.end(), 
												  this->m_file_loader.get_radius_of_water_probe());
  this->m_alpha_complex = new typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex(T, this->m_alpha);
 
  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
identify_interface_particles(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label_1,
			     typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::Label label_2)
{
  std::set<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle, 
	   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Is_less_particle>              particles_at_interface;
  this->m_structure_classifier->get_particles_at_interface(label_1, label_2,
							   std::inserter(particles_at_interface, particles_at_interface.begin()));
  this->m_structure_classifier->get_particles_at_interface(label_1, label_2,
							   SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Mediator_labels_traits::W_LABEL,
							   std::inserter(particles_at_interface, particles_at_interface.begin()));

  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Finite_vertices_iterator
	it = this->m_alpha_complex->finite_vertices_begin(); it != this->m_alpha_complex->finite_vertices_end(); it++)
    if(particles_at_interface.find(it) != particles_at_interface.end())
      {
	assert(it->is_partner() && it->get_partner_label() == label_1);
	it->set_at_interface();
      }
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_3_identify_interface_particles(void)
{
  if(this->m_alpha_complex == NULL)
    this->step_2_build_alpha_complex();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: Identifying binding patch atoms..."<< std::endl;
  this->m_dapp.start_timer();

  if(this->m_model_classifier != NULL)
    delete this->m_model_classifier;
  if(this->m_structure_classifier != NULL)
    delete this->m_structure_classifier;

  this->m_model_classifier = new typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Model_classifier(*this->m_alpha_complex);
  this->m_structure_classifier = new typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier(*this->m_model_classifier);

  this->identify_interface_particles(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL,
				     SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL);

  this->identify_interface_particles(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
				     SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_4_build_binding_patches_boundaries(void)
{
  if(this->m_alpha_complex == NULL)
    this->step_3_identify_interface_particles();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Build the boundary data structure of the binding patch of each partner..." << std::endl;
  this->m_dapp.start_timer();

  if(this->m_alpha_complex_A != NULL)
    delete this->m_alpha_complex_A;
  if(this->m_alpha_complex_B != NULL)
    delete this->m_alpha_complex_B;

  std::vector<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles_A;
  this->m_structure_classifier->get_particles(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL,
					      std::back_inserter(particles_A));
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Triangulation T_A;
  for(unsigned i = 0; i < particles_A.size(); i++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Triangulation::Vertex_handle 
	v = T_A.insert(*particles_A[i], this->m_file_loader.get_radius_of_water_probe());
      if(particles_A[i]->is_at_interface())
	v->set_at_interface();      
    }
  this->m_alpha_complex_A = new typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex(T_A, this->m_alpha);
  this->m_boundary_builder(this->m_boundary_A, *this->m_alpha_complex_A);

  std::vector<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle> particles_B;
  this->m_structure_classifier->get_particles(SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
					      std::back_inserter(particles_B));
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Triangulation T_B;
  for(unsigned i = 0; i < particles_B.size(); i++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Triangulation::Vertex_handle 
	v = T_B.insert(*particles_B[i], this->m_file_loader.get_radius_of_water_probe());
      if(particles_B[i]->is_at_interface())
	v->set_at_interface();      
    }
  this->m_alpha_complex_B = new typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex(T_B, this->m_alpha);
  this->m_boundary_builder(this->m_boundary_B, *this->m_alpha_complex_B);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
compute_CCB_of_patches(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary& boundary,
			typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges& uf_halfedges)const
{
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
    if(it->is_at_interface() && !it->is_full_sphere())
      {
	typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle h = it->halfedge();
	do
	  {
	    if(!h->opposite()->face()->is_at_interface())
	      uf_halfedges.make_set(&*h);
	    h = h->next();
	  }
	while(h != it->halfedge());
	
	for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Hole_leader_iterator jt = boundary.holes_begin(it); jt != boundary.holes_end(it); jt++)
	  {
	    typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle g = *jt;
	    do
	      {
		if(!g->opposite()->face()->is_at_interface())
		  uf_halfedges.make_set(&*g);
		g = g->next();
	      }
	    while(g != *jt);
	  }
      }

  for(unsigned i = 0; i < uf_halfedges.get_number_of_vertices(); i++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle h = uf_halfedges[i]->next();
      if(!h->opposite()->face()->is_at_interface())
	uf_halfedges.union_sets(uf_halfedges[i], &*h);
      else
	{
	  assert(h->opposite()->next()->face()->is_at_interface());
	  assert(!h->opposite()->next()->opposite()->face()->is_at_interface());
	  uf_halfedges.union_sets(uf_halfedges[i], &*h->opposite()->next());
	}
	
      h = uf_halfedges[i]->prev();
      if(!h->opposite()->face()->is_at_interface())
	uf_halfedges.union_sets(uf_halfedges[i],  &*h);
      else
	{
	  assert(h->opposite()->prev()->face()->is_at_interface());
	  assert(!h->opposite()->prev()->opposite()->face()->is_at_interface());
	  uf_halfedges.union_sets(uf_halfedges[i],  &*h->opposite()->prev());
	}

    }
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_5_compute_CCB_of_patches(void)
{

  if(this->m_boundary_A.size_of_vertices() == 0)
    this->step_4_build_binding_patches_boundaries();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 5: Computing the connected components of the patches' boundaries" << std::endl;
  this->m_dapp.start_timer();

  this->compute_CCB_of_patches(this->m_boundary_A, this->m_uf_halfedges_A);
  this->compute_CCB_of_patches(this->m_boundary_B, this->m_uf_halfedges_B);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
compute_CC_of_patches(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary& boundary,
		       typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces& uf_faces)const
{
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_iterator it = boundary.faces_begin(); it != boundary.faces_end(); it++)
    if(it->is_at_interface())
      uf_faces.make_set(&*it);

  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_iterator it = boundary.halfedges_begin(); it != boundary.halfedges_end(); it++)
    if(it->face()->is_at_interface() && it->opposite()->face()->is_at_interface())
      uf_faces.union_sets(&*it->face(), &*it->opposite()->face());
    
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_6_compute_CC_of_patches(void)
{

  if(this->m_uf_halfedges_A.get_number_of_vertices() == 0)
    this->step_5_compute_CCB_of_patches();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 6: Computing the connected components of the patches"<< std::endl;
  this->m_dapp.start_timer();
    
  this->compute_CC_of_patches(this->m_boundary_A, this->m_uf_faces_A);
  this->compute_CC_of_patches(this->m_boundary_B, this->m_uf_faces_B);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
mark_largest_CCB_per_connected_component(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges& uf_halfedges,
					  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces& uf_faces)const
{  
  std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_handle, typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle> 
    largest_CCB_map;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges::Leaders_iterator
	it = uf_halfedges.leaders_begin(); it != uf_halfedges.leaders_end(); it++)
    {
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_handle f = (*it)->face();
      assert(f->is_at_interface());
      f = (typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_handle)uf_faces.find_set(&*f);

      typename std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_handle, typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle>::iterator
	find = largest_CCB_map.find(f);
      if(find == largest_CCB_map.end())
	largest_CCB_map.insert(std::make_pair(f, *it));
      else if(uf_halfedges.get_size_of_independent_set(&*find->second) < uf_halfedges.get_size_of_independent_set(*it))
	find->second = (typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle)*it;
    }

  //add boundary of holes to boundary of patches sharing a common particle
  for(unsigned i = 0; i < uf_halfedges.get_number_of_vertices(); i++)
    for(unsigned j = i+1; j < uf_halfedges.get_number_of_vertices(); j++)
      if(*uf_halfedges[i]->face()->get_dual_simplex() == *uf_halfedges[j]->face()->get_dual_simplex())
	uf_halfedges.union_sets(uf_halfedges[i], uf_halfedges[j]);

  //mark on boundary the corresponding faces
  for(typename std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Face_handle, typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Boundary::Halfedge_handle>::iterator
	it = largest_CCB_map.begin(); it != largest_CCB_map.end(); it++)
    for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_halfedges::Independent_set_iterator
	  jt = uf_halfedges.independent_set_begin(uf_halfedges.find_set(&*it->second)); 
	jt != uf_halfedges.independent_set_end(uf_halfedges.find_set(&*it->second)); jt++)
      (*jt)->face()->set_patch_boundary();

  //case of isolated particles, i.e faces without any bounding halfedge
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Union_find_boundary_faces::Leaders_iterator
	it = uf_faces.leaders_begin(); it != uf_faces.leaders_end(); it++)
    if((*it)->is_full_sphere())
      {
	assert(uf_faces.get_size_of_independent_set(*it) == 1);
	(*it)->set_patch_boundary();
      }

}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_7_mark_largest_CCB_per_connected_component(void)
{

  if(this->m_uf_faces_A.get_number_of_vertices() == 0)
    this->step_6_compute_CC_of_patches();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 7: Marking largest ccbs per connected component"<< std::endl;
  this->m_dapp.start_timer();
  
  this->mark_largest_CCB_per_connected_component(this->m_uf_halfedges_A, this->m_uf_faces_A);
  this->mark_largest_CCB_per_connected_component(this->m_uf_halfedges_B, this->m_uf_faces_B);
    
  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}


template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_8_build_face_shelling_forests(void)
{
  if(!this->m_uf_halfedges_A[0]->face()->is_at_patch_boundary())
    this->step_7_mark_largest_CCB_per_connected_component();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 8: Building shelling order forests"<< std::endl;
  this->m_dapp.start_timer();
    
  this->m_face_shelling_A.template build<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_complex_traits>(this->m_boundary_A, this->m_no_boundary_shell);
  this->print_shelling_forest_statistics(this->m_face_shelling_A); 

  this->m_face_shelling_B.template build<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_complex_traits>(this->m_boundary_B, this->m_no_boundary_shell);
  this->print_shelling_forest_statistics(this->m_face_shelling_B);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
    
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
template <class ShellingForest>
typename ShellingForest::Shell
T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
get_root_of_largest_cc_of_shelling_forest(ShellingForest& shelling)const
{
  typename ShellingForest::Shell max_s;
  int max_n = -1;
  for(typename ShellingForest::Shells_of_same_order_iterator 
  	it = shelling.shells_of_same_order_begin(1); it != shelling.shells_of_same_order_end(1); it++)
    {
      int n = 0;
      std::stack<typename ShellingForest::Shell> shells;
      shells.push(*it);
      while(!shells.empty())
	{
	  typename ShellingForest::Shell v = shells.top();
	  shells.pop();
	  n += shelling.get_number_of_cells_in_shell(v);
	  for(typename ShellingForest::Next_shells_iterator 
		jt = shelling.next_shells_begin(v); jt != shelling.next_shells_end(v); jt++)
	    shells.push(*jt);
	}
      if(n > max_n)
	{
	  max_n = n;
	  max_s = *it;
	}
    }
  assert(max_n > 0);
  return max_s;
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
build_atom_shelling_tree(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest& face_shelling,
			 typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest& atom_shelling)const
{  //copy the forest structure from s (largest c.c. of face shelling)
  //into the atom shelling forest.
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shell s = this->get_root_of_largest_cc_of_shelling_forest(face_shelling);
  if(this->m_atom_shelling_forest)
    atom_shelling.copy(face_shelling);
  else
    atom_shelling.copy(face_shelling, s);

  //create a map between the shells
  std::map<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shell,
	   typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell> face_to_atom_shell_map;
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shells_iterator face_it = face_shelling.shells_begin();
  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator atom_it = atom_shelling.shells_begin();
  for(; face_it != face_shelling.shells_end() && atom_it != atom_shelling.shells_end(); face_it++)
    if(this->m_atom_shelling_forest || face_shelling.is_over_shell_of(s, *face_it))
      {
	face_to_atom_shell_map.insert(std::make_pair(*face_it, *atom_it));
	atom_it++;
      }
    
  //associate the shells that may contains a particle in the atom shelling
  typedef std::multimap<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Structure_classifier::Particle_handle, 
			typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell, 
			typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Is_less_particle>              Particles_to_shell_map;                     
  Particles_to_shell_map  particles_to_shell;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shells_of_same_order_iterator 
	it = face_shelling.shells_of_same_order_begin(1); it != face_shelling.shells_of_same_order_end(1); it++)
    {
      //avoid shells that are two small
      if(this->m_treshold_remove_shells > face_shelling.get_number_of_cells_under_shell(*it))
	continue;
	
      std::set<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shell> shells;
      shells.insert(*it);
      std::stack<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shell> remaining_shells;
      remaining_shells.push(*it);
      while(!remaining_shells.empty())
	{
	  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Shell t = remaining_shells.top();
	  remaining_shells.pop();

	  if(!this->m_atom_shelling_forest && !face_shelling.is_over_shell_of(s, t))
	    continue;

	  assert(face_to_atom_shell_map.find(t) != face_to_atom_shell_map.end());
	  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell atom_shell = face_to_atom_shell_map[t];
	  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Cells_of_shell_iterator
		jt = face_shelling.cells_begin(t); jt != face_shelling.cells_end(t); jt++)
	    particles_to_shell.insert(std::make_pair((*jt)->get_dual_simplex(), atom_shell));

	  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Face_shelling_forest::Next_shells_iterator
		jt = face_shelling.next_shells_begin(t); jt != face_shelling.next_shells_end(t); jt++)
	    remaining_shells.push(*jt);
	}
    }

  //compute the set of mandatory shells, i.e the shells having at
  //least one particle that cannot be found in any other shell
  std::set<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell> mandatory_shells;
  unsigned nb_particles = 0;
  for(typename Particles_to_shell_map::const_iterator it = particles_to_shell.begin(); it != particles_to_shell.end(); 
      it = particles_to_shell.upper_bound(it->first))
    {
      nb_particles++;
      typename Particles_to_shell_map::const_iterator next = it;
      next++;
      if(next == particles_to_shell.end() || !(*next->first == *it->first))
  	mandatory_shells.insert(it->second);
    }

  //remove from the map the shells that are not mandatory               
  Particles_to_shell_map  removed_particles_to_shell;
  typename Particles_to_shell_map::iterator it = particles_to_shell.begin();
  while(it != particles_to_shell.end())
    {
      typename Particles_to_shell_map::iterator next = it;
      next++;
      if(mandatory_shells.find(it->second) == mandatory_shells.end())
  	{
  	  removed_particles_to_shell.insert(std::make_pair(it->first, it->second));
  	  particles_to_shell.erase(it);
  	}
      it = next;
    }

  //add particles to the associated shell having the lowest shelling order
  unsigned nb_epured_particles = 0;
  for(typename Particles_to_shell_map::const_iterator it = particles_to_shell.begin(); it != particles_to_shell.end(); 
      it = particles_to_shell.upper_bound(it->first))
    {
      nb_epured_particles++;
      typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell shell = it->second;
      typename Particles_to_shell_map::const_iterator end = particles_to_shell.upper_bound(it->first);
      for(typename Particles_to_shell_map::const_iterator jt = it; jt != end; jt++)
	if(jt->second != it->second)
	  if(atom_shelling.get_shelling_order_of_shell(it->second) > atom_shelling.get_shelling_order_of_shell(jt->second))
	    shell = jt->second;
      
      atom_shelling.add_cell_to_shell(it->first, shell);
    }

  //if particles were unfortunately remove from not mandatory shells, we reinsert them
  if(nb_particles != nb_epured_particles)
    for(typename Particles_to_shell_map::const_iterator it = removed_particles_to_shell.begin(); it != removed_particles_to_shell.end(); 
  	it = removed_particles_to_shell.upper_bound(it->first))
      if(!atom_shelling.get_shell_of_cell(it->first).second)
  	{
  	  typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shell shell = it->second;
  	  typename Particles_to_shell_map::const_iterator end = removed_particles_to_shell.upper_bound(it->first);
  	  bool found = (mandatory_shells.find(shell) != mandatory_shells.end());
  	  for(typename Particles_to_shell_map::const_iterator jt = it; !found && jt != end; jt++)
  	    if(mandatory_shells.find(jt->second) != mandatory_shells.end())
  	      {
  		shell = jt->second;
  		found = true;
  	      }
  	    else if(atom_shelling.get_shelling_order_of_shell(it->second) > atom_shelling.get_shelling_order_of_shell(jt->second))
  	      shell = jt->second;
      
  	  atom_shelling.add_cell_to_shell(it->first, shell);
  	  if(found)
  	    mandatory_shells.insert(shell);
  	}

  //Remove the empty remaining shells.
  atom_shelling.remove_empty_shells();

  //Reorder the shells.
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator
	it = atom_shelling.shells_begin();  it != atom_shelling.shells_end(); it++)
    atom_shelling.reorder_next_shells(*it);

  //todo: save maximal order
  //todo: statistics over the number of duplicated faces per particle and in total
}

template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
step_9_build_atom_shelling_trees(void)
{

  if(this->m_face_shelling_A.get_maximal_shelling_order() == 0)
    this->step_8_build_face_shelling_forests();

  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 9: Building the atom shelling tree"<< std::endl;
  this->m_dapp.start_timer();

  std::string f_name_vmd = this->m_dapp.get_output_prefix() + "_atom_shells.vmd";
  std::string f_name_pymol = this->m_dapp.get_output_prefix() + "_atom_shells.pml";
  std::ofstream out_vmd(f_name_vmd.c_str());
  std::ofstream out_pymol(f_name_pymol.c_str());

  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::VMD_writer::print_preambule(out_vmd);

  this->write_VMD_partners(out_vmd);
  this->write_pymol_partners(out_pymol);
  
  this->build_atom_shelling_tree(this->m_face_shelling_A, this->m_atom_shelling_A); 
  std::string f_name_dot_A = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_A.dot";
  std::ofstream out_dot_A(f_name_dot_A.c_str());
  if(this->m_dapp.verbose())
    this->print_shelling_forest_statistics(this->m_atom_shelling_A); 
  else
    this->m_dapp.log() << "Maximal SO for first partner: " << this->m_atom_shelling_A.get_maximal_shelling_order() << std::endl;
  this->m_atom_shelling_A.print(out_dot_A);
  out_dot_A.close();
    
  std::string f_name_pdb_A = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_A.pdb";
  std::ofstream out_pdb_A(f_name_pdb_A.c_str());
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
	it = this->m_atom_shelling_A.shells_begin(); it != this->m_atom_shelling_A.shells_end();
      it++)
    for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
	  jt = this->m_atom_shelling_A.cells_begin(*it); jt != this->m_atom_shelling_A.cells_end(*it);
	jt++)
      out_pdb_A << (*jt).particle->to_pdb() << std::endl;
  out_pdb_A.close();
  
  this->write_VMD_atom_shelling_tree(f_name_pdb_A, this->m_atom_shelling_A, *this->m_alpha_complex_A, 
				     SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL,
				     out_vmd);
  this->write_pymol_atom_shelling_tree(this->m_atom_shelling_A, *this->m_alpha_complex_A, 
				       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::A_LABEL,
				       out_pymol);


  this->build_atom_shelling_tree(this->m_face_shelling_B, this->m_atom_shelling_B);
  std::string f_name_dot_B = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_B.dot";
  std::ofstream out_dot_B(f_name_dot_B.c_str());
  if(this->m_dapp.verbose())
    this->print_shelling_forest_statistics(this->m_atom_shelling_B); 
  else
    this->m_dapp.log() << "Maximal SO for second partner: " << this->m_atom_shelling_B.get_maximal_shelling_order() << std::endl;
  this->m_atom_shelling_B.print(out_dot_B);
  out_dot_B.close();
    
  std::string f_name_pdb_B = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_B.pdb";
  std::ofstream out_pdb_B(f_name_pdb_B.c_str());
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Shells_iterator 
	it = this->m_atom_shelling_B.shells_begin(); it != this->m_atom_shelling_B.shells_end();
      it++)
    for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Atom_shelling_forest::Cells_of_shell_iterator
	  jt = this->m_atom_shelling_B.cells_begin(*it); jt != this->m_atom_shelling_B.cells_end(*it);
	jt++)
      out_pdb_B << (*jt).particle->to_pdb() << std::endl;
  out_pdb_B.close();

  this->write_VMD_atom_shelling_tree(f_name_pdb_B, this->m_atom_shelling_B, *this->m_alpha_complex_B, 
				     SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
				     out_vmd);
  this->write_pymol_atom_shelling_tree(this->m_atom_shelling_B, *this->m_alpha_complex_B, 
				       SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Particle_traits::Partner_labels_traits::B_LABEL,
				       out_pymol);

  std::list<typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Particle_handle> alpha_complex_particles;
  for(typename SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Alpha_complex::Finite_vertices_iterator 
	it = this->m_alpha_complex->finite_vertices_begin(); it != this->m_alpha_complex->finite_vertices_end(); it++)
    alpha_complex_particles.push_back(it);
  SpaceFillingModelShellingDiagramSurfaceEncodingTraits::Pymol_writer::print_new_radii_of_atoms(alpha_complex_particles.begin(),
							 alpha_complex_particles.end(),
							 this->m_file_loader.get_radius_of_water_probe(), out_pymol);
  
  out_vmd.close();
  out_pymol.close();

  std::string f_name_xml_A = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_A.xml";
  std::ofstream out_xml_A(f_name_xml_A.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml_A);
  *xml << boost::serialization::make_nvp("atom_shelling_forest", this->m_atom_shelling_A);
  delete xml;
  out_xml_A.close();
  std::string f_name_xml_B = this->m_dapp.get_output_prefix() + "_atom_shelling_forest_B.xml";
  std::ofstream out_xml_B(f_name_xml_B.c_str());
  xml = new boost::archive::xml_oarchive(out_xml_B);
  *xml << boost::serialization::make_nvp("atom_shelling_forest", this->m_atom_shelling_B);
  delete xml;
  out_xml_B.close();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
    
}

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
template <class ShellingForest>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
print_shelling_forest_statistics(const ShellingForest& shelling)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "-- maximal shelling order: " << shelling.get_maximal_shelling_order() << std::endl;
      this->m_dapp.log() << "-- number of connected components per shelling order: " << std::endl;
      this->m_dapp.log() << "-- --";
      for(unsigned i = 1; i <= shelling.get_maximal_shelling_order(); i++)
	this->m_dapp.log() << " " << shelling.get_number_of_shells_of_same_order(i);
      this->m_dapp.log() << std::endl;
      this->m_dapp.log() << "-- number of cells per shelling order: " << std::endl;
      this->m_dapp.log() << "-- --";
      unsigned n = 0;
      for(unsigned i = 1; i <= shelling.get_maximal_shelling_order(); i++)
	{
	  n += shelling.get_number_of_cells_of_shelling_order(i);
	  this->m_dapp.log() << " " << shelling.get_number_of_cells_of_shelling_order(i);
	}
      this->m_dapp.log() << std::endl;
      this->m_dapp.log() << "-- -- Total: " << n << std::endl;
    }
}
//! \endcond

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelShellingDiagramSurfaceEncodingTraits>
void T_Space_filling_model_shelling_diagram_surface_encoding_manager<SpaceFillingModelShellingDiagramSurfaceEncodingTraits>::
run_application(void)
{
  std::string step_1 = "Loading the PDB file";
  std::string step_2 = "Building the alpha-complex";
  std::string step_3 = "Identifying interface atoms";
  std::string step_4 = "Building the HDS for binding patches";
  std::string step_5 = "Computing CCB  of patches";
  std::string step_6 = "Computing CC of patches";
  std::string step_7 = "Marking largest CCB per CC";
  std::string step_8 = "Building shelling order forests";
  std::string step_9 = "Building atom shelling trees";
  
  this->step_1_load_particles_from_PDB_file();
  this->step_2_build_alpha_complex();
  this->step_3_identify_interface_particles();
  this->step_4_build_binding_patches_boundaries();
  this->step_5_compute_CCB_of_patches();
  this->step_6_compute_CC_of_patches();
  this->step_7_mark_largest_CCB_per_connected_component();
  this->step_8_build_face_shelling_forests();
  this->step_9_build_atom_shelling_trees();

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      this->m_dapp.log() << step_1 <<  this->m_dapp.get_time(0) << std::endl;
      this->m_dapp.log() << step_2 <<  this->m_dapp.get_time(1) << std::endl;
      this->m_dapp.log() << step_3 <<  this->m_dapp.get_time(2) << std::endl;
      this->m_dapp.log() << step_4 <<  this->m_dapp.get_time(3) << std::endl;
      this->m_dapp.log() << step_5 <<  this->m_dapp.get_time(4) << std::endl;
      this->m_dapp.log() << step_6 <<  this->m_dapp.get_time(5) << std::endl;
      this->m_dapp.log() << step_7 <<  this->m_dapp.get_time(6) << std::endl;
      this->m_dapp.log() << step_8 <<  this->m_dapp.get_time(7) << std::endl;
      this->m_dapp.log() << step_9 <<  this->m_dapp.get_time(8) << std::endl;
      
      this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
       this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

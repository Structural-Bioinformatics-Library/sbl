#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_MANAGER_HPP_

/**
   \file Space_filling_model_coarse_graining_manager.hpp

   \brief Manager for running the construction of a coarse grain model of an input set of 3D balls or a molecular structure.

   \author Tom Dreyfus


 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class SpaceFillingModelCoarseGrainingTraits> class T_Space_filling_model_coarse_graining_manager;

/**
   \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_manager,     
    Manager for running the construction of a coarse grain model of an input set of 3D balls or a molecular structure.,

    \details The class is designed such that the input data format can
     be either a collection of 3D balls or a molecular structure.

   \tparam SpaceFillingModelCoarseGrainingTraits Traits class defining
   the main data structures and algorithms used in the application
   (see T_Space_filling_model_coarse_graining_traits).

   }
*/
template <class SpaceFillingModelCoarseGrainingTraits>
class T_Space_filling_model_coarse_graining_manager
{

  //Types

public:

  typedef T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits> Self;

  //to move in a separate class
  struct Cover_ball_serialized;

  struct Cover_serialized;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                                  m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                                       m_specific_help;
  
  //! Alpha value of the alpha-complex.
  double                                                                            m_alpha;

  //! Tag checking that the number of connected components in the inner cover has to be at most the one in the input domain.
  bool                                                                              m_cc_enforced;

  //! When selected, number of balls to be selected in the inner cover.
  int                                                                               m_n_selection;

  //! For the constrained version, set the number of balls to be selected in the inner cover of the constraints.
  int                                                                               m_constrained_n_selection;

  //! When selected, ratio of the number of balls to be selected in the inner cover, w.r.t the number of input balls.
  double                                                                            m_s_ratio;

  //! When selected, ratio of the volume of the inner cover to reach until we stop to select the balls, w.r.t the volume of the input domain.
  double                                                                            m_ratio;

  //! Epsilon value used for the epsilon-sampling of the boundary of the union of the input balls, for constructing the outer cover.
  double                                                                            m_epsilon_sampling;

  //! Epsilon value used as an error when looking for the interpolated cover that best approximates the volume of the input domain.
  double                                                                            m_epsilon_interpolated;

  //! Load from a file the atoms of a molecule or the listed spheres.
  typename SpaceFillingModelCoarseGrainingTraits::File_loader                       m_file_loader;

  //! Alpha-complex of the input set of spheres/atoms.
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex*>       m_alpha_complex;

  //! Boundary of the union of the input 3D balls.
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Boundary*>            m_boundary;

  //! Medial-axis of the union of the input 3D balls.
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Medial_axis*>         m_medial_axis;

  //! Greedy selection algorithm used for cosntructing the inner cover.
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Greedy_selection*>    m_greedy_selection;

  //! Inner cover where the balls are represented by the vertices of the medial-axis.
  std::vector<std::vector<typename SpaceFillingModelCoarseGrainingTraits::
			  Medial_axis::Vertex_handle> >                             m_selection;

  //! Outer cover constructed from the inner cover.
  std::vector<std::vector<typename SpaceFillingModelCoarseGrainingTraits::
			  Input_kernel::Sphere_3> >                                         m_outer_cover;

  //! Interpolated cover constructed from the inner and outer covers.
  std::vector<std::vector<typename SpaceFillingModelCoarseGrainingTraits::
			  Input_kernel::Sphere_3> >                                         m_interpolated_cover;

  //! @}
  //! \name Constructors / Destructors
  //! @{
    
public:
  
  //! Construct the manager by initializing the name of the application, and the specific helper to use.
  inline T_Space_filling_model_coarse_graining_manager(const std::string& application_name, const std::string& specific_help);

public:

  //! \cond INTERNAL_PUBLIC_METHODS
  //! Destruct the alpha-complex, the boundary, the medial-axis and the greedy selection engine.
  inline ~T_Space_filling_model_coarse_graining_manager(void);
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

  //! When several lists of particles are downloaded, construct the alpha-complex of the ith.
  inline void build_alpha_complex(unsigned i);

  //! When several lists of particles are downloaded, construct the ith boundary.
  inline void build_boundary(unsigned i);

  //! When several lists of particles are downloaded, construct the ith medial-axis.
  inline void build_medial_axis(unsigned i);

  //! When several lists of particles are downloaded, construct the ith inner cover.
  inline void make_inner_selection(unsigned i);

  //! When several lists of particles are downloaded, construct the ith outer cover.
  inline void build_outer_cover(unsigned i);

  //! When several lists of particles are downloaded, construct the ith interpolated cover.
  inline void build_interpolated_cover(unsigned i);
    
public:


  /** \brief Step 1: Loads the data (3D balls or particles) from the input file.
  
      \details Loading a text file does not call for any comment. On
      the other hand, loading a PDB file is accomplished by the <a
      HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see
      also \cite lcb-estbl-10 . Note that this library allows defining
      highly parameterized PDB parsers, more or less stringent on the
      PDB format.  In particular, it is possible to load all the
      atoms into C++ container(s), with selection mechanisms. This
      step is taken care of by the class
      SBL::Models::T_PDB_file_loader.      
  */
  inline void step_1_load_data_from_file(void);


  /** \brief Step 2: Builds one alpha-complex per input set of 3D balls.

      \details When using \ballcovorET, the \eql{\alpha}-complex of
      these balls is computed, as described in the CGAL
      documentation. When using the other versions, the class
      SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>
      is used instead, allowing to represent each particle with a
      vertex of the \eql{\alpha}-complex. The
      \refPackage{ParticleTraits} concept defines the base data
      structure for representing a particle.*/
  inline void step_2_build_alpha_complexes(void);

  /** \brief Step 3: Builds the boundary of each union of input 3D balls / particles.

      \details The boundary of the union of balls, which consists of
      spherical polygons bounded by circle arcs themselves bounded by
      points, is represented using the <a
      href="http://doc.cgal.org/latest/HalfedgeDS/index.html">Halfedge
      Data Structure</a> of the CGAL library: each spherical cap is
      represented by a face, each face being possibly bounded by one
      or more oriented edges called the halfedges. When two faces are
      adjacent, they share a common edge represented by two halfedges
      with opposite orientations.

      The package \refPackage{Union_of_balls_boundary_3} provides the
      class
      SBL::GT::T_Union_of_balls_boundary_3_data_structure<\TParam{WeightedAlphaComplex3},
      \TParam{bool IS_CCW}, \TParam{typename HalfedgeDSBase}> for
      representing this halfedge data structure. The first template
      parameter is the representation of the \eql{\alpha}-complex of
      the input data. The second parameter is a tag determining the
      orientation of all the half-edges around a face (by default, the
      face lies to the left of the bounding half-edges). Finally, the
      third parameter is the base class for the used halfedge data structure
      (a base minimal structure is given by default).

      In \refPackage{Space_filling_model_coarse_graining}, the boundary is used for two purposes:

      \li for computing the intersection points of the input 3D balls
      at the boundary of their union,

      \li for computing the volume of the union using the package
      \refPackage{Union_of_balls_volume_3}.
   */
  inline void step_3_build_boundaries(void);

  /** \brief Step 4: Builds the medial axis of each union of input 3D balls / particles.

      \details The medial-axis is computed by restricting the Voronoi
      diagram \eql{\dtvs} of the boundary points located within
      regular components of the \eql{\alpha}-shape \cite amenta2001pcu
      . This algorithm is implemented in the package
      \refPackage{Union_of_balls_medial_axis_3}. It defines two classes:

      \li the data structure itself,
      SBL::GT::T_Union_of_balls_medial_axis_3_data_structure\<
      \TParam{WeightedAlphaComplex3}, \TParam{NTBoundary},
      \TParam{HalfedgeDSBase}\>. The first template parameter is a
      representation of the \eql{\alpha}-complex of the input 3D
      balls. The second template parameter is the number type used for
      the representation of the intersection points atthe boundary of
      the union of balls. The last template parameter is a base
      halfedge data structure used for representing the medial-axis.

      \li the algorithm,
      SBL::GT::T_Union_of_balls_medial_axis_3_builder\<
      \TParam{UnionOfBallsMedialAxis3}\>, where the template parameter
      is a representation of the medial-axis.

      As mentionned in section \ref sec-ballcovor-algos-DTV ,
      computing the medial-axis requires the construction of the
      Delaunay triangulation of the intersection points on the
      boundary of the union. The difficulties faced for computing such
      a triangulation are handled in the package
      \refPackage{Delaunay_triangulation_spherical_traits_3}.
   */
  inline void step_4_build_medial_axes(void);


  /** \brief Step 5: Uses the greedy selection algorithm for selecting balls for the inner cover.

      \details There are two versions ofthe greedy selection algorithm
      defined in the package \refPackage{Greedy_selection}:

      \li SBL::CADS::T_Greedy_selection\< \TParam{Arrangement},
      \TParam{GetWeightOfArrangement},
      \TParam{GetOverlappingArrangement}\> : when constructed, the
      intersection graph is constructed. The intersection graph
      represents the overlap of the input arrangements. This is used
      as a filter for improving the speed of the
      selection. Furthermore, when one wants to enforce the number of
      connected components of the selection, this graph is used for
      selecting a minimal number of balls to add to the selection.

      \li SBL::CADS::T_Greedy_selection_incremental\<
      \TParam{Arrangement}, \TParam{GetWeightOfArrangement},
      \TParam{GetOverlappingArrangement}\> : the intersection graph is
      constructed during the selection, avoiding the preprocessing
      step. It is faster when a few amount of balls have to be
      selected. When one wants to enforce the number of connected
      components, balls are selected with the greedy selection until
      the number of connected components is obtained.

      In both cases, the first template parameter is a representation
      of an Arrangement (e.g a 3D ball). The second template parameter
      is a functor returning the weight of an arrangement or of the
      union of several arrangements (e.g the volume of the union of 3D
      balls). The last template parameter is a predicate checking that
      two arrangements are overlapping (e.g two 3D balls overlap iff
      they intersect).
   */
  inline void step_5_make_inner_selections(void);

  /** Step 6 (optional): Builds a sample of the input domain and uses the inner cover for constructing an outer cover.

      \details In this section, we present a strategy to compute the expansion radii
      of Eq. \ref eq-expansion-radius.

      Assume that \eql{\domainOB} has been sampled, and denote
      \eql{\domainOP} the corresponding point cloud.  We assume that
      for some \eql{\eps_M > 0}, the one-sided Hausdorff distance
      between the boundary and the samples satisfies
      \eql{\HDist{\domainOB}{\domainOP} \leq \eps_M}.  \comment{%%}
      Let \eql{C_p\subset \domainOP} be a point set initially
      consisting of the points from the sampled boundary not covered
      by \eql{\domainS}.  \comment{%%} Let \eql{C_B} be the set of
      balls to be expanded, initialized as the subset of balls from
      the selection contributing to \eql{\domainSB}.  \comment{%%} For
      a given ball \eql{B_i\in C_B}, we proceed in two stages. First,
      the point in \eql{C_p \cap \vorCellApo{B_i}} maximizing
      \eql{\delta_i(p)} is computed.  \comment{%%} To account for the
      discretization, the corresponding additive distance is increased
      by \eql{\eps_M}.  \comment{%%} Second, the ball \eql{B_i} is
      removed from \eql{C_B}, and all points in \eql{C_p\cap
      \vorCellApo{B_i}} are removed from \eql{C_p}. The process is
      iterated until exhaustion of \eql{C_p}.
      
      Note that the previous algorithm does not require computing
      \eql{\vorCellApo{B_i}}, since the assignment of a point to its
      Apollonius Voronoi cell only requires computing its additive
      distances to all balls in \eql{C_B}. 
   */
  inline void step_6_build_outer_covers(void);


  /** Step 7 (optional): Makes a linear interpolation in between the inner and the outer covers such that the volume of the input domain is preserved.

      \details todo
   */
  inline void step_7_build_interpolated_covers(void);
    
  //! Runs all the algorithms from step 1 to step 5, with optionnaly running steps 6 and 7.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
private:

  //! When several lists of particles are downloaded, print statistics on the ith alpha-complex.
  inline void print_geometric_model_statistics(unsigned i);

  //! When several lists of particles are downloaded, print statistics on the ith boundary.
  inline void print_boundary_statistics(unsigned i);

  //! When several lists of particles are downloaded, print statistics on the ith medial-axis.
  inline void print_medial_axis_statistics(unsigned i);

  //! When several lists of particles are downloaded, print statistics on the ith inner cover.
  inline void print_inner_selection_statistics
  (const typename SpaceFillingModelCoarseGrainingTraits::Union_of_balls_volume_3::FT_output& total_volume, unsigned i);

  //! When several lists of particles are downloaded, write into a VMD file the ith set of covers.
  inline void write_VMD_file(unsigned i, std::ostream& out)const;
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS
  //! Print statistics on the alpha-complex of the input 3D balls.
  inline void print_geometric_model_statistics(void);

  //! Print statistics on the boundary of the union of the input 3D balls.
  inline void print_boundary_statistics(void);

  //! Print statistics on the medial-axis of the union of the input 3D balls.
  inline void print_medial_axis_statistics(void);

  //! Print statistics on the inner cover of the input domain.
  inline void print_inner_selection_statistics(void);

  //! Write in a VMD file the inner (outer and interpolate if any) cover of the input domain.
  inline void write_VMD_file(void)const;

  //! Serialize in a XML file the inner (outer and interpolate if any) cover of the input domain.
  inline void write_xml_file(void)const;
  //!\endcond

  //! @}

};//end class T_Space_filling_model_coarse_graining_manager
  
//Implementation

//! Serialization of a ball with an inner, outer and interpolated radius.
template <class SpaceFillingModelCoarseGrainingTraits>
struct  T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
Cover_ball_serialized
{

  //! \name Attributes
  //! @{

private:

  //! x coordinate of the input 3D ball.
  double m_x;

  //! y coordinate of the input 3D ball.
  double m_y;

  //! z coordinate of the input 3D ball.
  double m_z;

  //! Inner radius of the input 3D ball.
  double m_inner;

  //! Outer radius of the input 3D ball.
  double m_outer;

  //! Interpolated radius of the input 3D ball.
  double m_interpolated;


  //! Tag checking that the input 3D ball has only an inner radius.
  bool   m_is_simple_ball;

  //! @}
  //! \name Constructors
  //! @{

public:
  
  //! Constructor initializing the coordinates, the inner, outer and interpolated radii.
  Cover_ball_serialized(double x, double y, double z, 
			double inner, double outer, double interpolated)
    : m_x(x), m_y(y), m_z(z),
      m_inner(inner),
      m_outer(outer),
      m_interpolated(interpolated),
      m_is_simple_ball(false)
  {
  }
  
  //! Constructor initializing the coordinates and the inner radius only.
  Cover_ball_serialized(double x, double y, double z, double inner)
    : m_x(x), m_y(y), m_z(z),
      m_inner(inner),
      m_is_simple_ball(true)
  {
  }

  //! @}
  //! \name Serialization
  //! @{

  friend class access;
      
  //! Serialize into an archive the ball with its possibly 3 radii.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const
  {
    ar << boost::serialization::make_nvp("simple_ball", this->m_is_simple_ball);
    ar << boost::serialization::make_nvp("x", this->m_x);
    ar << boost::serialization::make_nvp("y", this->m_y);
    ar << boost::serialization::make_nvp("z", this->m_z);
    ar << boost::serialization::make_nvp("inner_radius", this->m_inner);
    if(!this->m_is_simple_ball)
      {
	ar << boost::serialization::make_nvp("outer_radius", this->m_outer);
	ar << boost::serialization::make_nvp("interpolated_radius", this->m_interpolated);
      }
  }

  //! Load from an archive the ball with its possibly 3 radii. (Not implemented.)
  template<class Archive> inline void load(Archive& ar, const unsigned version)
  {
    assert(false);
  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end struct Cover_ball_serialized

  //! Serialization of three set of concentric balls representing the inner, outer and interpolated covers.
template <class SpaceFillingModelCoarseGrainingTraits>
struct  T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
Cover_serialized
{

  //! \name Attributes
  //! @{

private:

  //! List of serialized balls with their possibly three radii.
  std::list<Cover_ball_serialized> m_balls;

  //! @}
  //! \name Constructors
  //! @{

public:
  
  //! Constructor initializing the serialized balls with the inner, outer and interpolated covers.
  template <class SelectionContainer, class OuterContainer, class InterpolatedContainer>
  Cover_serialized(const SelectionContainer& selection,
		   const OuterContainer& outer,
		   const InterpolatedContainer& interpolated)
  {
    for(unsigned i = 0; i < selection.size(); i++)
      this->m_balls.push_back(Cover_ball_serialized
			      (CGAL::to_double(outer[i].center().x()),
			       CGAL::to_double(outer[i].center().y()),
			       CGAL::to_double(outer[i].center().z()),
			       CGAL::to_double(selection[i]->get_maximal_sphere().squared_radius()),
			       CGAL::to_double(outer[i].squared_radius()),
			       CGAL::to_double(interpolated[i].squared_radius())));
  }
  
  //! Constructor initializing the serialized balls with onyl the inner cover.
  template <class SelectionContainer>
  Cover_serialized(const SelectionContainer& selection)
  {
    for(unsigned i = 0; i < selection.size(); i++)
      this->m_balls.push_back(Cover_ball_serialized
			      (CGAL::to_double(selection[i]->get_maximal_sphere().center().x()),
			       CGAL::to_double(selection[i]->get_maximal_sphere().center().y()),
			       CGAL::to_double(selection[i]->get_maximal_sphere().center().z()),
			       CGAL::to_double(selection[i]->get_maximal_sphere().squared_radius())));
  }

  //! @}
  //! \name Serialization
  //! @{

public:

  friend class access;
      
  //! Serialize into an archive the list of serialized balls.
  template<class Archive> inline void save(Archive& ar, const unsigned version)const
  {
    ar << boost::serialization::make_nvp("balls", this->m_balls);
  }

  //! Load from an archive a list of serialized balls. (Not implemented.)
  template<class Archive> inline void load(Archive& ar, const unsigned version)
  {
    assert(false);
  }
            
  BOOST_SERIALIZATION_SPLIT_MEMBER();

  //! @}

};//end struct Cover_serialized

template <class SpaceFillingModelCoarseGrainingTraits>
T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
T_Space_filling_model_coarse_graining_manager(const std::string& application_name, const std::string& specific_help)
  : m_dapp(application_name),
    m_specific_help(specific_help),
    m_alpha_complex(),
    m_boundary(),
    m_medial_axis(),
    m_greedy_selection(),
    m_n_selection(-1),
    m_constrained_n_selection(-1),
    m_ratio(-1),
    m_s_ratio(-1),
    m_epsilon_sampling(-1)
{
}

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelCoarseGrainingTraits>
T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
~T_Space_filling_model_coarse_graining_manager(void)
{
  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    {
      delete this->m_alpha_complex[i];
      delete this->m_boundary[i];
      delete this->m_medial_axis[i];
      delete this->m_greedy_selection[i];
    }
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost::program_options::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost::program_options::options_description selection_desc("Inner Selection");
    selection_desc.add_options()
      ("n-selection,N",boost::program_options::value<int>(&this->m_n_selection),"Select balls for inner selection until the input number of balls are selected")
      ("selection-ratio,S",boost::program_options::value<double>(&this->m_s_ratio),"Select balls for inner selection until the input ratio of number of balls is reached")
      ("volume-ratio,V",boost::program_options::value<double>(&this->m_ratio),"Select balls for inner selection until the input ratio of volumes is reached")
      ("connected-component,c",boost::program_options::value<bool>(&this->m_cc_enforced)->default_value(false)->implicit_value(true),"Enforce the maximal number of connected components of the inner selection to be identical to the input domain")
      ("constraint-n-selection",boost::program_options::value<int>(&this->m_constrained_n_selection),"Select balls for inner selection until the input number of balls are selected for the constraints");

    boost::program_options::options_description outer_desc("Outer Cover");
    outer_desc.add_options()
      ("Outer-cover,O",boost::program_options::value<double>(&this->m_epsilon_sampling)->implicit_value(0.1),"Do the outer cover (implicitely set epsilon value for the sampling)");

    boost::program_options::options_description interpolated_desc("Interpolated Cover");
    interpolated_desc.add_options()
      ("epsilon-interpolated",boost::program_options::value<double>(&this->m_epsilon_interpolated)->default_value(0.00001),"Epsilon value for the dichotomic search of the interpolated cover");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(selection_desc).
      add(outer_desc).
      add(interpolated_desc);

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
    
    
    if (this->m_dapp.is_help())
      {
	std::cout << "Space_filling_model_coarse_graining is an application proposing various volume based geometric approximation" << std::endl
		  << "schemes to coarse grain molecular models defined by unions of balls." << std::endl
		  << this->m_specific_help << std::endl << std::endl;
	std::cout << "Copyright INRIA / Algorithms - Biology - Structure, 2009." << std::endl;
	// std::cout << "Version "<< VERSION << std::end << std::end <<;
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

    if(vm.count("n-selection") && this->m_n_selection == 0)
      {
	std::cerr << "You have to provide a strictly positive number of selected balls" << std::endl;
	exit(EXIT_FAILURE);
      }

    if(vm.count("constraint-n-selection") && this->m_constrained_n_selection == 0)
      {
	std::cerr << "You have to provide a strictly positive number of selected balls" << std::endl;
	exit(EXIT_FAILURE);
      }

    if(vm.count("volume-ratio") && (this->m_ratio <= 0 or this->m_ratio >= 1))
      {
	std::cerr << "You have to provide a ratio strictly in between 0 and 1" << std::endl;
	exit(EXIT_FAILURE);
      }

    if(vm.count("selection-ratio") && (this->m_s_ratio <= 0 or this->m_s_ratio >= 1))
      {
	std::cerr << "You have to provide a ratio strictly in between 0 and 1" << std::endl;
	exit(EXIT_FAILURE);
      }

    if(vm.count("n-selection") + vm.count("selection-ratio") + vm.count("volume-ratio") > 1)
      {
	std::cerr << "You have to choose only one strategy of selection (volume ratio, selection ratio, or number of balls)" << std::endl;
	exit(EXIT_FAILURE);
      }

    std::string prefix;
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
    if(this->m_n_selection > 0)
      {
	std::ostringstream n_oss;
	n_oss << this->m_n_selection;
	prefix += "_n-selection_" + n_oss.str() + "_";
      }
    if(this->m_constrained_n_selection > 0)
      {
	std::ostringstream n_oss;
	n_oss << this->m_constrained_n_selection;
	prefix += "_constrained-n-selection_" + n_oss.str() + "_";
      }
    if(this->m_ratio > 0)
      {
	std::ostringstream ratio_oss;
	ratio_oss << this->m_ratio;
	std::string ratio = ratio_oss.str();
	int i = ratio.find_first_of('.');
	if(i != std::string::npos)
	  ratio = ratio.replace(i, 1, "_dot_");
	prefix += "_volume-ratio_" + ratio + "_";
      }
    if(this->m_s_ratio > 0)
      {
	std::ostringstream ratio_oss;
	ratio_oss << this->m_s_ratio;
	std::string ratio = ratio_oss.str();
	int i = ratio.find_first_of('.');
	if(i != std::string::npos)
	  ratio = ratio.replace(i, 1, "_dot_");
	prefix += "_selection-ratio_" + ratio + "_";
      }
    if(this->m_cc_enforced)
      prefix += "_c_";
    if(this->m_epsilon_sampling > 0)
      {
	std::ostringstream eps_oss;
	eps_oss << this->m_epsilon_sampling;
	std::string eps = eps_oss.str();
	int i = eps.find_first_of('.');
	if(i != std::string::npos)
	  eps = eps.replace(i, 1, "_dot_");
	prefix += "_O_" + eps + "_";
      }
    if(this->m_epsilon_interpolated != 0.00001)
      {
	std::ostringstream eps_oss;
	eps_oss << this->m_epsilon_interpolated;
	std::string eps = eps_oss.str();
	int i = eps.find_first_of('.');
	if(i != std::string::npos)
	  eps = eps.replace(i, 1, "_dot_");
	prefix += "_epsilon-interpolated_" + eps + "_";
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
//! \endcond

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_1_load_data_from_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: " << this->m_dapp.get_step_name(1) << "..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build();
  if(!ok)
    {
      std::cerr << "Error: Problem while parsing the input file." <<std::endl;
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

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::build_alpha_complex(unsigned i)
{
  typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Triangulation T;
  typename SpaceFillingModelCoarseGrainingTraits::Triangulation_builder()(this->m_file_loader, i, T);
  this->m_alpha_complex.push_back(new typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex(T, this->m_alpha));
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_2_build_alpha_complexes(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: " << this->m_dapp.get_step_name(2) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->step_1_load_data_from_file();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->build_alpha_complex(i);

  if(this->m_dapp.verbose())
    this->print_geometric_model_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::build_boundary(unsigned i)
{
  this->m_boundary.push_back(new typename SpaceFillingModelCoarseGrainingTraits::Boundary(*this->m_alpha_complex[i]));
  typename SpaceFillingModelCoarseGrainingTraits::Boundary_builder builder;
  builder(*this->m_boundary[i]);

  this->m_medial_axis.push_back(new typename SpaceFillingModelCoarseGrainingTraits::Medial_axis(*this->m_boundary[i]));
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_3_build_boundaries(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: " << this->m_dapp.get_step_name(3) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_alpha_complex.empty())
    this->step_2_build_alpha_complexes();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->build_boundary(i);

  if(this->m_dapp.verbose())
    this->print_boundary_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::build_medial_axis(unsigned i)
{
  typename SpaceFillingModelCoarseGrainingTraits::Medial_axis_builder builder;
  builder(*this->m_medial_axis[i]);
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_4_build_medial_axes(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 4: " << this->m_dapp.get_step_name(4) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_medial_axis.empty())
    this->step_3_build_boundaries();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->build_medial_axis(i);

  if(this->m_dapp.verbose())
    this->print_medial_axis_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::make_inner_selection(unsigned i)
{
  this->m_greedy_selection.push_back
    (new typename SpaceFillingModelCoarseGrainingTraits::Greedy_selection(this->m_medial_axis[i]->vertices_begin(),
    						    this->m_medial_axis[i]->vertices_end()));
     
  typename SpaceFillingModelCoarseGrainingTraits::Union_of_balls_volume_3 get_volume(*this->m_boundary[i]);

  this->m_selection.push_back(std::vector<typename SpaceFillingModelCoarseGrainingTraits::Medial_axis::Vertex_handle>());

  if(i > 0 && this->m_constrained_n_selection > 0)
    for(unsigned j = 0; j < this->m_constrained_n_selection &&
	  (*this->m_greedy_selection[i]).number_of_remaining_arrangements() > 0; j++)
      {
	this->m_selection[i].push_back((*this->m_greedy_selection[i])());
	this->print_inner_selection_statistics(get_volume.volume(), i);
      }
  else if(this->m_n_selection > 0)
    for(unsigned j = 0; j < this->m_n_selection &&
	  (*this->m_greedy_selection[i]).number_of_remaining_arrangements() > 0; j++)
      {
	this->m_selection[i].push_back((*this->m_greedy_selection[i])());
	this->print_inner_selection_statistics(get_volume.volume(), i);
      }

  else if(this->m_ratio > 0)
    while(this->m_greedy_selection[i]->weight_of_selection() / get_volume.volume() < this->m_ratio)
	{
	  this->m_selection[i].push_back((*this->m_greedy_selection[i])());
	  this->print_inner_selection_statistics(get_volume.volume(), i);
	}

  else if(this->m_s_ratio > 0)
    while((double)this->m_greedy_selection[i]->size_of_selection() / 
	  (double)(this->m_file_loader.get_ith_data(i).size()) < this->m_s_ratio)
	{
	  this->m_selection[i].push_back((*this->m_greedy_selection[i])());
	  this->print_inner_selection_statistics(get_volume.volume(), i);
	}

  else 
    while((*this->m_greedy_selection[i]).number_of_remaining_arrangements() > 0)
      {
	this->m_selection[i].push_back((*this->m_greedy_selection[i])());
	this->print_inner_selection_statistics(get_volume.volume(), i);
      }

  if(this->m_cc_enforced)
    {
      boost::tuple<unsigned, unsigned, unsigned> 
	Betti = typename SpaceFillingModelCoarseGrainingTraits::Get_Betti_numbers()(*this->m_alpha_complex[i]);	
      while((*this->m_greedy_selection[i]).
	    number_of_connected_components_in_selection() > Betti.get<0>())
	{
	  (*this->m_greedy_selection[i]).decrease_number_of_connected_components
	    (std::back_inserter(this->m_selection[i]));
	  this->print_inner_selection_statistics(get_volume.volume(), i);
	}
    }

}


template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_5_make_inner_selections(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 5: " << this->m_dapp.get_step_name(5) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_medial_axis.empty())
    this->step_4_build_medial_axes();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->make_inner_selection(i);

  this->print_inner_selection_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::build_outer_cover(unsigned i)
{

  this->m_outer_cover.push_back(std::vector<typename SpaceFillingModelCoarseGrainingTraits::
				Input_kernel::Sphere_3>());

  typename SpaceFillingModelCoarseGrainingTraits::Sampler sampler;
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> input_spheres;
  for(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Finite_vertices_iterator
	it = this->m_alpha_complex[i]->finite_vertices_begin();
      it != this->m_alpha_complex[i]->finite_vertices_end(); it++)
    input_spheres.push_back(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Geom_traits::Sphere_3
			    (it->point().point(),
			     it->point().weight()));
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Point_3> sampling;
  sampler(*this->m_boundary[i], this->m_epsilon_sampling, std::back_inserter(sampling));

  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> inner_cover;
  for(unsigned j = 0; j < this->m_selection[i].size(); j++)
    inner_cover.push_back
      (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3
       (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Point_3(this->m_selection[i][j]->get_maximal_sphere().center().x(),
							this->m_selection[i][j]->get_maximal_sphere().center().y(),
							this->m_selection[i][j]->get_maximal_sphere().center().z()),
	this->m_selection[i][j]->get_maximal_sphere().squared_radius()));
  
  typename SpaceFillingModelCoarseGrainingTraits::Outer_cover builder;
  builder(inner_cover.begin(), inner_cover.end(), 
	  sampling.begin(), sampling.end(), 
	  std::back_inserter(this->m_outer_cover[i]));

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_6_build_outer_covers(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 6: " << this->m_dapp.get_step_name(6) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_selection.empty())
    this->step_5_make_inner_selections();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->build_outer_cover(i);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::build_interpolated_cover(unsigned i)
{
  this->m_interpolated_cover.push_back(std::vector<typename SpaceFillingModelCoarseGrainingTraits::
				       Input_kernel::Sphere_3>());

  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> inner_cover;
  for(unsigned j = 0; j < this->m_selection[i].size(); j++)
    inner_cover.push_back
      (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3
       (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Point_3(this->m_selection[i][j]->get_maximal_sphere().center().x(),
							this->m_selection[i][j]->get_maximal_sphere().center().y(),
							this->m_selection[i][j]->get_maximal_sphere().center().z()),
	this->m_selection[i][j]->get_maximal_sphere().squared_radius()));
  typename SpaceFillingModelCoarseGrainingTraits::Union_of_balls_volume_3 get_volume(*this->m_boundary[i]);
  typename SpaceFillingModelCoarseGrainingTraits::Interpolated_cover builder;
  builder(inner_cover.begin(), inner_cover.end(), 
	  this->m_outer_cover[i].begin(), this->m_outer_cover[i].end(),
	  CGAL::to_double(get_volume.volume()),
	  this->m_epsilon_interpolated,
	  std::back_inserter(this->m_interpolated_cover[i]));
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::step_7_build_interpolated_covers(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 7: " << this->m_dapp.get_step_name(7) << "..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_outer_cover.empty())
    this->step_6_build_outer_covers();

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->build_interpolated_cover(i);

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::print_geometric_model_statistics(unsigned i)
{
  this->m_dapp.log() << "Model " << this->m_file_loader.get_ith_name(i) << std::endl;

  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Vertex_handle> vertices;
  this->m_alpha_complex[i]->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Edge> edges;
  this->m_alpha_complex[i]->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Facet> facets;
  this->m_alpha_complex[i]->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex[i]->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::INTERIOR);
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Cell_handle> cells;
  this->m_alpha_complex[i]->get_alpha_shape_cells(std::back_inserter(cells), SpaceFillingModelCoarseGrainingTraits::Alpha_complex::INTERIOR);
  boost::tuple<unsigned, unsigned, unsigned> 
    Betti = typename SpaceFillingModelCoarseGrainingTraits::Get_Betti_numbers()(*this->m_alpha_complex[i]);

  this->m_dapp.log() << "-- number of finite simplices in the triangulation (from vertices to tetrahedra): "
  		    << this->m_alpha_complex[i]->number_of_vertices() << " "
  		    << this->m_alpha_complex[i]->number_of_finite_edges() << " "
  		    << this->m_alpha_complex[i]->number_of_finite_facets() << " "
  		    << this->m_alpha_complex[i]->number_of_finite_cells() << std::endl;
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

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::print_geometric_model_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the alpha-complex..."<< std::endl;

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->print_geometric_model_statistics(i);
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_boundary_statistics(unsigned i)
{
  this->m_dapp.log() << "Model " << this->m_file_loader.get_ith_name(i) << std::endl;

  this->m_dapp.log() << "-- number of vertices / edges / faces on boundary: "
  		     << this->m_boundary[i]->size_of_vertices() << " "
  		     << this->m_boundary[i]->size_of_halfedges()/2 << " "
  		     << this->m_boundary[i]->size_of_faces() << std::endl;
  this->m_dapp.log() << "-- number of finite simplices in the Delaunay triangulation (from vertices to tetrahedra): "
  		     << this->m_medial_axis[i]->get_Delaunay_triangulation().number_of_vertices() << " "
  		     << this->m_medial_axis[i]->get_Delaunay_triangulation().number_of_finite_edges() << " "
  		     << this->m_medial_axis[i]->get_Delaunay_triangulation().number_of_finite_facets() << " "
  		     << this->m_medial_axis[i]->get_Delaunay_triangulation().number_of_finite_cells() << std::endl;
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_boundary_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the boundary..."<< std::endl;

  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->print_boundary_statistics(i);
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_medial_axis_statistics(unsigned i)
{
  this->m_dapp.log() << "-- Model " << this->m_file_loader.get_ith_name(i) << std::endl;
  unsigned nb_Voronoi_vertices = 0;
  unsigned nb_singular_alpha_vertices = 0;
  unsigned nb_regular_alpha_vertices = 0;
  for(typename SpaceFillingModelCoarseGrainingTraits::Medial_axis::Vertex_iterator
  	it = this->m_medial_axis[i]->vertices_begin(); it != this->m_medial_axis[i]->vertices_end(); it++)
    if(it->is_Voronoi_center())
      nb_Voronoi_vertices++;
    else if(it->is_singular())
      nb_singular_alpha_vertices++;
    else 
      nb_regular_alpha_vertices++;

  this->m_dapp.log() << "-- number of vertices on medial axis: " << std::endl;
  this->m_dapp.log() << "-- -- Voronoi vertices: " << nb_Voronoi_vertices << std::endl;
  this->m_dapp.log() << "-- -- singular alpha-complex vertices: " << nb_singular_alpha_vertices << std::endl;
  this->m_dapp.log() << "-- -- regular alpha-complex vertices: " << nb_regular_alpha_vertices << std::endl;
  this->m_dapp.log() << "-- -- Total: " << this->m_medial_axis[i]->size_of_vertices() << std::endl;

  unsigned nb_singular_edges = 0;
  unsigned nb_regular_edges = 0;
  unsigned nb_alpha_complex_edges = 0;
  unsigned nb_crossing_edges = 0;
  for(typename SpaceFillingModelCoarseGrainingTraits::Medial_axis::Halfedge_iterator
  	it = this->m_medial_axis[i]->halfedges_begin(); it != this->m_medial_axis[i]->halfedges_end(); it++)
    if(it->is_singular())
      nb_singular_edges++;
    else if(it->is_crossing_edge())
      nb_crossing_edges++;
    else  if(it->is_alpha_complex_edge())
      nb_alpha_complex_edges++;
    else
      nb_regular_edges++;

  this->m_dapp.log() << "-- number of edges on medial axis: " << std::endl;
  this->m_dapp.log() << "-- -- singular edges: " << nb_singular_edges/2 << std::endl;
  this->m_dapp.log() << "-- -- alpha-complex edges: " << nb_alpha_complex_edges/2 << std::endl;
  this->m_dapp.log() << "-- -- crossing edges: " << nb_crossing_edges/2 << std::endl;
  this->m_dapp.log() << "-- -- Voronoi edges: " << nb_regular_edges/2 << std::endl;
  this->m_dapp.log() << "-- -- Total: " << this->m_medial_axis[i]->size_of_halfedges()/2 << std::endl;

  unsigned nb_singular_faces = 0;
  unsigned nb_full_faces = 0;
  unsigned nb_clipped_faces = 0;
  unsigned nb_other_faces = 0;
  for(typename SpaceFillingModelCoarseGrainingTraits::Medial_axis::Face_iterator
  	it = this->m_medial_axis[i]->faces_begin(); it != this->m_medial_axis[i]->faces_end(); it++)
    if(it->is_singular())
      nb_singular_faces++;
    else if(it->is_full_Voronoi_facet())
      nb_full_faces++;
    else  if(it->is_clipped_Voronoi_facet())
      nb_clipped_faces++;
    else
      nb_other_faces++;

  this->m_dapp.log() << "-- number of faces on medial axis: " << std::endl;
  this->m_dapp.log() << "-- -- singular faces: " << nb_singular_faces << std::endl;
  this->m_dapp.log() << "-- -- full Voronoi facets: " << nb_full_faces << std::endl;
  this->m_dapp.log() << "-- -- clipped Voronoi facets: " << nb_clipped_faces << std::endl;
  this->m_dapp.log() << "-- -- Total: " << this->m_medial_axis[i]->size_of_faces() << std::endl;

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_medial_axis_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the medial-axis..."<< std::endl;
  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->print_medial_axis_statistics(i);

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_inner_selection_statistics
(const typename SpaceFillingModelCoarseGrainingTraits::Union_of_balls_volume_3::FT_output& total_volume, unsigned i)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "-- Model " << this->m_file_loader.get_ith_name(i) 
			 << " particles, arrangements, selection ratio, volume ratio, ccs: " 
			 << this->m_file_loader.get_ith_data(i).size()
			 << ", " << this->m_greedy_selection[i]->size_of_selection()
			 << "/" << (this->m_greedy_selection[i]->size_of_selection() +
				    this->m_greedy_selection[i]->number_of_remaining_arrangements())
			 << ", " << 
	(double)this->m_greedy_selection[i]->size_of_selection() / 
	(double)this->m_file_loader.get_ith_data(i).size() 
			 <<  ", " << (CGAL::to_double(this->m_greedy_selection[i]->weight_of_selection()) /
				      CGAL::to_double(total_volume))
			 << ", " << this->m_greedy_selection[i]->number_of_connected_components_in_selection() 
			 << std::endl;
    }
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
print_inner_selection_statistics(void)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Computing statistics on the inner selection..."<< std::endl;
      unsigned n = 0;
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	n += this->m_greedy_selection[i]->size_of_selection();
      this->m_dapp.log() << "-- Total size of selection: "  << n << std::endl;
    }
  else
    {
      unsigned n = 0;
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	n += this->m_greedy_selection[i]->size_of_selection();
      this->m_dapp.log() << "Size of selection: "  << n << std::endl;
    }
}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
write_VMD_file(unsigned i, std::ostream& out)const
{
  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> input_spheres;
  for(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Finite_vertices_iterator
	it = this->m_alpha_complex[i]->finite_vertices_begin();
      it != this->m_alpha_complex[i]->finite_vertices_end(); it++)
    input_spheres.push_back(typename SpaceFillingModelCoarseGrainingTraits::Alpha_complex::Geom_traits::Sphere_3
			    (it->point().point(),
			     it->point().weight()));
  Space_filling_model_coarse_graining_writer_vmd::dump_input_balls(input_spheres.begin(),
					 input_spheres.end(),
					 out, i);

  std::vector<typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3> inner_cover;
  for(unsigned j = 0; j < this->m_selection[i].size(); j++)
    inner_cover.push_back
      (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Sphere_3
       (typename SpaceFillingModelCoarseGrainingTraits::Input_kernel::Point_3(this->m_selection[i][j]->get_maximal_sphere().center().x(),
									      this->m_selection[i][j]->get_maximal_sphere().center().y(),
									      this->m_selection[i][j]->get_maximal_sphere().center().z()),
	this->m_selection[i][j]->get_maximal_sphere().squared_radius()));
  Space_filling_model_coarse_graining_writer_vmd::dump_simplif_balls(inner_cover.begin(),
					   inner_cover.end(),
					   out, i);

  if(this->m_epsilon_sampling > 0)
    {
      Space_filling_model_coarse_graining_writer_vmd::dump_outer_cover(this->m_outer_cover[i].begin(),
					     this->m_outer_cover[i].end(),
					     out, i);
      
      Space_filling_model_coarse_graining_writer_vmd::dump_dichotomic_cover(this->m_interpolated_cover[i].begin(), 
						  this->m_interpolated_cover[i].end(),
					      out, i);
    }
     
  Space_filling_model_coarse_graining_writer_vmd::dump_medial_axis(*this->m_medial_axis[i], out, i);

}

template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
write_VMD_file(void)const
{
  std::string f_name = this->m_dapp.get_output_prefix() + "_covers.vmd";
  std::ofstream out(f_name.c_str());

  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_input_balls(out);
  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_simplif_balls(out);
  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_outer_cover(out);
  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_dichotomic_cover(out);
  for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
    this->write_VMD_file(i, out);

  out.close();
}
template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::
write_xml_file(void)const
{
  std::string f_name = this->m_dapp.get_output_prefix() + "_covers.xml";
  std::ofstream xml_out(f_name.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);

  if(this->m_epsilon_sampling > 0)
    {
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	{
	  Cover_serialized cs(this->m_selection[i], this->m_outer_cover[i], this->m_interpolated_cover[i]);
	  *xml <<  boost::serialization::make_nvp(this->m_file_loader.get_ith_name(i).c_str(), cs);
	}
    }
  else
    {
      for(unsigned i = 0; i < this->m_file_loader.get_number_of_systems(); i++)
	{
	  Cover_serialized cs(this->m_selection[i]);
	  *xml <<  boost::serialization::make_nvp(this->m_file_loader.get_ith_name(i).c_str(), cs);
	}
    }

  delete xml;
  xml_out.close();
}
//! \endcond

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelCoarseGrainingTraits>
void T_Space_filling_model_coarse_graining_manager<SpaceFillingModelCoarseGrainingTraits>::run_application(void)
{
  this->m_dapp.add_step_name("Loading the input data");
  this->m_dapp.add_step_name("Building the alpha-complex");
  this->m_dapp.add_step_name("Building the boundary");
  this->m_dapp.add_step_name("Building the medial-axis");
  this->m_dapp.add_step_name("Making the inner selection");
  if(this->m_epsilon_sampling > 0)
    {
      this->m_dapp.add_step_name("Building the outer cover");
      this->m_dapp.add_step_name("Building the interpolated cover");
    }

  this->step_1_load_data_from_file();
  this->step_2_build_alpha_complexes();
  this->step_3_build_boundaries();
  this->step_4_build_medial_axes();
  this->step_5_make_inner_selections();
  if(this->m_epsilon_sampling > 0)
    {
      this->step_6_build_outer_covers();
      this->step_7_build_interpolated_covers();
    }

  this->write_VMD_file();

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

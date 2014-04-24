#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_MANAGER_HPP_

/**
   \file Space_filling_model_surface_volume_manager.hpp

   \brief Manager for running surface area and volume computation over a family of input 3D balls / particles.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

//List of classes
template <class SpaceFillingModelSurfaceVolumeTraits> class T_Space_filling_model_surface_volume_manager;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_manager,
   Manager for running surface area and volume computation over a family of input 3D balls / particles.,

   \details The class is designed such that all the defined operations
   are independent from the input format (3D balls or particles)\,
   allowing to compute the surface area and the volume of the boundary
   of the union of input 3D balls loaded from a txt file\, or of a
   molecular structure defined in a PDB file.

   \tparam SpaceFillingModelSurfaceVolumeTraits Traits class defining
   the main data structures and algorithms used in the application (see T_Space_filling_model_surface_volume_traits).

   }
*/
template <class SpaceFillingModelSurfaceVolumeTraits>
class T_Space_filling_model_surface_volume_manager
{

  //Types

public:

  typedef T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits> Self;

private:

  //! Output serialization for the restrictions' volume when using the most accurate calculation.
  typedef T_Space_filling_model_surface_volume_restriction_output_serialization
  <SpaceFillingModelSurfaceVolumeTraits,
   typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact>   Space_filling_model_surface_volume_restriction_output_serialization_exact;

  //! Output serialization for the restrictions' volume when using the fastest calculation.
  typedef T_Space_filling_model_surface_volume_restriction_output_serialization
  <SpaceFillingModelSurfaceVolumeTraits,
   typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact> Space_filling_model_surface_volume_restriction_output_serialization_inexact;

  //! Output serialization for the cavities' volume when using the most accurate calculation.
  typedef T_Space_filling_model_surface_volume_cavity_output_serialization
  <SpaceFillingModelSurfaceVolumeTraits,
   typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact>      Space_filling_model_surface_volume_cavity_output_serialization_exact;

  //! Output serialization for the cavities' volume when using the fastest calculation.
  typedef T_Space_filling_model_surface_volume_cavity_output_serialization
  <SpaceFillingModelSurfaceVolumeTraits,
   typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact>    Space_filling_model_surface_volume_cavity_output_serialization_inexact;

  //! \name Attributes
  //! @{

private:

  //! Base application providing the base options.
  SBL::Models::Default_application                                                  m_dapp;

  //! Helper specific to a specific version of the application.
  std::string                                                                       m_specific_help;
  
  //! Alpha value of the alpha-complex.
  double                                                                            m_alpha;

  //! Tag checking that the mode is set to the most exact calculation.
  bool                                                                              m_is_exact_mode;

  //! Number of digits for the output volumes.
  unsigned                                                                          m_digits;

  //! Tag checking that the output volumes are intervals.
  bool                                                                              m_is_interval;

  //! Load from a file the atoms of a molecule or the listed spheres.
  typename SpaceFillingModelSurfaceVolumeTraits::File_loader                        m_file_loader;

  //! Alpha-complex of the input set of spheres/atoms.
  typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex*                     m_alpha_complex;

  //! Most exact computation of the volumes and surface areas.
  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact*  m_volume_exact;

  //! Fastest computation of the volumes and surface areas.
  typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact*m_volume_inexact;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  //! Constructs the manager from the application name, and the specific helper to use.
  inline T_Space_filling_model_surface_volume_manager(const std::string& application_name,
						      const std::string& specific_help);

  //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex and the volume functors.
  inline ~T_Space_filling_model_surface_volume_manager(void);
  //! \endcond

  //! @}
  //! \name Parser
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS \brief Reads the command line and store the options
  inline void parse_command_line(int argc, char *argv[]);
  //! \endcond

  //! @}
  //! \name Processes
  //! @{
    
public:

  //! Step 1: Loads the data (3D balls or particles) from the input file.
  inline void load_data_from_file(void);

  //! Step 2: Builds the alpha-complex of the input data.
  inline void construct_geometric_model(void);

  //! Step 3: Computes the volumes and surface areas from the alpha-complex.
  inline void construct_volumes(void);
    
  //! Runs all the algorithms from Step 1 to Step 3.
  inline void run_application(void); 

  //! @}
  //! \name Output
  //! @{
    
public:

  //! \cond INTERNAL_PUBLIC_METHODS 
  //! Print statistics on the alpha-complex
  inline void print_geometric_model_statistics(void);

  //! Print statistics on the volumes when the output type is an interval.
  template <class UnionOfBallsVolume3>
  inline void print_volumes_statistics_interval(UnionOfBallsVolume3& volume);

  //! Print statistics on the volumes when the output type is a double.
  template <class UnionOfBallsVolume3>
  inline void print_volumes_statistics_double(UnionOfBallsVolume3& volume);

  //! Write into a xml archive the volumes and surface areas.
  template <class UnionOfBallsVolume3, class RestrictionOutput, class CavityOutput>
  inline void write_xml_file(UnionOfBallsVolume3& volume)const;
  //! \endcond

  //! @}

};//end class T_Space_filling_model_surface_volume_manager
  
//Implementation

template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
T_Space_filling_model_surface_volume_manager(const std::string& application_name,
					     const std::string& specific_help)
  :m_dapp(application_name),
   m_specific_help(specific_help),
   m_alpha_complex(NULL),
   m_volume_exact(NULL),
   m_volume_inexact(NULL)
{
}
  
//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelSurfaceVolumeTraits>
T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
  ~T_Space_filling_model_surface_volume_manager(void)
{
  if(this->m_volume_exact != NULL) delete this->m_volume_exact;
  if(this->m_volume_inexact != NULL) delete this->m_volume_inexact;
  if(this->m_alpha_complex != NULL) delete this->m_alpha_complex;
}
//! \endcond

//! \cond INTERNAL_PUBLIC_METHODS
template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
parse_command_line(int argc, char *argv[])
{
  try{
    boost::program_options::options_description& description = this->m_dapp.get_options_description();

    boost::program_options::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost::program_options::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost::program_options::options_description volume_desc("Volumes");
    volume_desc.add_options()
      ("Exact,E",boost::program_options::value<bool>(&this->m_is_exact_mode)->default_value(false)->implicit_value(true),"Switch to a more exact but slower computation.")
      ("Digits,D",boost::program_options::value<unsigned>(&this->m_digits)->default_value(10),"Number of digits used for the output.")
      ("Intervals,I",boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true),"Results are printed with interval format instead of double.");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(volume_desc);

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
	std::cout << "Space_filling_model_surface_volume is an application providing numerically certified estimates" << std::endl
		  << "of the surface area and of the volume of a model defined by" << std::endl
		  << "a collection of balls, e.g. a van der Waals or solvent accessible model." << std::endl 
		  << this->m_specific_help << std::endl << std::endl;
	std::cout << "Copyright Inria / Algorithms - Biology - Structure, 2014." << std::endl;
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

    std::string prefix;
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

template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::load_data_from_file(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 1: Loading and parsing the input file..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build();
  if(!ok)
    {
      std::cerr << "Error: Problem while parsing the input file." <<std::endl;
      exit (EXIT_FAILURE);
    }

  if(this->m_dapp.verbose())
    {
      this->m_file_loader.statistics(this->m_dapp.log(), this->m_dapp.verbose());
      this->m_dapp.log() << std::endl;  
    }

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::construct_geometric_model(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 2: Constructing the geometric model of molecular structures..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->load_data_from_file();

  typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Triangulation T;
  typename SpaceFillingModelSurfaceVolumeTraits::Triangulation_builder()(this->m_file_loader, T);
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex(T, this->m_alpha);

  this->print_geometric_model_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::construct_volumes(void)
{
  if(this->m_dapp.verbose())
    this->m_dapp.log() << std::endl << "Step 3: Construct the volumes of restrictions..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_alpha_complex == NULL)
    this->construct_geometric_model();

  if(this->m_is_exact_mode)
    {
      if(this->m_volume_exact != NULL)
	delete this->m_volume_exact;
      this->m_volume_exact = 
	new typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact(*this->m_alpha_complex);

      if(this->m_is_interval)
	this->print_volumes_statistics_interval(*this->m_volume_exact);
      else
	this->print_volumes_statistics_double(*this->m_volume_exact);
    }
  else
    {
      if(this->m_volume_inexact != NULL)
	delete this->m_volume_inexact;
      this->m_volume_inexact = 
	new typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact(*this->m_alpha_complex);

      if(this->m_is_interval)
	this->print_volumes_statistics_interval(*this->m_volume_inexact);
      else
	this->print_volumes_statistics_double(*this->m_volume_inexact);
    }


  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

//! \cond INTERNAL_PUBLIC_METHODS 
template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
print_geometric_model_statistics(void)
{ 
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << "Computing statistics on the alpha-complex..."<< std::endl;
      std::vector<typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Vertex_handle> vertices;
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::INTERIOR);
      std::vector<typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Edge> edges;
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::INTERIOR);
      std::vector<typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Facet> facets;
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::INTERIOR);
      std::vector<typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Cell_handle> cells;
      this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::INTERIOR);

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

      boost::tuple<unsigned, unsigned, unsigned> 
	Betti = typename SpaceFillingModelSurfaceVolumeTraits::Get_Betti_numbers()(*this->m_alpha_complex);
      this->m_dapp.log() << "-- Betti numbers (0, 1, 2): "
			 << Betti.get<0>() << " "
			 << Betti.get<1>() << " "
			 << Betti.get<2>() << std::endl;
      this->m_dapp.log() << "-- Euler characteristic: " << ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>()) << std::endl;
    }

}

template <class SpaceFillingModelSurfaceVolumeTraits>
template <class UnionOfBallsVolume3>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
print_volumes_statistics_interval(UnionOfBallsVolume3& volume)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::setprecision(this->m_digits) << "Computing statistics on the volumes..." << std::endl;
  
      unsigned n = 0;
      for(unsigned i = 0; i < volume.get_number_of_finite_vertices(); i++)
	if(volume.is_buried(i))
	  n++;
      this->m_dapp.log() << "Number of represented particles (total / buried / exposed): "
			 << volume.get_number_of_finite_vertices() << " " 
			 << n << " " 
			 << (volume.get_number_of_finite_vertices() - n) << std::endl;

      this->m_dapp.log() << "Total volume: " << volume.volume() << std::endl;
      this->m_dapp.log() << "Total surface area: " << volume.area() << std::endl;

      typename UnionOfBallsVolume3::FT_output area = 0;
      for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
	area += volume.get_area_of_cavity(i);
      this->m_dapp.log() << "Total cavity surface area: " << area << std::endl;
    }
  else
    {
      this->m_dapp.log() << "Volume: " << volume.volume() << std::endl;
      this->m_dapp.log() << "Surface Area: " << volume.area() << std::endl;
    }
    
}

template <class SpaceFillingModelSurfaceVolumeTraits>
template <class UnionOfBallsVolume3>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
print_volumes_statistics_double(UnionOfBallsVolume3& volume)
{
  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::setprecision(this->m_digits) << "Computing statistics on the volumes..."<< std::endl;

      unsigned n = 0;
      for(unsigned i = 0; i < volume.get_number_of_finite_vertices(); i++)
	if(volume.is_buried(i))
	  n++;
      this->m_dapp.log() << "Number of represented particles (total / buried / exposed): "
			 << volume.get_number_of_finite_vertices() << " " 
			 << n << " " 
			 << (volume.get_number_of_finite_vertices() - n) << std::endl;
  
      this->m_dapp.log() << "Total volume: " << CGAL::to_double(volume.volume()) << std::endl;
      this->m_dapp.log() << "Total surface area: " << CGAL::to_double(volume.area()) << std::endl;

      typename UnionOfBallsVolume3::FT_output area = 0;
      for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
	area += volume.get_area_of_cavity(i);
      this->m_dapp.log() << "Total cavity surface area: " << CGAL::to_double(area) << std::endl;
    }
  else
    {
      this->m_dapp.log() << "Volume: " << CGAL::to_double(volume.volume()) << std::endl;
      this->m_dapp.log() << "Surface Area: " << CGAL::to_double(volume.area()) << std::endl;
    }

}

template <class SpaceFillingModelSurfaceVolumeTraits>
template <class UnionOfBallsVolume3, class RestrictionOutput, class CavityOutput>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::
write_xml_file(UnionOfBallsVolume3& volume)const
{
  std::string f_name = this->m_dapp.get_output_prefix() + "_volumes.xml";
  std::ofstream xml_out(f_name.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);

  unsigned nb = 0;
  unsigned ne = 0;
  for(unsigned i = 0; i < volume.get_number_of_finite_vertices(); i++)
    if(volume.is_buried(i))
      nb++;
    else
      ne++;
  unsigned n = nb + ne;
  *xml <<  boost::serialization::make_nvp("total_particles", n);
  *xml <<  boost::serialization::make_nvp("buried_particles", nb);
  *xml <<  boost::serialization::make_nvp("exposed_particles", ne);
  
  if(this->m_is_interval)
    {
      double inf = volume.volume().inf();
      double sup = volume.volume().sup();
      *xml <<  boost::serialization::make_nvp("total_volume_inf", inf);
      *xml <<  boost::serialization::make_nvp("total_volume_sup", sup);
      inf = volume.area().inf();
      sup = volume.area().sup();
      *xml <<  boost::serialization::make_nvp("total_area_inf", inf);
      *xml <<  boost::serialization::make_nvp("total_area_sup", sup);
    }
  else
    {
      double d = CGAL::to_double(volume.volume());
      *xml <<  boost::serialization::make_nvp("total_volume", d);
      d = CGAL::to_double(volume.area());
      *xml <<  boost::serialization::make_nvp("total_area", d);
    }

  std::list<RestrictionOutput> restrictions;
  for(typename SpaceFillingModelSurfaceVolumeTraits::Alpha_complex::Finite_vertices_iterator 
	it = volume.get_alpha_complex().finite_vertices_begin(); 
      it != volume.get_alpha_complex().finite_vertices_end(); it++)
    restrictions.push_back(RestrictionOutput(&volume, it, this->m_is_interval, this->m_digits));

  *xml << boost::serialization::make_nvp("restrictions", restrictions);

  std::list<CavityOutput> cavities;
   typename UnionOfBallsVolume3::FT_output area = 0;
  for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
    {
      cavities.push_back(CavityOutput(&volume, i, this->m_is_interval, this->m_digits));
      area += volume.get_area_of_cavity(i);
    }
  if(this->m_is_interval)
    {
      double inf = area.inf();
      double sup = area.sup();
      *xml <<  boost::serialization::make_nvp("total_cavity_area_inf", inf);
      *xml <<  boost::serialization::make_nvp("total_cavity_area_sup", sup);
    }
  else
    {
      double d = CGAL::to_double(area);
      *xml <<  boost::serialization::make_nvp("total_cavity_volume", d);
    }

  *xml << boost::serialization::make_nvp("cavities", cavities);
  
  delete xml;
  xml_out.close();
}
//! \endcond

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class SpaceFillingModelSurfaceVolumeTraits>
void T_Space_filling_model_surface_volume_manager<SpaceFillingModelSurfaceVolumeTraits>::run_application(void)
{
  this->load_data_from_file();

  this->construct_geometric_model();

  this->construct_volumes();

  if(this->m_is_exact_mode)
    this->template write_xml_file<typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_exact,
				  Space_filling_model_surface_volume_restriction_output_serialization_exact, Space_filling_model_surface_volume_cavity_output_serialization_exact>(*this->m_volume_exact);
  else
    this->template write_xml_file<typename SpaceFillingModelSurfaceVolumeTraits::Union_of_balls_volume_3_SK_inexact,
				  Space_filling_model_surface_volume_restriction_output_serialization_inexact, Space_filling_model_surface_volume_cavity_output_serialization_inexact>(*this->m_volume_inexact);

  if(this->m_dapp.verbose())
    {
      this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
      this->m_dapp.log() << "-- loading the input file: " <<  this->m_dapp.get_time(0) << std::endl;
      this->m_dapp.log() << "-- constructing the alpha-complex: " <<  this->m_dapp.get_time(1) << std::endl;
      this->m_dapp.log() << "-- constructing volumes: " <<  this->m_dapp.get_time(2) << std::endl;
      this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
      this->m_dapp.log() << "Application terminated."<< std::endl;
    }

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

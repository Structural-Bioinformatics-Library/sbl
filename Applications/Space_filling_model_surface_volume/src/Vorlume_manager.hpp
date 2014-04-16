#ifndef _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_
#define _CONFORMATIONAL_CLUSTERING_MANAGER_HPP_

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODELS_DEFAULT_APPLICATION_HPP_
#include <SBL/Models/Default_application.hpp>
#endif

#ifndef _CONFORMATIONAL_CLUSTERING_OUTPUT_SERIALIZATION_HPP_
#include "Conformational_clustering_output_serialization.hpp"
#endif


//todo: cavity volumes and areas

namespace boost_po = boost::program_options;

//List of classes
template <class ConformationalClusteringTraits> class T_Conformational_clustering_manager;

  /**
     \addPackageComponent{Space_filling_model_surface_volume,
     
     \class T_Conformational_clustering_manager
     
     \brief Generic manager for Conformational_clustering.

     \tparam ConformationalClusteringTraits Traits class defining the types used in Conformational_clustering.
     }     
  */
template <class ConformationalClusteringTraits>
class T_Conformational_clustering_manager
{

public:

  typedef T_Conformational_clustering_manager<ConformationalClusteringTraits> Self;

  typedef T_Conformational_clustering_restriction_output_serialization<ConformationalClusteringTraits,
			       typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_exact>   Conformational_clustering_restriction_output_serialization_exact;

  typedef T_Conformational_clustering_restriction_output_serialization<ConformationalClusteringTraits,
			       typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_inexact> Conformational_clustering_restriction_output_serialization_inexact;

  typedef T_Conformational_clustering_cavity_output_serialization<ConformationalClusteringTraits,
			  typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_exact>      Conformational_clustering_cavity_output_serialization_exact;

  typedef T_Conformational_clustering_cavity_output_serialization<ConformationalClusteringTraits,
			  typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_inexact>    Conformational_clustering_cavity_output_serialization_inexact;

  //! \name Attributes
  //! @{

private:

  //! \brief

  //default options

  SBL::Models::Default_application                    m_dapp;

  //Particles  

  typename ConformationalClusteringTraits::File_loader                 m_file_loader;

  //Geometric Model
  
  double                                              m_alpha;

  typename ConformationalClusteringTraits::Alpha_complex*              m_alpha_complex;

  //Volume
  bool                                                      m_is_exact_mode;

  typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_exact*  m_volume_exact;

  typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_inexact*m_volume_inexact;

  //Output

  unsigned                                            m_digits;

  bool                                                m_is_interval;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  inline T_Conformational_clustering_manager(const std::string& application_name)
    :m_dapp(application_name),
     m_alpha_complex(NULL),
     m_volume_exact(NULL),
     m_volume_inexact(NULL)
  {
  }

public:

  inline ~T_Conformational_clustering_manager(void)
  {
    if(this->m_volume_exact != NULL) delete this->m_volume_exact;
    if(this->m_volume_inexact != NULL) delete this->m_volume_inexact;
    if(this->m_alpha_complex != NULL) delete this->m_alpha_complex;
  }

  //! @}
  //! \name Input
  //! @{
    
public:

  inline void parse_command_line(int argc, char *argv[]);

  //! @}
  //! \name Processes
  //! @{
    
public:

  inline void load_data_from_file(void);

  inline void construct_geometric_model(void);

  inline void construct_volumes(void);
    
  inline void run_application(void); 

  //! @}
  //! \name Statistics
  //! @{
    
public:
    
  inline void print_systems_labels_hierarchy_statistics(void);

  inline void print_particles_statistics(void);

  inline void print_geometric_model_statistics(void);

  template <class GetVolume>
  inline void print_volumes_statistics_interval(GetVolume& get_volume);

  template <class GetVolume>
  inline void print_volumes_statistics_double(GetVolume& get_volume);

  template <class GetVolume, class RestrictionOutput, class CavityOutput>
  inline void write_xml_file(GetVolume& get_volume)const;

  //! @}

};
  
//Implementation

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost_po::options_description& description = this->m_dapp.get_options_description();

    boost_po::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost_po::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost_po::options_description volume_desc("Volumes");
    volume_desc.add_options()
      ("Exact,E",boost_po::value<bool>(&this->m_is_exact_mode)->default_value(false)->default_value(true),"Switch to a more exact but slower computation.")
      ("Digits,D",boost_po::value<unsigned>(&this->m_digits)->default_value(10),"Number of digits used for the output.")
      ("Intervals,I",boost_po::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true),"Results are printed with interval format instead of double.");

    description.
      add(this->m_file_loader.get_options_description()).
      add(model_desc).
      add(volume_desc);

    boost_po::variables_map vm;        
        
    boost_po::command_line_parser parser(argc,argv);
    parser.allow_unregistered().options(description);
    boost_po::parsed_options parsed=parser.run();
    boost_po::store(parsed, vm);
    boost_po::notify(vm); // recognized options
    std::vector<std::string> unknown_options=boost_po::collect_unrecognized(parsed.options, boost_po::include_positional);
    if (! unknown_options.empty() ){
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
    
    if (this->m_dapp.is_help())
      {
	std::cout << "Conformational_clustering is an application providing numerically certified estimates" << std::endl
		  << "of the surface area and of the volume of a model defined by" << std::endl
		  << "a collection of balls, e.g. a van der Waals or solvent accessible model." << std::endl << std::endl;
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
    
    this->m_dapp.log() << "Running: ";
    for(unsigned i = 0; i < argc; i++)
      this->m_dapp.log() << " " << argv[i];
    this->m_dapp.log() << std::endl << std::endl;    

  }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::load_data_from_file(void)
{
  this->m_dapp.log() << std::endl << "Step 1: Loading and parsing the input file..."<< std::endl;
  this->m_dapp.start_timer();

  bool ok = this->m_file_loader.build();
  if(!ok)
    {
      std::cerr << "Error: Problem while parsing the input file." <<std::endl;
      exit (EXIT_FAILURE);
    }

  this->print_particles_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::construct_geometric_model(void)
{
  this->m_dapp.log() << std::endl << "Step 2: Constructing the geometric model of molecular structures..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->load_data_from_file();

  typename ConformationalClusteringTraits::Triangulation T;
  typename ConformationalClusteringTraits::Construct_triangulation()(this->m_file_loader, T);
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new typename ConformationalClusteringTraits::Alpha_complex(T, this->m_alpha);

  this->print_geometric_model_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::construct_volumes(void)
{
  this->m_dapp.log() << std::endl << "Step 3: Construct the volumes of restrictions..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_alpha_complex == NULL)
    this->construct_geometric_model();

  if(this->m_is_exact_mode)
    {
      if(this->m_volume_exact != NULL)
	delete this->m_volume_exact;
      this->m_volume_exact = 
	new typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_exact(*this->m_alpha_complex);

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
	new typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_inexact(*this->m_alpha_complex);

      if(this->m_is_interval)
	this->print_volumes_statistics_interval(*this->m_volume_inexact);
      else
	this->print_volumes_statistics_double(*this->m_volume_inexact);
    }


  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::print_particles_statistics(void)
{
  this->m_file_loader.statistics(this->m_dapp.log());
  this->m_dapp.log() << std::endl;  
}

template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
print_geometric_model_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the alpha-complex..."<< std::endl;
  std::vector<typename ConformationalClusteringTraits::Alpha_complex::Vertex_handle> vertices;
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), ConformationalClusteringTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), ConformationalClusteringTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), ConformationalClusteringTraits::Alpha_complex::INTERIOR);
  std::vector<typename ConformationalClusteringTraits::Alpha_complex::Edge> edges;
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), ConformationalClusteringTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), ConformationalClusteringTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), ConformationalClusteringTraits::Alpha_complex::INTERIOR);
  std::vector<typename ConformationalClusteringTraits::Alpha_complex::Facet> facets;
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), ConformationalClusteringTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), ConformationalClusteringTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), ConformationalClusteringTraits::Alpha_complex::INTERIOR);
  std::vector<typename ConformationalClusteringTraits::Alpha_complex::Cell_handle> cells;
  this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), ConformationalClusteringTraits::Alpha_complex::INTERIOR);
  boost::tuple<unsigned, unsigned, unsigned> 
    Betti = typename ConformationalClusteringTraits::Get_Betti_numbers()(*this->m_alpha_complex);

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
  this->m_dapp.log() << "-- Betti numbers (0, 1, 2): "
		    << Betti.get<0>() << " "
		    << Betti.get<1>() << " "
		    << Betti.get<2>() << std::endl;
  this->m_dapp.log() << "-- Euler characteristic: " << ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>()) << std::endl;

}

template <class ConformationalClusteringTraits>
template <class GetVolume>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
print_volumes_statistics_interval(GetVolume& volume)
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

  typename GetVolume::FT_output area = 0;
  for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
    area += volume.get_area_of_cavity(i);
  this->m_dapp.log() << "Total cavity surface area: " << area << std::endl;
}

template <class ConformationalClusteringTraits>
template <class GetVolume>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
print_volumes_statistics_double(GetVolume& volume)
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

  typename GetVolume::FT_output area = 0;
  for(unsigned i = 0; i < volume.get_number_of_cavities(); i++)
    area += volume.get_area_of_cavity(i);
  this->m_dapp.log() << "Total cavity surface area: " << CGAL::to_double(area) << std::endl;

}

template <class ConformationalClusteringTraits>
template <class GetVolume, class RestrictionOutput, class CavityOutput>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::
write_xml_file(GetVolume& volume)const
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
  for(typename ConformationalClusteringTraits::Alpha_complex::Finite_vertices_iterator 
	it = volume.get_alpha_complex().finite_vertices_begin(); 
      it != volume.get_alpha_complex().finite_vertices_end(); it++)
    restrictions.push_back(RestrictionOutput(&volume, it, this->m_is_interval, this->m_digits));

  *xml << boost::serialization::make_nvp("restrictions", restrictions);

  std::list<CavityOutput> cavities;
   typename GetVolume::FT_output area = 0;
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

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
template <class ConformationalClusteringTraits>
void T_Conformational_clustering_manager<ConformationalClusteringTraits>::run_application(void)
{
  this->load_data_from_file();

  this->construct_geometric_model();

  this->construct_volumes();

  if(this->m_is_exact_mode)
    this->template write_xml_file<typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_exact,
				  Conformational_clustering_restriction_output_serialization_exact, Conformational_clustering_cavity_output_serialization_exact>(*this->m_volume_exact);
  else
    this->template write_xml_file<typename ConformationalClusteringTraits::Union_of_balls_volume_3_SK_inexact,
				  Conformational_clustering_restriction_output_serialization_inexact, Conformational_clustering_cavity_output_serialization_inexact>(*this->m_volume_inexact);

  this->m_dapp.log() << std::endl << "Times elapsed for computations (in seconds):" << std::endl;
  this->m_dapp.log() << "-- loading the input file: " <<  this->m_dapp.get_time(0) << std::endl;
  this->m_dapp.log() << "-- constructing the alpha-complex: " <<  this->m_dapp.get_time(1) << std::endl;
  this->m_dapp.log() << "-- constructing volumes: " <<  this->m_dapp.get_time(2) << std::endl;
  this->m_dapp.log() << "Total: " <<  this->m_dapp.get_total_time() << std::endl;
 
  this->m_dapp.log() << "Application terminated."<< std::endl;

  //it is closed during the destruction of the application in any case
  this->m_dapp.close_log();
}

#endif

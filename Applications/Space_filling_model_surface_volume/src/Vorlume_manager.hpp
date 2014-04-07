#ifndef _VORLUME_MANAGER_HPP_
#define _VORLUME_MANAGER_HPP_

#define VERSION "0.1047-3.6-Ic-107"

#include "ABS-models/Default_application.hpp"

#include "Vorlume_statistics.hpp"


//todo: cavity volumes and areas

namespace boost_po = boost::program_options;

//List of classes
template <class VorlumeTraits> class T_Vorlume_manager;

  /**
     \addPackageComponent{Space_filling_model_surface_volume,
     
     \class T_Vorlume_manager
     
     \brief Generic manager for Vorlume.

     \tparam VorlumeTraits Traits class defining the types used in Vorlume.
     }     
  */
template <class VorlumeTraits>
class T_Vorlume_manager
{

public:

  typedef T_Vorlume_manager<VorlumeTraits> Self;

  typedef T_Restriction_output<VorlumeTraits> Restriction_output;

  typedef T_Cavity_output<VorlumeTraits>      Cavity_output;

  //! \name Attributes
  //! @{

private:

  //! \brief

  //default options

  Default_application                                 m_dapp;

  //Particles  

  typename VorlumeTraits::File_loader                 m_file_loader;

  //Geometric Model
  
  double                                              m_alpha;

  typename VorlumeTraits::Alpha_complex*              m_alpha_complex;

  //Volume
  typename VorlumeTraits::Union_of_balls_volume_3*    m_volume;

  //Output

  unsigned                                            m_digits;

  bool                                                m_is_interval;

  //! @}
  //! \name Constructors
  //! @{
    
public:
  
  inline T_Vorlume_manager(const std::string& application_name = "vorlume")
    :m_dapp(application_name),
     m_alpha_complex(NULL),
     m_volume(NULL)
  {
  }

public:

  inline ~T_Vorlume_manager(void)
  {
    if(this->m_volume != NULL) delete this->m_volume;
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

  inline void print_volumes_statistics_interval(void);

  inline void print_volumes_statistics_double(void);

  inline void write_xml_file(void)const;

  //! @}

};
  
//Implementation

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::parse_command_line(int argc, char *argv[])
{
  try{
    boost_po::options_description& description = this->m_dapp.get_options_description();

    boost_po::options_description model_desc("Alpha Complex");
    model_desc.add_options()
      ("alpha",boost_po::value<double>(&this->m_alpha)->default_value(0),"Value of alpha in the alpha-complex");

    boost_po::options_description volume_desc("Volumes");
    volume_desc.add_options()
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
	std::cout << "Vorlume is an application providing numerically certified estimates" << std::endl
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

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::load_data_from_file(void)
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

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::construct_geometric_model(void)
{
  this->m_dapp.log() << std::endl << "Step 2: Constructing the geometric model of molecular structures..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_file_loader.get_data().empty())
    this->load_data_from_file();

  typename VorlumeTraits::Triangulation T;
  typename VorlumeTraits::Construct_triangulation()(this->m_file_loader, T);
  if(this->m_alpha_complex != NULL)
    delete this->m_alpha_complex;
  this->m_alpha_complex = new typename VorlumeTraits::Alpha_complex(T, this->m_alpha);

  this->print_geometric_model_statistics();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();

}

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::construct_volumes(void)
{
  this->m_dapp.log() << std::endl << "Step 3: Construct the volumes of restrictions..."<< std::endl;

  this->m_dapp.start_timer();

  if(this->m_alpha_complex == NULL)
    this->construct_geometric_model();

  if(this->m_volume != NULL)
    delete this->m_volume;
  this->m_volume = 
    new typename VorlumeTraits::Union_of_balls_volume_3(*this->m_alpha_complex);

  if(this->m_is_interval)
    this->print_volumes_statistics_interval();
  else
    this->print_volumes_statistics_double();

  this->m_dapp.stop_timer();
  this->m_dapp.reset_timer();
}

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::print_particles_statistics(void)
{
  this->m_file_loader.statistics(this->m_dapp.log());
  this->m_dapp.log() << std::endl;  
}

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::print_geometric_model_statistics(void)
{
  this->m_dapp.log() << "Computing statistics on the alpha-complex..."<< std::endl;
  std::vector<typename VorlumeTraits::Alpha_complex::Vertex_handle> vertices;
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), VorlumeTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), VorlumeTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), VorlumeTraits::Alpha_complex::INTERIOR);
  std::vector<typename VorlumeTraits::Alpha_complex::Edge> edges;
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), VorlumeTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), VorlumeTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), VorlumeTraits::Alpha_complex::INTERIOR);
  std::vector<typename VorlumeTraits::Alpha_complex::Facet> facets;
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), VorlumeTraits::Alpha_complex::SINGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), VorlumeTraits::Alpha_complex::REGULAR);
  this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), VorlumeTraits::Alpha_complex::INTERIOR);
  std::vector<typename VorlumeTraits::Alpha_complex::Cell_handle> cells;
  this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), VorlumeTraits::Alpha_complex::INTERIOR);
  boost::tuple<unsigned, unsigned, unsigned> 
    Betti = typename VorlumeTraits::Get_Betti_numbers()(*this->m_alpha_complex);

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

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::print_volumes_statistics_interval(void)
{
  this->m_dapp.log() << std::setprecision(this->m_digits) << "Computing statistics on the volumes..." << std::endl;
  
  unsigned n = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_finite_vertices(); i++)
    if(this->m_volume->is_buried(i))
      n++;
  this->m_dapp.log() << "Number of represented particles (total / buried / exposed): "
		     << this->m_volume->get_number_of_finite_vertices() << " " 
		     << n << " " 
		     << (this->m_volume->get_number_of_finite_vertices() - n) << std::endl;

  this->m_dapp.log() << "Total volume: " << this->m_volume->volume() << std::endl;
  this->m_dapp.log() << "Total surface area: " << this->m_volume->area() << std::endl;

  typename VorlumeTraits::Union_of_balls_volume_3::FT_output area = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_cavities(); i++)
    area += this->m_volume->get_area_of_cavity(i);
  this->m_dapp.log() << "Total cavity surface area: " << area << std::endl;
}

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::print_volumes_statistics_double(void)
{
  this->m_dapp.log() << std::setprecision(this->m_digits) << "Computing statistics on the volumes..."<< std::endl;

  unsigned n = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_finite_vertices(); i++)
    if(this->m_volume->is_buried(i))
      n++;
  this->m_dapp.log() << "Number of represented particles (total / buried / exposed): "
		     << this->m_volume->get_number_of_finite_vertices() << " " 
		     << n << " " 
		     << (this->m_volume->get_number_of_finite_vertices() - n) << std::endl;
  
  this->m_dapp.log() << "Total volume: " << CGAL::to_double(this->m_volume->volume()) << std::endl;
  this->m_dapp.log() << "Total surface area: " << CGAL::to_double(this->m_volume->area()) << std::endl;

  typename VorlumeTraits::Union_of_balls_volume_3::FT_output area = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_cavities(); i++)
    area += this->m_volume->get_area_of_cavity(i);
  this->m_dapp.log() << "Total cavity surface area: " << CGAL::to_double(area) << std::endl;

}

template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::
write_xml_file(void)const
{
  std::string f_name = this->m_dapp.get_output_prefix() + "_volumes.xml";
  std::ofstream xml_out(f_name.c_str());
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(xml_out);

  unsigned nb = 0;
  unsigned ne = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_finite_vertices(); i++)
    if(this->m_volume->is_buried(i))
      nb++;
    else
      ne++;
  unsigned n = nb + ne;
  *xml <<  boost::serialization::make_nvp("total_particles", n);
  *xml <<  boost::serialization::make_nvp("buried_particles", nb);
  *xml <<  boost::serialization::make_nvp("exposed_particles", ne);
  
  if(this->m_is_interval)
    {
      double inf = this->m_volume->volume().inf();
      double sup = this->m_volume->volume().sup();
      *xml <<  boost::serialization::make_nvp("total_volume_inf", inf);
      *xml <<  boost::serialization::make_nvp("total_volume_sup", sup);
      inf = this->m_volume->area().inf();
      sup = this->m_volume->area().sup();
      *xml <<  boost::serialization::make_nvp("total_area_inf", inf);
      *xml <<  boost::serialization::make_nvp("total_area_sup", sup);
    }
  else
    {
      double d = CGAL::to_double(this->m_volume->volume());
      *xml <<  boost::serialization::make_nvp("total_volume", d);
      d = CGAL::to_double(this->m_volume->area());
      *xml <<  boost::serialization::make_nvp("total_area", d);
    }

  std::list<Restriction_output> restrictions;
  for(typename VorlumeTraits::Alpha_complex::Finite_vertices_iterator 
	it = this->m_volume->get_alpha_complex().finite_vertices_begin(); 
      it != this->m_volume->get_alpha_complex().finite_vertices_end(); it++)
    restrictions.push_back(Restriction_output(this->m_volume, it, this->m_is_interval, this->m_digits));

  *xml << boost::serialization::make_nvp("restrictions", restrictions);

  std::list<Cavity_output> cavities;
   typename VorlumeTraits::Union_of_balls_volume_3::FT_output area = 0;
  for(unsigned i = 0; i < this->m_volume->get_number_of_cavities(); i++)
    {
      cavities.push_back(Cavity_output(this->m_volume, i, this->m_is_interval, this->m_digits));
      area += this->m_volume->get_area_of_cavity(i);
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
template <class VorlumeTraits>
void T_Vorlume_manager<VorlumeTraits>::run_application(void)
{
  this->load_data_from_file();

  this->construct_geometric_model();

  this->construct_volumes();

  this->write_xml_file();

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

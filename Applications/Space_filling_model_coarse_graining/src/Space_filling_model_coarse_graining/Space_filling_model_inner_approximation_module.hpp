#ifndef _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_

/**
   \file Space_filling_model_inner_approximation_module.hpp

   \brief Module for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

//Forest Edit Distance

#ifndef _SBL_CADS_ORDERED_FOREST_EDIT_DISTANCE_HPP_
#include <SBL/CADS/Ordered_forest_edit_distance.hpp>
#endif

//Geometric Cost

#ifndef _SBL_CADS_PRODUCT_GRAPH_TRAITS_HPP_
#include <SBL/CADS/Product_graph_traits.hpp>
#endif

#ifndef _SBL_CADS_PRODUCT_GRAPH_BUILDER_HPP_
#include <SBL/CADS/Product_graph_builder.hpp>
#endif

#ifndef _SBL_CADS_MAXIMAL_CLIQUE_FINDER_HPP_
#include <SBL/CADS/Maximal_clique_finder.hpp>
#endif

//Medial Axis

#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_DATA_STRUCTURE_HPP_
#include <SBL/GT/Union_of_balls_medial_axis_3_data_structure.hpp>
#endif

#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_BUILDER_HPP_
#include <SBL/GT/Union_of_balls_medial_axis_3_builder.hpp>
#endif

//Greedy Algorithm

#ifdef SBL_INCREMENTAL_GREEDY
#ifndef _SBL_CADS_GREEDY_SELECTION_INCREMENTAL_HPP_
#include <SBL/CADS/Greedy_selection_incremental.hpp>
#endif
#else
#ifndef _SBL_CADS_GREEDY_SELECTION_HPP_
#include <SBL/CADS/Greedy_selection.hpp>
#endif
#endif

//Output

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif


#ifndef _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_IARCHIVE_HPP_
#include <boost/archive/xml_iarchive.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

#ifndef  _SPACE_FILLING_MODEL_COARSE_GRAINING_WRITER_VMD_HPP_
#include "Space_filling_model_coarse_graining_writer_vmd.hpp"
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Traits> 
    class T_Space_filling_model_inner_approximation_module;


    /**
       \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_inner_approximation_module,
       Module for running the construction of the atom shelling trees of the binding patches of two input partners,

       } 
    */
    template <class Traits>
    class T_Space_filling_model_inner_approximation_module : public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::T_Space_filling_model_inner_approximation_module<Traits>      Self;

      typedef SBL::Modules::Module_base                                                    Base;

      typedef typename Traits::Alpha_complex                                              Alpha_complex;

      typedef typename Traits::Union_of_balls_boundary_3                                  Union_of_balls_boundary_3;

      typedef typename Alpha_complex::Geom_traits::Kernel                                 AC_kernel;

      //! Representation of the medial-axis of the union of 3D balls (see \refPackage{Union_of_balls_medial_axis_3}).
      typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure
      <Alpha_complex, typename Alpha_complex::FT>                                         Medial_axis;

      //! Algorithm building the medial-axis of the union of 3D balls (see \refPackage{Union_of_balls_medial_axis_3}).
      typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>               Medial_axis_builder;
      
      //! 3D geometric kernel used for representing the objects in the medial-axis (see \refPackage{Union_of_balls_medial_axis_3}).
      typedef typename Medial_axis::Delaunay_triangulation_3::Geom_traits::Kernel        Medial_axis_kernel;

      //! Traits class for the 3D triangulation of the arrangements (i.e 3D balls) used in the inner cover.
      typedef CGAL::Regular_triangulation_euclidean_traits_3<AC_kernel>                  Triangulation_of_arrangements_traits;

      //! Compare the radius of the smallest orthogonal sphere of input spheres to a given  radius.
      typedef typename Triangulation_of_arrangements_traits::
      Compare_weighted_squared_radius_3                                                  Compare_weighted_squared_radius_3;

      struct Info_for_triangulation_of_arrangements;

      //! Base representation of a vertex in the triangulation of arrangements.
      typedef CGAL::Triangulation_vertex_base_with_info_3
      <Info_for_triangulation_of_arrangements,
       Triangulation_of_arrangements_traits>                                             Triangulation_vertex_base_3;

      //! Base representation of a cell in the triangulation of arrangements.
      typedef CGAL::Regular_triangulation_cell_base_3
      <Triangulation_of_arrangements_traits>                                             Triangulation_cell_base_3;

      //! Base data structure of the triangulation of arrangements.
      typedef CGAL::Triangulation_data_structure_3
      <Triangulation_vertex_base_3, Triangulation_cell_base_3>                           TDS_of_arrangements;

      //! Data structure of the triangulation of arrangements.
      typedef CGAL::Regular_triangulation_3
      <Triangulation_of_arrangements_traits, TDS_of_arrangements>                        Triangulation_of_arrangements;

#ifndef NDEBUG
      typedef CGAL::Exact_spherical_kernel_3                                             Spherical_kernel_3;
#else
      typedef CGAL::Simple_cartesian<CGAL::Interval_nt<false> >                          Geometric_kernel_interval;

      typedef CGAL::Algebraic_kernel_for_spheres_2_3
      <typename Geometric_kernel_interval::FT>                                           Algebraic_kernel_interval;

      typedef CGAL::Spherical_kernel_3<Geometric_kernel_interval, 
				       Algebraic_kernel_interval>                        Spherical_kernel_3;
#endif

      typedef SBL::GT::T_Union_of_balls_volume_3<Alpha_complex, Spherical_kernel_3>      Union_of_balls_surface_volume_3;

      struct Get_overlapping_spheres;
      
      struct Get_volume;

#ifdef SBL_INCREMENTAL_GREEDY
      //! Incremental version of the greedy selection algorithm (use \#define SBL_INCREMENTAL_GREEDY) (see \refPackage{Greedy_selection}).
      typedef SBL::CADS::T_Greedy_selection_incremental
      <typename Medial_axis::Vertex_handle, Get_volume,
       Get_overlapping_spheres>                                                         Greedy_selection;
#else
      typedef SBL::CADS::T_Greedy_selection
      //! Greedy selection algorithm where the arrangements are 3D balls, and weights are volume of the arrangements (see \refPackage{Greedy_selection}).
      <typename Medial_axis::Vertex_handle, Get_volume,
       Get_overlapping_spheres>                                                         Greedy_selection;
#endif

      typedef SBL::GT::T_Betti_numbers_2<Alpha_complex>                                 Get_Betti_numbers;

      //Attributes

    private:

      //! Tag checking that the number of connected components in the inner cover has to be at most the one in the input domain.
      bool              m_cc_enforced;

      //! When selected, number of balls to be selected in the inner cover.
      int               m_n_selection;

      //! For the constrained version, set the number of balls to be selected in the inner cover of the constraints.
      int               m_constrained_n_selection;

      //! When selected, ratio of the number of balls to be selected in the inner cover, w.r.t the number of input balls.
      double            m_s_ratio;

      //! When selected, ratio of the volume of the inner cover to reach until we stop to select the balls, w.r.t the volume of the input domain.
      double            m_ratio;


      //input
      typename Union_of_balls_surface_volume_3::Output_kernel::FT m_volume;

      Union_of_balls_boundary_3*                                  m_boundary;

      //output

      Medial_axis*               m_medial_axis;

      Greedy_selection*          m_greedy_selection;

      std::vector<typename Medial_axis::Vertex_handle> m_selection;
      

      //Constructors

    public:

      inline T_Space_filling_model_inner_approximation_module(void);

      inline T_Space_filling_model_inner_approximation_module(const Self& other);

      inline ~T_Space_filling_model_inner_approximation_module(void);


      //Accessors

    public:
  
      inline typename Union_of_balls_surface_volume_3::Output_kernel::FT& get_volume(void);
  
      inline Union_of_balls_boundary_3*& get_boundary(void);
  
      inline std::vector<typename Medial_axis::Vertex_handle>& get_selection(void);
  
      inline const std::vector<typename Medial_axis::Vertex_handle>& get_selection(void)const;


      //Other methods

    private:

      inline void print_statistics_during_run(std::ostream& out);

      //Requirements

    public:

      inline std::string get_name(void)const;

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      inline bool check_options(std::string& message)const;

      inline void report(const std::string& prefix);

    };//end struct T_Space_filling_model_inner_approximation_module

    //Implementation

    //! Data attached to a vertex in the triangulation of arrangements (that is a vertex in the medial-axis)
    template <class Traits>
    struct T_Space_filling_model_inner_approximation_module<Traits>::
      Info_for_triangulation_of_arrangements
    {

      //Types

    public:

      typedef Info_for_triangulation_of_arrangements Self;

      //! Representation of an arrangement as a maximal sphere centered on a vertex of the medial-axis.
      typedef typename Medial_axis::Vertex_handle    Arrangement;

      //! \name Attributes
      //! @{

    public:

      //! The medial-axis vertex representing the arrangement.
      Arrangement v;

      //! The set of overlapping arrangements making the neighborhood of v.
      std::set<Arrangement> neighbors;

      //! @}

    };//end struct Info_for_triangulation_of_arrangements

    //! Return the set of 3D spheres intersecting a given 3D sphere.
    template <class Traits>
    struct T_Space_filling_model_inner_approximation_module<Traits>::
      Get_overlapping_spheres
    {

      //Types

    public:

      typedef Get_overlapping_spheres Self;

      //! \name Attributes
      //! @{

    private:

      //! 3D triangulation of the arrangements (i.e 3D spheres).
      Triangulation_of_arrangements m_T;

      //! Map the representation of the arrangements as vertices of the medial-axis to their representation as vertices of the triangulation.
      std::map<typename Medial_axis::Vertex_handle, typename Triangulation_of_arrangements::Vertex_handle> m_vertices_map;

      //! @}
      //! \name Constructors
      //! @{

    public:

      //! Constructor initializing the triangulation of arrangements with the arrangements in betzeen [begin, end).
      template <class InputIterator>
      inline Get_overlapping_spheres(InputIterator begin, InputIterator end)
      {
	for(InputIterator it = begin; it != end; it++)
	  {
	    typename Medial_axis::Sphere_3 S = it->get_maximal_sphere();
	    typename Triangulation_of_arrangements::Vertex_handle 
	      v = this->m_T.insert(typename Triangulation_of_arrangements::Weighted_point
				   (typename Triangulation_of_arrangements::Bare_point
				    (S.center().x(), S.center().y(), S.center().z()),
				    S.squared_radius()));
	    if(this->m_T.is_vertex(v))
	      v->info().v = it;
	  }

	for(typename Triangulation_of_arrangements::Finite_vertices_iterator
	      it = this->m_T.finite_vertices_begin(); it != this->m_T.finite_vertices_end(); it++)
	  this->m_vertices_map.insert(std::make_pair(it->info().v, it));
      }

      //! @}
      //! \name Functors
      //! @{

    public:

      //! Just keep all the arrangements that are represented in the triangulation.
      template <class OutputIterator>
      inline OutputIterator operator()(OutputIterator out)
      { 
	for(typename Triangulation_of_arrangements::Finite_vertices_iterator
	      it = this->m_T.finite_vertices_begin(); it != this->m_T.finite_vertices_end(); it++)
	  {
	    *out = it->info().v;
	    out++;
	  }

	return out;
      }

      //! Put in the output iterator all the arrangements overlapping with the input arrangement v_medial.
      template <class OutputIterator>
      inline OutputIterator operator()(typename Medial_axis::Vertex_handle v_medial, OutputIterator out)
      { 
	typename Medial_axis::Sphere_3 S = v_medial->get_maximal_sphere();
	typename Triangulation_of_arrangements::Weighted_point wp
	  (typename Triangulation_of_arrangements::Bare_point
	   (S.center().x(), S.center().y(), S.center().z()),
	   S.squared_radius());

	typename Triangulation_of_arrangements::Vertex_handle v = this->m_vertices_map[v_medial];
	std::stack<typename Triangulation_of_arrangements::Vertex_handle> vertices;
	std::vector<typename Triangulation_of_arrangements::Vertex_handle> adjacent_vertices;
	this->m_T.adjacent_vertices(v, std::back_inserter(adjacent_vertices));

	for(unsigned i = 0; i < adjacent_vertices.size(); i++)
	  {
	    if(!this->m_T.is_infinite(adjacent_vertices[i]) && 
	       Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
						   typename AC_kernel::FT(0)) == CGAL::NEGATIVE)
	      {
		v->info().neighbors.insert(adjacent_vertices[i]->info().v);
		vertices.push(adjacent_vertices[i]);
	      }//end init stack
	  }

	while(!vertices.empty())
	  {
	      
	    typename Triangulation_of_arrangements::Vertex_handle u = vertices.top();
	    vertices.pop();
	    adjacent_vertices.clear();
	    this->m_T.adjacent_vertices(u, std::back_inserter(adjacent_vertices));

	    for(unsigned i = 0; i < adjacent_vertices.size(); i++)
	      if(!this->m_T.is_infinite(adjacent_vertices[i]) && 
		 v != adjacent_vertices[i] && 
		 Compare_weighted_squared_radius_3()(v->point(), adjacent_vertices[i]->point(), 
						     typename AC_kernel::FT(0)) == CGAL::NEGATIVE &&
		 v->info().neighbors.find(adjacent_vertices[i]->info().v) == v->info().neighbors.end())
		{
		  v->info().neighbors.insert(adjacent_vertices[i]->info().v);
		  vertices.push(adjacent_vertices[i]);
		}
	  }//end while stack is not empty

	return std::copy(v->info().neighbors.begin(), v->info().neighbors.end(), out);
      }

      //! @}

    };//end Get_overlapping_spheres

    //! Return the volume of an arrangement.
    template <class Traits>
    struct T_Space_filling_model_inner_approximation_module<Traits>::
      Get_volume
    {

      //Types

    public:

      typedef Get_volume                                           Self;

      //! Representation of the number type of the output volume. 
      typedef typename Union_of_balls_surface_volume_3::Output_kernel::FT      FT;

      //! \name Functors
      //! @{

    public:

      //! Compute the volume of the arrangement represented by the input medial-axis vertex.
      FT operator()(typename Medial_axis::Vertex_handle v)const
      {
	std::list<typename AC_kernel::Sphere_3> spheres;
	spheres.push_back(typename AC_kernel::Sphere_3
			  (CGAL::Cartesian_converter<Medial_axis_kernel, AC_kernel>()
			   (v->get_maximal_sphere().center()),
			   v->get_maximal_sphere().squared_radius()));
	Union_of_balls_surface_volume_3 volume(spheres.begin(), spheres.end(), 0);
	return volume.volume();
      }

      //! Compute the volume of the union of the arrangements in between [begin, end). 
      template <class InputIterator>
      FT operator()(InputIterator begin, InputIterator end)const
      {
	std::list<typename AC_kernel::Sphere_3> spheres;
	for(InputIterator it = begin; it != end; it++)
	  spheres.push_back(typename AC_kernel::Sphere_3
			    (CGAL::Cartesian_converter<Medial_axis_kernel, AC_kernel>()
			     ((*it)->get_maximal_sphere().center()),
			     (*it)->get_maximal_sphere().squared_radius()));
	Union_of_balls_surface_volume_3 volume(spheres.begin(), spheres.end(), 0);
	return volume.volume();
      }

      //!@}

    };// end struct Get_volume

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>::
    T_Space_filling_model_inner_approximation_module(void)
      : Base("Inner Approximation"),
	m_cc_enforced(false),
	m_n_selection(-1),
	m_constrained_n_selection(-1),
	m_s_ratio(-1),
	m_ratio(-1),
	m_volume(-1),
	m_boundary(NULL),
	m_medial_axis(NULL),
	m_greedy_selection(NULL)
    {
      Base::get_options()->add_options()
	("n-inner-balls",boost::program_options::value<int>(&this->m_n_selection),"Select balls for inner selection until the input number of balls are selected")
	("r-inner-balls",boost::program_options::value<double>(&this->m_s_ratio),"Select balls for inner selection until the input ratio of number of balls is reached")
	("v-inner-balls",boost::program_options::value<double>(&this->m_ratio),"Select balls for inner selection until the input ratio of volumes is reached")
	("cc-inner-balls",boost::program_options::value<bool>(&this->m_cc_enforced)->default_value(false)->implicit_value(true),"Enforce the maximal number of connected components of the inner selection to be identical to the input domain")
	("constraint-n-inner-balls",boost::program_options::value<int>(&this->m_constrained_n_selection),"Select balls for inner selection until the input number of balls are selected for the constraints");
    }

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>::
    T_Space_filling_model_inner_approximation_module(const Self& other)
      : Base(),
	m_cc_enforced(other.m_cc_enforced),
	m_n_selection(other.m_n_selection),
	m_constrained_n_selection(other.m_constrained_n_selection),
	m_s_ratio(other.m_s_ratio),
	m_ratio(other.m_ratio),
	m_volume(-1),
	m_boundary(NULL),
	m_medial_axis(NULL),
	m_greedy_selection(NULL)
    {
    }

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>::
    ~T_Space_filling_model_inner_approximation_module(void)
    {
      this->m_volume = -1;
      this->m_boundary = NULL;

      if(this->m_medial_axis != NULL)
	delete this->m_medial_axis;
      this->m_medial_axis = NULL;
      if(this->m_greedy_selection != NULL)
	delete this->m_greedy_selection;
      this->m_greedy_selection = NULL;
    }

  
    template<class Traits>
    typename T_Space_filling_model_inner_approximation_module<Traits>::Union_of_balls_surface_volume_3::Output_kernel::FT&
    T_Space_filling_model_inner_approximation_module<Traits>::
    get_volume(void)
    {
      return this->m_volume;
    }

    template<class Traits>
    typename T_Space_filling_model_inner_approximation_module<Traits>::Union_of_balls_boundary_3*&
    T_Space_filling_model_inner_approximation_module<Traits>::
    get_boundary(void)
    {
      return this->m_boundary;
    }

    template<class Traits>
    std::vector<typename T_Space_filling_model_inner_approximation_module<Traits>::Medial_axis::Vertex_handle>&
    T_Space_filling_model_inner_approximation_module<Traits>::
    get_selection(void)
    {
      return this->m_selection;
    }

    template<class Traits>
    const std::vector<typename T_Space_filling_model_inner_approximation_module<Traits>::Medial_axis::Vertex_handle>&
    T_Space_filling_model_inner_approximation_module<Traits>::
    get_selection(void)const
    {
      return this->m_selection;
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    print_statistics_during_run(std::ostream& out)
    {
      out << "\33[2K\rparticles, arrangements, selection ratio, volume ratio, ccs: " 
      	  << this->m_boundary->get_alpha_complex().number_of_vertices()
      	  << ", " << this->m_greedy_selection->size_of_selection()
      	  << "/" << (this->m_greedy_selection->size_of_selection() +
      		     this->m_greedy_selection->number_of_remaining_arrangements())
      	  << ", " << 
      	(double)this->m_greedy_selection->size_of_selection() / 
      	(double)this->m_boundary->get_alpha_complex().number_of_vertices()
      	  <<  ", " << (CGAL::to_double(this->m_greedy_selection->weight_of_selection()) /
      		       CGAL::to_double(this->m_volume))
      	  << ", " << this->m_greedy_selection->number_of_connected_components_in_selection() 
      	  << std::flush;
    }

    template<class Traits>
    std::string
    T_Space_filling_model_inner_approximation_module<Traits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Space_filling_model_inner_approximation_module";
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    run(bool verbose, std::ostream& out)
    {
      this->m_selection.clear();

      if(this->m_medial_axis != NULL)
	delete this->m_medial_axis;
      this->m_medial_axis = new Medial_axis(*this->m_boundary);
      
      Medial_axis_builder builder;
      builder(*this->m_medial_axis);


      if(this->m_greedy_selection != NULL)
	delete this->m_greedy_selection;
      this->m_greedy_selection = new Greedy_selection(this->m_medial_axis->vertices_begin(), this->m_medial_axis->vertices_end());
     
      if(this->m_constrained_n_selection > 0)
	for(unsigned j = 0; j < this->m_constrained_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }
      else if(this->m_n_selection > 0)
	for(unsigned j = 0; j < this->m_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }

      else if(this->m_ratio > 0)
	while((*this->m_greedy_selection).weight_of_selection() / this->m_volume < this->m_ratio)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }

      else if(this->m_s_ratio > 0)
      	while((double)(*this->m_greedy_selection).size_of_selection() / 
      	      (double)(this->m_boundary->get_alpha_complex().number_of_vertices()) < this->m_s_ratio)
      	  {
      	    this->m_selection.push_back((*this->m_greedy_selection)());
      	    this->print_statistics_during_run(out);
      	  }
      
      else 
	while((*this->m_greedy_selection).number_of_remaining_arrangements() > 0)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }

      if(this->m_cc_enforced)
	{
	  boost::tuple<unsigned, unsigned, unsigned> Betti = Get_Betti_numbers()(this->m_boundary->get_alpha_complex());	

	  while((*this->m_greedy_selection).number_of_connected_components_in_selection() > Betti.get<0>())
	    {
	      (*this->m_greedy_selection).decrease_number_of_connected_components(std::back_inserter(this->m_selection));
	      this->print_statistics_during_run(out);
	    }
	}
      
      if(verbose)
	out << std::endl;
    }

    template<class Traits>
    bool
    T_Space_filling_model_inner_approximation_module<Traits>::
    is_runnable(void)const
    {
      return this->m_volume > 0 && this->m_boundary != NULL;
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    statistics(std::ostream& out)
    {
      this->print_statistics_during_run(out);
      out << std::endl;
    }

    template<class Traits>
    T_Space_filling_model_inner_approximation_module<Traits>*
    T_Space_filling_model_inner_approximation_module<Traits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class Traits>
    bool
    T_Space_filling_model_inner_approximation_module<Traits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template<class Traits>
    void
    T_Space_filling_model_inner_approximation_module<Traits>::
    report(const std::string& prefix)
    { 
      boost::regex re("(.*)_(\\d+)$");
      boost::cmatch matches;
      bool b = boost::regex_match(prefix.c_str(), matches, re);
      assert(b);
      std::string new_prefix(matches[1].first, matches[1].second);
      std::istringstream iss(std::string(matches[2].first, matches[2].second));
      unsigned index;
      iss >> index;
      std::string f_name1 = new_prefix + "_inner_approximation.txt";
      std::ofstream out1(f_name1.c_str(), index == 1 ? std::ios_base::out : std::ios_base::app);
      for(unsigned i = 0; i < this->m_selection.size(); i++)
	out1 << this->m_selection[i]->get_maximal_sphere().center().x() << " " 
	     << this->m_selection[i]->get_maximal_sphere().center().y() << " " 
	     << this->m_selection[i]->get_maximal_sphere().center().z() << " " 
	     << this->m_selection[i]->get_maximal_sphere().squared_radius() << std::endl;
      out1.close();

      std::string f_name2 = new_prefix + "_inner_approximation.vmd";
      std::ofstream out2(f_name2.c_str(), index == 1 ? std::ios_base::out : std::ios_base::app);

      if(index == 1)
	{
	  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_input_balls(out2);
	  Space_filling_model_coarse_graining_writer_vmd::prepare_vmd_simplif_balls(out2);
	}

      std::vector<typename AC_kernel::Sphere_3> input_spheres;
      for(typename Alpha_complex::Finite_vertices_iterator
      	    it = this->m_boundary->get_alpha_complex().finite_vertices_begin();
      	  it != this->m_boundary->get_alpha_complex().finite_vertices_end(); it++)
      	input_spheres.push_back(typename AC_kernel::Sphere_3(it->point().point(), it->point().weight()));
      Space_filling_model_coarse_graining_writer_vmd::dump_input_balls(input_spheres.begin(),
      								       input_spheres.end(),
      								       out2, index);

      std::vector<typename AC_kernel::Sphere_3> inner_approximation;
      for(unsigned j = 0; j < this->m_selection.size(); j++)
      	inner_approximation.push_back
      	  (typename AC_kernel::Sphere_3
      	   (typename AC_kernel::Point_3(this->m_selection[j]->get_maximal_sphere().center().x(),
      					this->m_selection[j]->get_maximal_sphere().center().y(),
      					this->m_selection[j]->get_maximal_sphere().center().z()),
      	    this->m_selection[j]->get_maximal_sphere().squared_radius()));
      Space_filling_model_coarse_graining_writer_vmd::dump_simplif_balls(inner_approximation.begin(),
      									 inner_approximation.end(),
      									 out2, index);

     
      Space_filling_model_coarse_graining_writer_vmd::dump_medial_axis(*this->m_medial_axis, out2, 0);
      out2.close();
    }


  }

}


#endif

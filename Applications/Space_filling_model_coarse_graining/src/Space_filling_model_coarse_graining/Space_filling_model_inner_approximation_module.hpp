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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_
#define _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_

/**
   \file Space_filling_model_inner_approximation_module.hpp

   \brief Module building the inner approximation of a set of particles using their medial-axis and a greedy selection algorithm.

   \author Frederic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

*/

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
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

#ifndef  _SBL_IO_VMD_VIEWER_HPP_
#include <SBL/IO/VMD_viewer.hpp>
#endif

#ifndef  _SBL_IO_PYMOL_VIEWER_HPP_
#include <SBL/IO/PyMOL_viewer.hpp>
#endif

#ifndef  _SBL_IO_SPHERE_3_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Sphere_3_molecular_view.hpp>
#endif

#ifndef CGAL_VERSION_GEQ_4_10
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>
#else
#include <CGAL/Regular_triangulation_vertex_base_3.h>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Space_filling_model_inner_approximation_module;


    /**
       \sbl_add_package_internal_class{Space_filling_model_coarse_graining,T_Space_filling_model_inner_approximation_module,
       Module building the inner approximation of a set of particles using their medial-axis and a greedy selection algorithm.,
       Module building the inner approximation of a set of particles using their medial-axis and a greedy selection algorithm
       \details It uses the algorithm described in
       T_Space_filling_model_coarse_graining_inner_cover for building
       the inner approximation: from the boundary of the input set of
       particles\, it:

       \li computes the medial axis of the union of particles\,

       \li selects the maximal balls centered on the vertices of the
       medial axis using a greedy strategy weighted by the volume increment of each ball.

       The input boundary can be set using the method
       SBL::Modules::T_Space_filling_model_inner_approximation_module::get_boundary
       that returns a reference over a pointer to the input boundary.

       It is also necessary to set the input volume of the union of
       the particles using the methods
       SBL::Modules::T_Space_filling_model_inner_approximation_module::get_volume\,
       that returns a reference over the input volume.

       The output inner approximation is accessible via the method
       SBL::Modules::T_Space_filling_model_inner_approximation_module::get_selection.

       \tparam ModuleTraits Traits class defining the type
       SBL::Modules::T_Space_filling_model_inner_approximation_module::Union_of_balls_boundary_3.
              
       } 
    */
    template <class ModuleTraits>
    class T_Space_filling_model_inner_approximation_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef SBL::Modules::T_Space_filling_model_inner_approximation_module<ModuleTraits>      Self;

      typedef SBL::Modules::Module_base                                                         Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::GT::T_Union_of_balls_boundary_3_data_structure
      typedef typename ModuleTraits::Union_of_balls_boundary_3                                  Union_of_balls_boundary_3;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \cond INTERNAL_PUBLIC_METHODS

      struct Info_for_triangulation_of_arrangements;

      struct Get_overlapping_spheres;
      
      struct Get_volume;

      //! \endcond

      //! \sbl_eql{\alpha}-complex type used for computing the boundary.
      typedef typename Union_of_balls_boundary_3::Weighted_alpha_complex_3                Alpha_complex;

      //! Geoemtric kernel used for representing basic 3D objects.
      typedef typename Alpha_complex::Geom_traits::Kernel                                 AC_kernel;

      //! \copydoc SBL::GT::T_Union_of_balls_medial_axis_3_data_structure
      typedef SBL::GT::T_Union_of_balls_medial_axis_3_data_structure
      <Alpha_complex, typename Alpha_complex::FT>                                         Medial_axis;

      //! \copydoc SBL::GT::T_Union_of_balls_medial_axis_3_builder
      typedef SBL::GT::T_Union_of_balls_medial_axis_3_builder<Medial_axis>               Medial_axis_builder;
      
      //! 3D geometric kernel used for representing the objects in the medial-axis (see \sbl_ref_package{Union_of_balls_medial_axis_3}).
      typedef typename Medial_axis::Delaunay_triangulation_3::Geom_traits::Kernel        Medial_axis_kernel;

#ifdef CGAL_VERSION_GEQ_4_10
      //! Traits class for the 3D triangulation of the arrangements (i.e 3D balls) used in the inner cover.
      typedef AC_kernel                                                                  Triangulation_of_arrangements_traits;

      //! Base representation of a vertex in the triangulation of arrangements.
      typedef CGAL::Regular_triangulation_vertex_base_3<AC_kernel, CGAL::Triangulation_vertex_base_with_info_3
      <Info_for_triangulation_of_arrangements,
       Triangulation_of_arrangements_traits> >                                           Triangulation_vertex_base_3;

#else
      //! Traits class for the 3D triangulation of the arrangements (i.e 3D balls) used in the inner cover.
      typedef CGAL::Regular_triangulation_euclidean_traits_3<AC_kernel>                  Triangulation_of_arrangements_traits;
            //! Base representation of a vertex in the triangulation of arrangements.                                                             
      typedef CGAL::Triangulation_vertex_base_with_info_3
      <Info_for_triangulation_of_arrangements,
       Triangulation_of_arrangements_traits>                                             Triangulation_vertex_base_3;

#endif
      
      //! Compare the radius of the smallest orthogonal sphere of input spheres to a given  radius.
      typedef typename Triangulation_of_arrangements_traits::
      Compare_weighted_squared_radius_3                                                  Compare_weighted_squared_radius_3;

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

      typedef SBL::GT::T_Union_of_balls_surface_volume_3<Alpha_complex, Spherical_kernel_3>      Union_of_balls_surface_volume_3;

#ifdef SBL_INCREMENTAL_GREEDY
      //! Incremental version of the greedy selection algorithm (use \#define SBL_INCREMENTAL_GREEDY) (see \sbl_ref_package{Greedy_selection}).
      typedef SBL::CADS::T_Greedy_selection_incremental
      <typename Medial_axis::Vertex_handle, Get_volume,
       Get_overlapping_spheres>                                                         Greedy_selection;
#else
      //! \brief Greedy selection algorithm where the arrangements are 3D balls, and weights are volume of the arrangements (see \sbl_ref_package{Greedy_selection}).
      //!
      //! \details for an incremental version of the greedy selection
      //! algorithm, defines SBL_INCREMENTAL_GREEDY .
      typedef SBL::CADS::T_Greedy_selection
      <typename Medial_axis::Vertex_handle, Get_volume,
       Get_overlapping_spheres>                                                         Greedy_selection;
#endif

      //! \copydoc SBL::GT::T_Betti_numbers_2
      typedef SBL::GT::T_Betti_numbers_2<Alpha_complex>                                 Get_Betti_numbers;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input volume of the union of the input particles.
      typename Union_of_balls_surface_volume_3::Output_kernel::FT m_volume;

      //! Input boundary of the union of the input particles.
      Union_of_balls_boundary_3*                                  m_boundary;

      //! Output medial axis of the union of the input particles.
      Medial_axis*               m_medial_axis;

      //! Output greedy selection engine selecting the maximal balls cenetered on the vertices of the output medial axis.
      Greedy_selection*          m_greedy_selection;

      //! Output inner approximation that is a selection of balls given by the greedy selection engine.
      std::vector<typename Medial_axis::Vertex_handle> m_selection;

      int                      m_constrained_index;

      static int               s_constrained_count;
      
      //! Parameter checkign that the number of connected components in the inner approximation has to be at most the one in the input domain.
      static bool              s_cc_enforced;

      //! Parameter controlling the number of balls to be selected in the inner approximation.
      static int               s_n_selection;

      //! Parameter controlling the number of balls to be selected in the inner approximation when using constraints.
      static int               s_constrained_n_selection;

      //! Parameter controlling the number of balls to be selected by the ratio of the number of selected balls.
      static double            s_s_ratio;

      //! Parameter controlling the number of balls to be selected by the volume ratio of the number of selected balls.
      static double            s_ratio;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Space_filling_model_inner_approximation_module(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Space_filling_model_inner_approximation_module(const Self& other);

      //! Destructs the medial-axis and the greedy selection engine.
      inline ~T_Space_filling_model_inner_approximation_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:
  
      //! Reference to the input volume of the union of particles.
      inline typename Union_of_balls_surface_volume_3::Output_kernel::FT& get_volume(void);
  
      //! Reference to a pointer over the input boundary.
      inline Union_of_balls_boundary_3*& get_boundary(void);

      //! @}
      //! \name Output Accessors
      //! @{

    public:
  
      //! Const reference to the inner approximation as a container of maximal balls centered on the medial axis. 
      inline const std::vector<typename Medial_axis::Vertex_handle>& get_selection(void)const;
  
      //! Reference to the inner approximation as a container of maximal balls centered on the medial axis.
      inline std::vector<typename Medial_axis::Vertex_handle>& get_selection(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::add_options(void)const
      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal methods
      //! @{

    private:

      inline void print_statistics_during_run(std::ostream& out);
      //! @}
    };//end struct T_Space_filling_model_inner_approximation_module

    //Implementation

    template <class ModuleTraits>
    bool T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_cc_enforced = false;

    template <class ModuleTraits>
    int T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_n_selection = -1;

    template <class ModuleTraits>
    int T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_constrained_count = 0;

    template <class ModuleTraits>
    int T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_constrained_n_selection = -1;

    template <class ModuleTraits>
    double T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_s_ratio = -1;

    template <class ModuleTraits>
    double T_Space_filling_model_inner_approximation_module<ModuleTraits>::s_ratio = -1;

    //! \cond INTERNAL_PUBLIC_METHODS

    //! Data attached to a vertex in the triangulation of arrangements (that is a vertex in the medial-axis)
    template <class ModuleTraits>
    struct T_Space_filling_model_inner_approximation_module<ModuleTraits>::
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
    template <class ModuleTraits>
    struct T_Space_filling_model_inner_approximation_module<ModuleTraits>::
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
    template <class ModuleTraits>
    struct T_Space_filling_model_inner_approximation_module<ModuleTraits>::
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

    template<class ModuleTraits>
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    T_Space_filling_model_inner_approximation_module(void)
      : Base(),
	m_volume(-1),
	m_boundary(NULL),
	m_medial_axis(NULL),
	m_greedy_selection(NULL),
	m_constrained_index(Self::s_constrained_count++)
    {
    }

    template<class ModuleTraits>
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    T_Space_filling_model_inner_approximation_module(const Self& other)
      : Base(),
	m_volume(-1),
	m_boundary(NULL),
	m_medial_axis(NULL),
	m_greedy_selection(NULL),
	m_constrained_index(Self::s_constrained_count++)
    {
    }

    template<class ModuleTraits>
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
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

    //! \endcond

    template<class ModuleTraits>
    typename T_Space_filling_model_inner_approximation_module<ModuleTraits>::Union_of_balls_surface_volume_3::Output_kernel::FT&
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_volume(void)
    {
      return this->m_volume;
    }

    template<class ModuleTraits>
    typename T_Space_filling_model_inner_approximation_module<ModuleTraits>::Union_of_balls_boundary_3*&
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_boundary(void)
    {
      return this->m_boundary;
    }

    template<class ModuleTraits>
    const std::vector<typename T_Space_filling_model_inner_approximation_module<ModuleTraits>::Medial_axis::Vertex_handle>&
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_selection(void)const
    {
      return this->m_selection;
    }

    template<class ModuleTraits>
    std::vector<typename T_Space_filling_model_inner_approximation_module<ModuleTraits>::Medial_axis::Vertex_handle>&
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_selection(void)
    {
      return this->m_selection;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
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
      if(this->m_constrained_index > 0 && Self::s_constrained_n_selection > 0)
	for(unsigned j = 0; j < Self::s_constrained_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }
      else if(Self::s_n_selection > 0)
	for(unsigned j = 0; j < Self::s_n_selection &&
	      (*this->m_greedy_selection).number_of_remaining_arrangements() > 0; j++)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    if(verbose)
	      this->print_statistics_during_run(out);
	  }

      else if(Self::s_ratio > 0)
	while((*this->m_greedy_selection).weight_of_selection() / this->m_volume < Self::s_ratio)
	  {
	    this->m_selection.push_back((*this->m_greedy_selection)());
	    this->print_statistics_during_run(out);
	  }

      else if(Self::s_s_ratio > 0)
      	while((double)(*this->m_greedy_selection).size_of_selection() / 
      	      (double)(this->m_boundary->get_alpha_complex().number_of_vertices()) < Self::s_s_ratio)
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

      if(Self::s_cc_enforced)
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

    template<class ModuleTraits>
    bool
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      this->print_statistics_during_run(out);
      out << std::endl;
    }

    template<class ModuleTraits>
    std::string
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_name(void)const
    {
      return "Space_filling_model_coarse_graining";
    }

    template<class ModuleTraits>
    boost::program_options::options_description
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Inner Approximation");
      options.add_options()
	("n-inner-balls",boost::program_options::value<int>(&Self::s_n_selection),"Select balls for inner selection until the input number of balls are selected")
	("r-inner-balls",boost::program_options::value<double>(&Self::s_s_ratio)->default_value(-1, "-1"),"Select balls for inner selection until the input ratio of number of balls is reached")
	("v-inner-balls",boost::program_options::value<double>(&Self::s_ratio)->default_value(-1, "-1"),"Select balls for inner selection until the input ratio of volumes is reached")
	("cc-inner-balls",boost::program_options::bool_switch(&Self::s_cc_enforced)->default_value(false)->implicit_value(true),"Enforce the maximal number of connected components of the inner selection to be identical to the input domain")
	("constraint-n-inner-balls",boost::program_options::value<int>(&Self::s_constrained_n_selection),"Select balls for inner selection until the input number of balls are selected for the constraints");
      return options;
    }

    template<class ModuleTraits>
    bool
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      if(Self::s_n_selection == 0)
	{
	  message = "Error: the number of selected balls inthe inner approximation should be strictely positive";
	  return false;
	}
      if(Self::s_s_ratio > 1)
	{
	  message = "Error: the ratio of selected balls should be in between 0 and 1";
	  return false;
	}
      if(Self::s_ratio > 1)
	{
	  message = "Error: the volume ratio should be in between 0 and 1";
	  return false;
	}
      if((Self::s_ratio >= 0) + (Self::s_s_ratio >= 0) + (Self::s_n_selection >= 0) > 1)
	{
	  message = "Error: only one method is allowed for limiting the number of selected balls";
	  return false;
	}
      if(Self::s_constrained_n_selection == 0)
	{
	  message = "Error: number of selected balls in constraints should be strictely positive.";
	  return false;
	}
      return Base::check_options(message);
    }

    template<class ModuleTraits>
    std::string
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = Base::get_output_prefix();
      std::ostringstream oss;
      if(Self::s_cc_enforced)
	oss << "_cc_inner_balls_";
      if(Self::s_n_selection > 0)
	oss << "_n_inner_balls_" << Self::s_n_selection << "_";
      if(Self::s_s_ratio > 0)
	oss << "_r_inner_balls_" << Self::s_s_ratio << "_";
      if(Self::s_ratio > 0)
	oss << "_v_inner_balls_" << Self::s_ratio << "_";
      if(Self::s_constrained_n_selection > 0)
	oss << "_constraint_n_inner_balls_" << Self::s_constrained_n_selection << "_";
	
      prefix += oss.str();
      return prefix;
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
    report(const std::string& prefix)
    { 
      std::string f_name1 = prefix + "_inner_approximation.txt";
      std::ofstream out1(f_name1.c_str(), Base::get_report_mode());
      for(unsigned i = 0; i < this->m_selection.size(); i++)
	out1 << this->m_selection[i]->get_maximal_sphere().center().x() << " " 
	     << this->m_selection[i]->get_maximal_sphere().center().y() << " " 
	     << this->m_selection[i]->get_maximal_sphere().center().z() << " " 
	     << this->m_selection[i]->get_maximal_sphere().squared_radius() << std::endl;
      out1.close();

      std::string f_name2 = prefix + "_approximations.vmd";
      std::ofstream out2(f_name2.c_str(), Base::get_report_mode());

      SBL::IO::VMD_viewer viewer(out2);
      if(Base::get_report_mode() == std::ios_base::app)
	viewer.set_top_molecule("Inner Approximation");
      else
	viewer.make_new_molecule("Inner Approximation");

      viewer.set_graphics_color("blue");
      viewer.set_graphics_transparent(false);
      
      for(unsigned j = 0; j < this->m_selection.size(); j++)
      	viewer << this->m_selection[j]->get_maximal_sphere();
     
      out2.close();
    }

    template<class ModuleTraits>
    void
    T_Space_filling_model_inner_approximation_module<ModuleTraits>::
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


  }//end namespace Modules
}//end namespace SBL


#endif

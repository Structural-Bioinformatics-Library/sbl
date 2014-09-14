#ifndef _SPACE_FILLING_MODEL_OUTER_APPROXIMATION_MODULE_HPP_
#define _SPACE_FILLING_MODEL_OUTER_APPROXIMATION_MODULE_HPP_

/**
   \file Space_filling_model_outer_approximation_module.hpp

   \brief Module for running the construction of the atom shelling trees of the binding patches of two partners forming a complex.

   \author Tom Dreyfus

*/


#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif


//Mandatory to put this header here for compiling using both CGAL
//mesher and boost dijkstra shortest path
#ifndef _SBL_GT_UNION_OF_BALLS_EPSILON_SAMPLER_3_HPP_
#include <SBL/GT/Union_of_balls_epsilon_sampler_3.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_OUTER_COVER_HPP_
#include "Space_filling_model_coarse_graining_outer_cover.hpp"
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

#ifndef  _SBL_IO_VMD_DRAWER_HPP_
#include <SBL/IO/VMD_drawer.hpp>
#endif

#ifndef  _SBL_IO_REGULAR_TRIANGULATION_3_VMD_DRAW_HPP_
#include <SBL/IO/Regular_triangulation_3_VMD_draw.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class Traits> 
    class T_Space_filling_model_outer_approximation_module;


    /**
       \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_outer_approximation_module,
       Module for running the construction of the atom shelling trees of the binding patches of two input partners,

       } 
    */
    template <class Traits>
    class T_Space_filling_model_outer_approximation_module : public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::T_Space_filling_model_outer_approximation_module<Traits>      Self;

      typedef SBL::Modules::Module_base                                                    Base;

      typedef typename Traits::Alpha_complex                                              Alpha_complex;

      typedef typename Traits::Union_of_balls_boundary_3                                  Union_of_balls_boundary_3;

      typedef typename Alpha_complex::Geom_traits::Kernel                                 AC_kernel;

      //! Sampler of the surface of an union of 3D balls (see \refPackage{Union_of_balls_mesh_3}). 
      typedef SBL::GT::T_Union_of_balls_epsilon_mesh_3<Union_of_balls_boundary_3>         Sampler;
      
      //! Builder of the outer cover of a set of balls from their inner cover.
      typedef T_Space_filling_model_coarse_graining_outer_cover<Alpha_complex>            Outer_approximation_builder;

      //Attributes

    private:

      double            m_epsilon_sampling;


      //input

      Union_of_balls_boundary_3*                m_boundary;

      std::vector<typename AC_kernel::Sphere_3> m_inner_approximation;

      //output

      std::vector<typename AC_kernel::Sphere_3> m_outer_approximation;
      

      //Constructors

    public:

      inline T_Space_filling_model_outer_approximation_module(void);

      inline T_Space_filling_model_outer_approximation_module(const Self& other);

      inline ~T_Space_filling_model_outer_approximation_module(void);


      //Accessors

    public:
  
      inline std::vector<typename AC_kernel::Sphere_3>& get_inner_approximation(void);
  
      inline Union_of_balls_boundary_3*& get_boundary(void);
  
      inline std::vector<typename AC_kernel::Sphere_3>& get_outer_approximation(void);
  
      inline const std::vector<typename AC_kernel::Sphere_3>& get_outer_approximation(void)const;

      //Requirements

    public:

      inline std::string get_name(void)const;

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void statistics(std::ostream& out);

      inline Self* clone(void)const;

      inline bool check_options(std::string& message)const;

      inline void report(const std::string& prefix);

    };//end struct T_Space_filling_model_outer_approximation_module

    //Implementation

    template<class Traits>
    T_Space_filling_model_outer_approximation_module<Traits>::
    T_Space_filling_model_outer_approximation_module(void)
      : Base("Outer Approximation"),
	m_epsilon_sampling(0.1),
	m_boundary(NULL)
    {
      Base::get_options()->add_options()
	("epsilon-sampling",boost::program_options::value<double>(&this->m_epsilon_sampling)->default_value(0.1),"epsilon value for the sampling");
    }

    template<class Traits>
    T_Space_filling_model_outer_approximation_module<Traits>::
    T_Space_filling_model_outer_approximation_module(const Self& other)
      : Base(),
	m_epsilon_sampling(other.m_epsilon_sampling),
	m_boundary(NULL)
    {
    }

    template<class Traits>
    T_Space_filling_model_outer_approximation_module<Traits>::
    ~T_Space_filling_model_outer_approximation_module(void)
    {
    }

    template<class Traits>
    std::vector<typename T_Space_filling_model_outer_approximation_module<Traits>::AC_kernel::Sphere_3>&
    T_Space_filling_model_outer_approximation_module<Traits>::
    get_inner_approximation(void)
    {
      return this->m_inner_approximation;
    }

    template<class Traits>
    typename T_Space_filling_model_outer_approximation_module<Traits>::Union_of_balls_boundary_3*&
    T_Space_filling_model_outer_approximation_module<Traits>::
    get_boundary(void)
    {
      return this->m_boundary;
    }

    template<class Traits>
    std::vector<typename T_Space_filling_model_outer_approximation_module<Traits>::AC_kernel::Sphere_3>&
    T_Space_filling_model_outer_approximation_module<Traits>::
    get_outer_approximation(void)
    {
      return this->m_outer_approximation;
    }

    template<class Traits>
    const std::vector<typename T_Space_filling_model_outer_approximation_module<Traits>::AC_kernel::Sphere_3>&
    T_Space_filling_model_outer_approximation_module<Traits>::
    get_outer_approximation(void)const
    {
      return this->m_outer_approximation;
    }

    template<class Traits>
    std::string
    T_Space_filling_model_outer_approximation_module<Traits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Space_filling_model_outer_approximation_module";
    }

    template<class Traits>
    void
    T_Space_filling_model_outer_approximation_module<Traits>::
    run(bool verbose, std::ostream& out)
    {

      this->m_outer_approximation.clear();

      Sampler sampler;
      std::vector<typename AC_kernel::Sphere_3> input_spheres;
      for(typename Alpha_complex::Finite_vertices_iterator
	    it = this->m_boundary->get_alpha_complex().finite_vertices_begin();
	  it != this->m_boundary->get_alpha_complex().finite_vertices_end(); it++)
	input_spheres.push_back(typename AC_kernel::Sphere_3(it->point().point(), it->point().weight()));

      std::vector<typename AC_kernel::Point_3> sampling;
      sampler(*this->m_boundary, this->m_epsilon_sampling, std::back_inserter(sampling));
  
      Outer_approximation_builder builder;
      builder(this->m_inner_approximation.begin(), this->m_inner_approximation.end(), 
	      sampling.begin(), sampling.end(), 
	      std::back_inserter(this->m_outer_approximation));
    }

    template<class Traits>
    bool
    T_Space_filling_model_outer_approximation_module<Traits>::
    is_runnable(void)const
    {
      return this->m_boundary != NULL && !this->m_inner_approximation.empty();
    }

    template<class Traits>
    void
    T_Space_filling_model_outer_approximation_module<Traits>::
    statistics(std::ostream& out)
    {
    }

    template<class Traits>
    T_Space_filling_model_outer_approximation_module<Traits>*
    T_Space_filling_model_outer_approximation_module<Traits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template<class Traits>
    bool
    T_Space_filling_model_outer_approximation_module<Traits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template<class Traits>
    void
    T_Space_filling_model_outer_approximation_module<Traits>::
    report(const std::string& prefix)
    { 
      boost::regex re("(.*)_(\\d+)_$");
      boost::cmatch matches;
      bool b = boost::regex_match(prefix.c_str(), matches, re);
      assert(b);
      std::string new_prefix(matches[1].first, matches[1].second);
      std::istringstream iss(std::string(matches[2].first, matches[2].second));
      unsigned index;
      iss >> index;
      std::string f_name1 = new_prefix + "__outer_approximation.txt";
      std::ofstream out1(f_name1.c_str(), index == 1 ? std::ios_base::out : std::ios_base::app);
      for(unsigned i = 0; i < this->m_outer_approximation.size(); i++)
	out1 << this->m_outer_approximation[i] << std::endl;
      out1.close();

      std::string f_name2 = new_prefix + "__approximations.vmd";
      std::ofstream out2(f_name2.c_str(), std::ios_base::app);

      SBL::IO::VMD_drawer drawer(out2);
      if(index == 1)
	drawer.make_new_molecule("Outer Approximation");
      else
	drawer.set_top_molecule("Outer Approximation");
      
      drawer.set_graphics_transparent(true);
      drawer.set_graphics_color("green");

      for(unsigned j = 0; j < this->m_outer_approximation.size(); j++)
      	drawer << typename Alpha_complex::Point
	  (typename AC_kernel::Point_3(this->m_outer_approximation[j].center().x(),
				       this->m_outer_approximation[j].center().y(),
				       this->m_outer_approximation[j].center().z()),
	   this->m_outer_approximation[j].squared_radius());
   
      out2.close();
    }


  }

}


#endif

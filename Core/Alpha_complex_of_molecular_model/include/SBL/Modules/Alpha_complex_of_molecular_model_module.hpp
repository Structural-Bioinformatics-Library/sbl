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
#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#define _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_

/**
   \file Alpha_complex_of_molecular_model_module.hpp

   \brief Module building the alpha-complex of an input set of particles.

   \author Frederic Cazals and Tom Dreyfus

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_GT_BETTI_NUMBERS_2_HPP_
#include <SBL/GT/Betti_numbers_2.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_NVP_HPP_
#define _BOOST_SERIALIZATION_NVP_HPP_
#include <boost/serialization/nvp.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Alpha_complex_of_molecular_model_module;

    /**
       \sbl_add_module{Alpha_complex_of_molecular_model, T_Alpha_complex_of_molecular_model_module,
       Module building the alpha-complex of an input set of particles.,
       Module building the alpha-complex of an input set of particles.
       \details It is designed such that the input can be either a
       collection of 3D spheres representing the particles\, or a
       collection of particles with the type derived from
       \sbl_ref_package{ParticleTraits}\, depending on the type of the
       output \sbl_eql{\alpha}-complex:

       \li <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Alpha__shape__3.html">Alpha_shape_3</a>
       or <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Fixed__alpha__shape__3.html">Fixed_alpha_shape_3</a>
       : the input is a collection of particles represented by
       weighted points (<a
       href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html">Weighted_point</a>)\,
       that is a 3D point (the center of a particle represented as a
       3D sphere) with an associated weight (the squared radius of the
       3D sphere).

       \li
       SBL::CSB::T_Alpha_complex_of_molecular_model<\sbl_ref_package{ParticleTraits}>:
       the input is a collection of particles represented by the class
       Particle_base defined in \sbl_ref_package{ParticleTraits}.

       The input collection of particles can be set using the method
       T_Alpha_complex_of_molecular_model_module::get_particles\, that
       return a reference over the container of particles. Note also
       that the 3D triangulation underlying the output
       \sbl_eql{\alpha}-complex can be parametrized using the method
       T_Alpha_complex_of_molecular_model_module::get_triangulation. This
       is particularly useful when an additional radius has to be set
       to all the particles when using the class
       SBL::CSB::T_Alpha_complex_of_molecular_model\, for example in
       the case of the \sbl_ref{def-SAS-model\,solvent accessible model}.
      

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */
    template <class ModuleTraits>
    class T_Alpha_complex_of_molecular_model_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                               Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \brief Representation of the input collection of particles.
      //! \details It could be any of the stl container having the
      //! begin(), end() and size() methods. The value type of the
      //! elements of the container is the particle type and can be
      //! either:
      //! \li <a
      //!     href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html">Weighted_point</a>
      //! \li the Particle_base structure defined in
      //!     \sbl_ref_package{ParticleTraits}.
      typedef typename ModuleTraits::Particles_container        Particles_container;


      //! \brief Representation of the output \sbl_eql{\alpha}-complex.
      //! \details Its type is partially determined by the type of particles:
      //! \li when using <a
      //!     href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html">Weighted_point</a>,
      //!     it should be <a
      //!     href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Alpha__shape__3.html">Alpha_shape_3</a>
      //!     or <a
      //!     href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Fixed__alpha__shape__3.html">Fixed_alpha_shape_3</a>
      //! \li when using the Particle_base structure defined in
      //!     \sbl_ref_package{ParticleTraits}, it should be the class
      //!     SBL::CSB::T_Alpha_complex_of_molecular_model
      typedef typename ModuleTraits::Alpha_complex              Alpha_complex;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! Underlaying triangulation of the \sbl_eql{\alpha}-complex.
      typedef typename Alpha_complex::Triangulation             Triangulation;
      
    private:

      //! Functor computing the Betti numbers of the union of 3D balls from their \sbl_eql{\alpha}-complex.
      typedef SBL::GT::T_Betti_numbers_2<Alpha_complex>         Betti_numbers_2;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Input container of particles.
      Particles_container*                         m_particles;

      //! Underlaying triangulation of the \sbl_eql{\alpha}-complex.
      Triangulation                                m_triangulation;

      //! Output alpha-complex.
      Alpha_complex*                               m_alpha_complex;

      //! Parameter \sbl_eql{\alpha} of the \sbl_eql{\alpha}-complex (default is 0).
      static typename Alpha_complex::FT            s_alpha;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Alpha_complex_of_molecular_model_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Alpha_complex_of_molecular_model_module(const Self& other);

      //! Destructs the \sbl_eql{\alpha}-complex.
      inline ~T_Alpha_complex_of_molecular_model_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to the input particles container.
      inline Particles_container*& get_particles(void);

      //! Reference to the underlying triangulation of the output \sbl_eql{\alpha}-complex.
      inline Triangulation& get_triangulation(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output \sbl_eql{\alpha}-complex.
      inline const Alpha_complex& get_alpha_complex(void)const;

      //! Reference to the output \sbl_eql{\alpha}-complex.
      inline Alpha_complex& get_alpha_complex(void);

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

      inline boost::program_options::options_description add_options(void) override;

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message) const override;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void) const override;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      //! \brief Builds the \sbl_eql{\alpha}-complex from the input triangulation.
      inline void run(Triangulation& T);

      //! \brief Builds the \sbl_eql{\alpha}-complex of the particles in between [begin, end).
      //! \pre There is at least one particle.
      template <class InputIterator>
      inline void run(InputIterator begin, InputIterator end, Triangulation& T);

      //! @}

    };//end class T_Alpha_complex_of_molecular_model_module
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Alpha_complex::FT
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::s_alpha = 0;

    template <class ModuleTraits>
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(void)
      : Base(),
	m_alpha_complex(NULL)
    {
    }

    template <class ModuleTraits>
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(const Self& other)
      : Base(),
	m_particles(other.m_particles),
	m_triangulation(other.m_triangulation),
	m_alpha_complex(other.m_alpha_complex)	
    {
    }
  
    template <class ModuleTraits>
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    ~T_Alpha_complex_of_molecular_model_module(void)
    {
      if(this->m_alpha_complex != NULL) 
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;
    }

    //! \endcond

    template <class ModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Particles_container*&
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_particles(void)
    {
      return this->m_particles;
    }
    
    template <class ModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Triangulation&
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_triangulation(void)
    {
      return this->m_triangulation;
    }

    template <class ModuleTraits>
    const typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Alpha_complex&
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_alpha_complex(void)const
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class ModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Alpha_complex&
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_alpha_complex(void)
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {
      if(this->get_triangulation().number_of_vertices() > 0)
	this->run(this->get_triangulation());
      else
	this->run(this->get_particles()->begin(), this->get_particles()->end(), this->get_triangulation());
    }

    template <class ModuleTraits>
    bool
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_alpha_complex == NULL)
	return;

      std::vector<typename Alpha_complex::Vertex_handle> vertices;
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Edge> edges;
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Facet> facets;
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Cell_handle> cells;
      this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), Alpha_complex::INTERIOR);

      out << "Triangulation: " << std::endl;
      out << "-- number of finite simplices (from vertices to tetrahedra): "
	  << this->m_alpha_complex->number_of_vertices() << " "
	  << this->m_alpha_complex->number_of_finite_edges() << " "
	  << this->m_alpha_complex->number_of_finite_facets() << " "
	  << this->m_alpha_complex->number_of_finite_cells() << std::endl;
      out << "Alpha-complex: " << std::endl;
      out << "-- number of finite simplices (from vertices to tetrahedra): "
	  << vertices.size() << " "
	  << edges.size() << " "
	  << facets.size() << " "
	  << cells.size() << std::endl;

      boost::tuple<unsigned, unsigned, unsigned> 
	Betti = Betti_numbers_2()(*this->m_alpha_complex);
      out << "-- Betti numbers (d=0, 1, 2): "
	  << Betti.get<0>() << " "
	  << Betti.get<1>() << " "
	  << Betti.get<2>() << std::endl;
      out << "-- Euler characteristic: " << ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>()) << std::endl;

    }

    template <class ModuleTraits>
    std::string
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_name(void)const
    {
      return "Alpha_complex_of_molecular_model";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Alpha-complex");
      options.add_options()
	("alpha",
	 boost::program_options::value<typename Alpha_complex::FT>(&Self::s_alpha)->default_value(0, "0"), "alpha value for the alpha-complex");
      return options;
    }

    template <class ModuleTraits>
    bool
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      if(!Base::has_options())
	return "";
      else
	{
	  std::ostringstream oss;
	  oss << Self::s_alpha;
	  std::string alpha = oss.str();
	  std::size_t i = alpha.find_first_of('.');
	  if(i != std::string::npos)
	    alpha = alpha.replace(i, 1, "dot");
	  return "_alpha_"  + alpha + "_";
	}
    }

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      Base::report(prefix);
      std::string f_name = prefix + "_alpha_complex.xml";
      std::ofstream out_xml(f_name.c_str());
      out_xml << std::fixed;
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_xml);

      std::vector<typename Alpha_complex::Vertex_handle> vertices;
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Edge> edges;
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Facet> facets;
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::REGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex::INTERIOR);
      std::vector<typename Alpha_complex::Cell_handle> cells;
      this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), Alpha_complex::INTERIOR);

      int n = this->m_alpha_complex->number_of_vertices();
      *xml << boost::serialization::make_nvp("number_of_vertices_in_triangulation", n);
      n = this->m_alpha_complex->number_of_finite_edges();
      *xml << boost::serialization::make_nvp("number_of_edges_in_triangulation", n);
      n = this->m_alpha_complex->number_of_finite_facets();
      *xml << boost::serialization::make_nvp("number_of_triangles_in_triangulation", n);
      n = this->m_alpha_complex->number_of_finite_cells();
      *xml << boost::serialization::make_nvp("number_of_tetrahedra_in_triangulation", n);

      n = vertices.size();
      *xml << boost::serialization::make_nvp("number_of_vertices_in_alpha_complex", n);
      n = edges.size();
      *xml << boost::serialization::make_nvp("number_of_edges_in_alpha_complex", n);
      n = facets.size();
      *xml << boost::serialization::make_nvp("number_of_triangles_in_alpha_complex", n);
      n = cells.size();
      *xml << boost::serialization::make_nvp("number_of_tetrahedra_in_alpha_complex", n);
      

      boost::tuple<unsigned, unsigned, unsigned> 
	Betti = Betti_numbers_2()(*this->m_alpha_complex);
      n = Betti.get<0>();
      *xml << boost::serialization::make_nvp("Betti_number_0", n);
      n = Betti.get<1>();
      *xml << boost::serialization::make_nvp("Betti_number_1", n);
      n = Betti.get<2>();
      *xml << boost::serialization::make_nvp("Betti_number_2", n);
      n = ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>());
      *xml << boost::serialization::make_nvp("Euler_characteristic", n);

      delete xml;
      out_xml.close();
    }

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    run(Triangulation& T)
    {
      if(this->m_alpha_complex != NULL)
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;

      this->m_alpha_complex = new Alpha_complex(T, Self::s_alpha);
    }

    template <class ModuleTraits>
    template <class InputIterator>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
      run(InputIterator begin, InputIterator end, Triangulation& T)
    {
      T.insert(begin, end);
      this->run(T);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

#ifndef _ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#define _ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_

/**
   \file Alpha_complex_of_molecular_model_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _SBL_CSB_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_GT_BETTI_NUMBERS_2_HPP_
#include <SBL/GT/Betti_numbers_2.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Alpha_complex_of_molecular_model_module;

    /**
       \addPackageComponent{Alpha_complex_of_molecular_model, T_Alpha_complex_of_molecular_model_module,
       Application's module for building the alpha-complex of a molecular model.,

       \details

       Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET\, the \eql{\alpha}-complex of these
       spheres is computed\, as described in the CGAL
       documentation. When using \vorlumeEP\, the class
       SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>
       is used instead\, allowing to represent each particle with a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Alpha_complex_of_molecular_model} user's manual).
       }
    */
    template <class ModuleTraits>
    class T_Alpha_complex_of_molecular_model_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                               Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complpex of a molecular model.
      typedef typename ModuleTraits::Alpha_complex              Alpha_complex;

      typedef typename ModuleTraits::Particles_container        Particles_container;
      
      //! @}
      //! \name Internal Types
      //! @{

    private:

      //! Underlaying triangulation of the alpha-complex.
      typedef typename Alpha_complex::Triangulation                             Triangulation;

      //! Functor computing the Betti numbers of the union of 3D balls.
      typedef SBL::GT::T_Betti_numbers_2<Alpha_complex>                         Betti_numbers_2;

      //! \name Attributes
      //! @{

    private:

      //! Output alpha-complex
      Alpha_complex*                               m_alpha_complex;

      typename Alpha_complex::FT                   m_alpha;

      Triangulation                                m_triangulation;

      //!Input particles
      Particles_container                          m_particles;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Alpha_complex_of_molecular_model_module(void);
  
      //! Constructs the module.
      inline T_Alpha_complex_of_molecular_model_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Alpha_complex_of_molecular_model_module(void);
      //! \endcond

      inline Self* clone(void)const;

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Access to the particles iterator.
      inline Particles_container& get_particles(void);

      //! Access to the triangulation under the alpha-complex.
      inline Triangulation& get_triangulation(void);




      //! Const access to the alpha-complex.
      inline const Alpha_complex& get_alpha_complex(void)const;

      //! Access to the alpha-complex.
      inline Alpha_complex& get_alpha_complex(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const;

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline bool is_runnable(void)const;

      //! \brief Run the module by building the alpha-complex from an existing triangulation.
      inline void run(Triangulation& T);

      //! \brief Run the module by building the alpha-complex of the input particles.
      //! \pre There is at least one particle.
      template <class InputIterator>
      inline void run(InputIterator begin, InputIterator end, Triangulation& T);

      inline void run(bool verbose, std::ostream& out);

      inline void reset(void);

      //! @}

    };//end class T_Alpha_complex_of_molecular_model_module
  
    //Implementation

    template <class ModuleTraits>
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(void)
      : Base("Alpha-complex"),
	m_alpha_complex(NULL),
	m_alpha(0)
    {
      this->get_options()->add_options()
	("alpha",
	 boost::program_options::value<typename Alpha_complex::FT>(&this->m_alpha)->default_value(0), "alpha value for the alpha-complex");
    }

    template <class ModuleTraits>
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(const Self& other)
      : Base(),
	m_alpha_complex(NULL),
	m_alpha(((Self&)other).m_alpha),
	m_triangulation(),
	m_particles()
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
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
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>*
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<ModuleTraits>::Particles_container&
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
    std::string
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_name(void)const
    {
      return "Alpha_complex_of_molecular_model";
    }

    template <class ModuleTraits>
    std::string
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      if(Base::get_options() == NULL)
	return "";
      else
	{
	  std::ostringstream oss;
	  oss << this->m_alpha;
	  std::string alpha = oss.str();
	  int i = alpha.find_first_of('.');
	  if(i != std::string::npos)
	    alpha = alpha.replace(i, 1, "_dot_");
	  return "_alpha_"  + alpha + "_";
	}
    }

    template <class ModuleTraits>
    bool
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_triangulation.number_of_vertices() > 0 || !this->m_particles.empty();
    }

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    run(Triangulation& T)
    {
      if(this->m_alpha_complex != NULL)
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;

      this->m_alpha_complex = new Alpha_complex(T, this->m_alpha);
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

    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      if(this->get_triangulation().number_of_vertices() > 0)
	this->run(this->get_triangulation());
      else
	this->run(this->get_particles().begin(), this->get_particles().end(), this->get_triangulation());
    }


    template <class ModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    reset(void)
    {
      this->m_triangulation.clear();
      this->m_particles.clear();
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
    void
    T_Alpha_complex_of_molecular_model_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

#ifndef _ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#define _ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_

/**
   \file Alpha_complex_of_molecular_model_module.hpp

   \brief Application's module for building the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_GT_BETTI_NUMBERS_3_HPP_
#include <SBL/GT/Betti_numbers_3.hpp>
#endif

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class AlphaComplexOfMolecularModelTraits> class T_Alpha_complex_of_molecular_model_module;

    /**
       \addPackageComponent{Alpha_complex_of_molecular_model, T_Alpha_complex_of_molecular_model_module,
       Application's module for building the alpha-complex of a molecular model.,


       \tparam AlphaComplexOfMolecularModelTraits Traits class for the module (see \refUserManual{Alpha_complex_of_molecular_model} user's manual).

       }
    */
    template <class AlphaComplexOfMolecularModelTraits>
    class T_Alpha_complex_of_molecular_model_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits> Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complpex of a molecular model.
      typedef typename AlphaComplexOfMolecularModelTraits::Alpha_complex                Alpha_complex;

      //! @}
      //! \name Internal Types
      //! @{

    private:

      //! Underlaying triangulation of the alpha-complex.
      typedef typename Alpha_complex::Triangulation                                     Triangulation;

      //! Functor computing the Betti numbers of the union of 3D balls.
      typedef SBL::GT::T_Betti_numbers_3<Alpha_complex>                                 Betti_numbers_3;

      //! \name Attributes
      //! @{

    private:

      //! Output alpha-complex
      Alpha_complex*                              m_alpha_complex;

      typename Alpha_complex::FT                  m_alpha;

      boost::program_options::options_description m_description;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Alpha_complex_of_molecular_model_module(void);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Alpha_complex_of_molecular_model_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the alpha-complex.
      inline const Alpha_complex& get_alpha_complex(void)const;

      //! Access to the alpha-complex.
      inline Alpha_complex& get_alpha_complex(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Const access to the options' description of the module.
      inline const boost::program_options::options_description& get_options(void)const;

      //! Access to the options' description of the module.
      inline boost::program_options::options_description& get_options(void);

      inline std::string get_output_prefix(void)const;

      //! Check that the input options' values are coherent.
      inline bool check_options(std::string& message)const;

      //! \brief Run the module by building the alpha-complex of the input particles, the radius of each particle being increased with added_radius.
      //! \pre There is at least one particle.
      //! \pre added_radius >= 0.
      template <class InputIterator>
      inline void run(InputIterator begin, InputIterator end, const typename Alpha_complex::FT& added_radius = 0.);

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out)const;

      //! Report the alpha-complex in an output file.
      inline void report(std::ostream& out)const;

      //! @}

    };//end class T_Alpha_complex_of_molecular_model_module
  
    //Implementation

    template <class AlphaComplexOfMolecularModelTraits>
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    T_Alpha_complex_of_molecular_model_module(void)
      : m_description("Alpha-complex"),
	m_alpha_complex(NULL),
	m_alpha(0)
    {
      this->m_description.add_options()
	("a,alpha",
	 boost::program_options::value<double>(&this->m_alpha)->default_value(0.), "alpha value for the alpha-complex");
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class AlphaComplexOfMolecularModelTraits>
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    ~T_Alpha_complex_of_molecular_model_module(void)
    {
      if(this->m_alpha_complex != NULL) 
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;
    }
    //! \endcond

    template <class AlphaComplexOfMolecularModelTraits>
    const typename T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::Alpha_complex&
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    get_alpha_complex(void)const
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class AlphaComplexOfMolecularModelTraits>
    typename T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::Alpha_complex&
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    get_alpha_complex(void)
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class AlphaComplexOfMolecularModelTraits>
    const boost::program_options::options_description& 
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    get_options(void)const
    {
      return this->m_description;
    }

    template <class AlphaComplexOfMolecularModelTraits>
    boost::program_options::options_description& 
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    get_options(void)
    {
      return this->m_description;
    }

    template <class AlphaComplexOfMolecularModelTraits>
    std::string
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    get_output_prefix(void)const
    {
      std::ostringstream oss;
      oss << this->m_alpha;
      std::string alpha = oss.str();
      int i = alpha.find_first_of('.');
      if(i != std::string::npos)
	alpha = alpha.replace(i, 1, "_dot_");
      return "_alpha_"  + alpha + "_";
    }

    template <class AlphaComplexOfMolecularModelTraits>
    bool
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class AlphaComplexOfMolecularModelTraits>
    template <class InputIterator>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    run(InputIterator begin, InputIterator end, const typename Alpha_complex::FT& added_radius)
    {
      assert(std::distance(begin, end) > 0);
      assert(added_radius >= 0);

      if(this->m_alpha_complex != NULL)
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;

      Triangulation T;
      for(InputIterator it = begin; it != end; it++)
	T.insert(*it, added_radius);
      this->m_alpha_complex = new Alpha_complex(T, this->m_alpha);
    }


    template <class AlphaComplexOfMolecularModelTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    statistics(std::ostream& out)const
    {
      out << "Computing statistics on the alpha-complex..."<< std::endl;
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

      out << "-- number of finite simplices in the triangulation (from vertices to tetrahedra): "
	  << this->m_alpha_complex->number_of_vertices() << " "
	  << this->m_alpha_complex->number_of_finite_edges() << " "
	  << this->m_alpha_complex->number_of_finite_facets() << " "
	  << this->m_alpha_complex->number_of_finite_cells() << std::endl;
      out << "-- number of finite simplices in the alpha-complex (from vertices to tetrahedra): "
	  << vertices.size() << " "
	  << edges.size() << " "
	  << facets.size() << " "
	  << cells.size() << std::endl;

      boost::tuple<unsigned, unsigned, unsigned> 
	Betti = Betti_numbers_3()(*this->m_alpha_complex);
      out << "-- alpha-complex, Betti numbers (d=0, 1, 2): "
	  << Betti.get<0>() << " "
	  << Betti.get<1>() << " "
	  << Betti.get<2>() << std::endl;
      out << "-- alpha-complex, Euler characteristic: " << ((int)Betti.get<0>() - (int)Betti.get<1>() + (int)Betti.get<2>()) << std::endl;

    }

    template <class AlphaComplexOfMolecularModelTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelTraits>::
    report(std::ostream& out)const
    {
      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

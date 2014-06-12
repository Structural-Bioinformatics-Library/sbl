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
    template <class AlphaComplexOfMolecularModelModuleTraits> class T_Alpha_complex_of_molecular_model_module;

    /**
       \addPackageComponent{Alpha_complex_of_molecular_model, T_Alpha_complex_of_molecular_model_module,
       Application's module for building the alpha-complex of a molecular model.,

       Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET, the \eql{\alpha}-complex of these
       spheres is computed, as described in the CGAL
       documentation. When using \vorlumeEP, the class
       SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>
       is used instead, allowing to represent each particle with a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam AlphaComplexOfMolecularModelModuleTraits Traits class for the module (see \refUserManual{Alpha_complex_of_molecular_model} user's manual).

       }
    */
    template <class AlphaComplexOfMolecularModelModuleTraits>
    class T_Alpha_complex_of_molecular_model_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:

      typedef T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits> Self;

      typedef SBL::Modules::Application_module_base                                               Base;

      struct Module_input_base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complpex of a molecular model.
      typedef typename AlphaComplexOfMolecularModelModuleTraits::Alpha_complex_of_molecular_model              Alpha_complex_of_molecular_model;

      typedef typename AlphaComplexOfMolecularModelModuleTraits:: template
      Alpha_complex_of_molecular_model_module_input<Module_input_base>                                         Module_input;

      //! @}
      //! \name Internal Types
      //! @{

    private:

      //! Underlaying triangulation of the alpha-complex.
      typedef typename Alpha_complex_of_molecular_model::Triangulation                             Triangulation;

      //! Functor computing the Betti numbers of the union of 3D balls.
      typedef SBL::GT::T_Betti_numbers_3<Alpha_complex_of_molecular_model>                         Betti_numbers_3;

      //! \name Attributes
      //! @{

    private:

      //! Output alpha-complex
      Alpha_complex_of_molecular_model*                               m_alpha_complex;

      typename Alpha_complex_of_molecular_model::FT                   m_alpha;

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

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the alpha-complex.
      inline const Alpha_complex_of_molecular_model& get_alpha_complex(void)const;

      //! Access to the alpha-complex.
      inline Alpha_complex_of_molecular_model& get_alpha_complex(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      //! \brief Run the module by building the alpha-complex from an existing triangulation.
      inline void run(Triangulation& T);

      //! \brief Run the module by building the alpha-complex of the input particles, the radius of each particle being increased with added_radius.
      //! \pre There is at least one particle.
      //! \pre added_radius >= 0.
      template <class InputIterator>
      inline void run(InputIterator begin, InputIterator end,
		      const typename Alpha_complex_of_molecular_model::FT& added_radius);

      //THIS AS TO MOVE IN THE BUILD
      // //! \brief Run the module by building the alpha-complex of the input particles, the radius of each particle being increased with added_radius.
      // //! \pre There is at least one particle.
      // //! \pre added_radius >= 0.
      // template <class InputIterator, class PartnerClassifier>
      // inline void run(InputIterator begin, InputIterator end, const PartnerClassifier& partner_classifier, 
      // 		      const typename Alpha_complex_of_molecular_model::FT& added_radius = 0.);

      inline void run(typename Base::Module_input* input);

      //! @}

    };//end class T_Alpha_complex_of_molecular_model_module
  
    //Implementation

    template <class AlphaComplexOfMolecularModelModuleTraits>
    struct T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
      Module_input_base : public T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::Base::Module_input
    {

      Triangulation*    triangulation;   

      std::vector<typename Alpha_complex_of_molecular_model::Alpha_complex_of_molecular_model_traits::Particle_traits::Atom> particles;

      typename Alpha_complex_of_molecular_model::FT                added_radius;

      Module_input_base(void)
	: triangulation(NULL)
      {
      }

    };//end struct Module_input_base

    template <class AlphaComplexOfMolecularModelModuleTraits>
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(void)
      : Base("Alpha-complex"),
	m_alpha_complex(NULL),
	m_alpha(0)
    {
      this->get_options()->add_options()
	("alpha",
	 boost::program_options::value<double>(&this->m_alpha)->default_value(0.), "alpha value for the alpha-complex");
    }

    template <class AlphaComplexOfMolecularModelModuleTraits>
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    T_Alpha_complex_of_molecular_model_module(const Self& other)
      : Base(),
	m_alpha_complex(NULL),
	m_alpha(other.m_alpha)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class AlphaComplexOfMolecularModelModuleTraits>
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    ~T_Alpha_complex_of_molecular_model_module(void)
    {
      if(this->m_alpha_complex != NULL) 
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;
    }
    //! \endcond

    template <class AlphaComplexOfMolecularModelModuleTraits>
    const typename T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::Alpha_complex_of_molecular_model&
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    get_alpha_complex(void)const
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class AlphaComplexOfMolecularModelModuleTraits>
    typename T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::Alpha_complex_of_molecular_model&
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    get_alpha_complex(void)
    {
      assert(this->m_alpha_complex != NULL);
      return *this->m_alpha_complex;
    }

    template <class AlphaComplexOfMolecularModelModuleTraits>
    std::string
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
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

    template <class AlphaComplexOfMolecularModelModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    run(Triangulation& T)
    {
      if(this->m_alpha_complex != NULL)
	delete this->m_alpha_complex;
      this->m_alpha_complex = NULL;

      this->m_alpha_complex = new Alpha_complex_of_molecular_model(T, this->m_alpha);
    }

    template <class AlphaComplexOfMolecularModelModuleTraits>
    template <class InputIterator>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    run(InputIterator begin, InputIterator end, 
	const typename Alpha_complex_of_molecular_model::FT& added_radius)
    {
      assert(std::distance(begin, end) > 0);
      assert(added_radius >= 0);

      Triangulation T;
      for(InputIterator it = begin; it != end; it++)
	T.insert(*it, added_radius);
      this->run(T);
    }

    // template <class AlphaComplexOfMolecularModelModuleTraits>
    // template <class InputIterator, class PartnerClassifier>
    // void
    // T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    // run(InputIterator begin, InputIterator end, const PartnerClassifier& partner_classifier,
    // 	const typename Alpha_complex_of_molecular_model::FT& added_radius)
    // {
    //   assert(std::distance(begin, end) > 0);
    //   assert(added_radius >= 0);

    //   Triangulation T;
    //   for(InputIterator it = begin; it != end; it++)
    // 	{
    // 	  typename Triangulation::Vertex_handle v = T.insert(*it, added_radius);
    // 	  bool b = v->set_system_label(partner_classifier);
    // 	  if(!b)
    // 	    T.remove(v);
    // 	}
    //   this->run(T);

    // }

    template <class AlphaComplexOfMolecularModelModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    run(typename Base::Module_input* input)
    {
      assert(input != NULL);

      Module_input* input_spe = (Module_input*)input;
      if(input_spe->triangulation != NULL)
	this->run(*input_spe->triangulation);
      else
	this->run(input_spe->particles.begin(), input_spe->particles.end(), input_spe->added_radius);
    }


    template <class AlphaComplexOfMolecularModelModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_alpha_complex == NULL)
	return;

      out << "Statistics on the alpha-complex..."<< std::endl;
      std::vector<typename Alpha_complex_of_molecular_model::Vertex_handle> vertices;
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex_of_molecular_model::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex_of_molecular_model::REGULAR);
      this->m_alpha_complex->get_alpha_shape_vertices(std::back_inserter(vertices), Alpha_complex_of_molecular_model::INTERIOR);
      std::vector<typename Alpha_complex_of_molecular_model::Edge> edges;
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex_of_molecular_model::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex_of_molecular_model::REGULAR);
      this->m_alpha_complex->get_alpha_shape_edges(std::back_inserter(edges), Alpha_complex_of_molecular_model::INTERIOR);
      std::vector<typename Alpha_complex_of_molecular_model::Facet> facets;
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex_of_molecular_model::SINGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex_of_molecular_model::REGULAR);
      this->m_alpha_complex->get_alpha_shape_facets(std::back_inserter(facets), Alpha_complex_of_molecular_model::INTERIOR);
      std::vector<typename Alpha_complex_of_molecular_model::Cell_handle> cells;
      this->m_alpha_complex->get_alpha_shape_cells(std::back_inserter(cells), Alpha_complex_of_molecular_model::INTERIOR);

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

    template <class AlphaComplexOfMolecularModelModuleTraits>
    void
    T_Alpha_complex_of_molecular_model_module<AlphaComplexOfMolecularModelModuleTraits>::
    report(const std::string& prefix)
    {
      //nothing to report for the moment
      assert(false);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

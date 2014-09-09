#ifndef _BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_
#define _BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_

/**
   \file Buried_surface_area_without_label_module.hpp

   \brief Application's module for building the buried surface areas from the alpha-complex of a molecular model

   \author Tom Dreyfus
 */

#ifndef _SBL_CSB_BURIED_SURFACE_AREA_HPP_
#include <SBL/CSB/Buried_surface_area.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Buried_surface_area_without_label_module;

    /**
       \addModule{Buried_surface_area, T_Buried_surface_area_without_label_module,
       Application's module for building the alpha-complex of a molecular model.,

       \details Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET\, the \eql{\alpha}-complex of these
       spheres is computed\, as described in the CGAL
       documentation. When using \vorlumeEP\, the class
       SBL::CSB::T_Buried_surface_area<\refPackage{ParticleTraits}>
       is used instead\, allowing to represent each particle without a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Buried_surface_area} user's manual).

       \tparam ModuleInput should define get_alpha_complex
       }
    */
    template <class ModuleTraits>
    class T_Buried_surface_area_without_label_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Buried_surface_area_without_label_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                               Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complpex of a molecular model.
      typedef typename ModuleTraits::Alpha_complex              Alpha_complex;

      typedef typename ModuleTraits::Is_in_partner              Is_in_partner;

      //! @}
      //! \name Internal Types
      //! @{

    public:

      typedef SBL::CSB::T_Buried_surface_area_without_label
      <typename Alpha_complex::Alpha_complex_of_molecular_model_traits::Particle_traits>                   Buried_surface_area;

      //! \name Attributes
      //! @{

    private:

      Is_in_partner        m_is_in_partner;

      //! Input
      Alpha_complex*       m_alpha_complex;

      //! Output bsa
      Buried_surface_area* m_buried_surface_area;

      bool                 m_is_cloned;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Buried_surface_area_without_label_module(void);
  
      //! Constructs the module.
      inline T_Buried_surface_area_without_label_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Buried_surface_area_without_label_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      inline Is_in_partner& get_is_in_partner(void);

      //! Const access to the alpha-complex.
      inline Alpha_complex*& get_alpha_complex(void);

      //! Const access to the alpha-complex.
      inline const Buried_surface_area& get_buried_surface_area(void)const;

      //! Access to the alpha-complex.
      inline Buried_surface_area& get_buried_surface_area(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_name(void)const {return "SBL::Modules::T_Buried_surface_area_without_label_module";}

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline void run(bool verbose, std::ostream& out);

      inline bool is_runnable(void)const;

      inline void reset(void);

      inline Self* clone(void)const;

      //! @}

    };//end class T_Buried_surface_area_without_label_module
  
    //Implementation

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    T_Buried_surface_area_without_label_module(void)
      : Base("Buried Surface Area"),
	m_buried_surface_area(NULL),
	m_is_cloned(false)
    {
      // this->get_options()->add_options()
      //  	("bsa-intervals",
      //  	 boost::program_options::value<bool>(&this->m_alpha)->default_value(0.), "alpha value for the alpha-complex");
    }

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    T_Buried_surface_area_without_label_module(const Self& other)
      : Base(),
	m_alpha_complex(other.m_alpha_complex),
	m_buried_surface_area(other.m_buried_surface_area),
	m_is_cloned(true)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    ~T_Buried_surface_area_without_label_module(void)
    {
      if(!this->m_is_cloned && this->m_buried_surface_area != NULL) 
	delete this->m_buried_surface_area;
      this->m_buried_surface_area = NULL;
    }
    //! \endcond

    template <class ModuleTraits>
    typename T_Buried_surface_area_without_label_module<ModuleTraits>::Is_in_partner&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_is_in_partner(void)
    {
      return this->m_is_in_partner;
    }

    template <class ModuleTraits>
    typename T_Buried_surface_area_without_label_module<ModuleTraits>::Alpha_complex*&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_alpha_complex(void)
    {
      return this->m_alpha_complex;
    }

    template <class ModuleTraits>
    const typename T_Buried_surface_area_without_label_module<ModuleTraits>::Buried_surface_area&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_buried_surface_area(void)const
    {
      assert(this->m_buried_surface_area != NULL);
      return *this->m_buried_surface_area;
    }

    template <class ModuleTraits>
    typename T_Buried_surface_area_without_label_module<ModuleTraits>::Buried_surface_area&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_buried_surface_area(void)
    {
      assert(this->m_buried_surface_area != NULL);
      return *this->m_buried_surface_area;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      if(this->m_buried_surface_area == NULL)
	this->m_buried_surface_area = new Buried_surface_area(*this->get_alpha_complex());
    }


    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Buried Surface Area in squared Angstrom: " << (*this->m_buried_surface_area)(this->m_is_in_partner) << std::endl;
    }

    template <class ModuleTraits>
    bool
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_alpha_complex != NULL;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    reset(void)
    {
      this->m_alpha_complex = NULL;
    }

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>*
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

  }//end namespace Modules

}//end namespace SBL

#endif

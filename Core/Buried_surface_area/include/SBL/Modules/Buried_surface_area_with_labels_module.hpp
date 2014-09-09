#ifndef _BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_
#define _BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_

/**
   \file Buried_surface_area_with_labels_module.hpp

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
    class T_Buried_surface_area_with_labels_module;

    /**
       \addModule{Buried_surface_area, T_Buried_surface_area_with_labels_module,
       Application's module for building the alpha-complex of a molecular model.,
       \details

       Builds the alpha-complex of the input 3D balls.

       When using \vorlumeET\, the \eql{\alpha}-complex of these
       spheres is computed\, as described in the CGAL
       documentation. When using \vorlumeEP\, the class
       SBL::CSB::T_Buried_surface_area<\refPackage{ParticleTraits}>
       is used instead\, allowing to represent each particle with a
       vertex of the \eql{\alpha}-complex. The
       \refPackage{ParticleTraits} concept defines the base data
       structure for representing a particle.

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Buried_surface_area} user's manual).

       \tparam ModuleInput should define get_alpha_complex
       }
    */
    template <class ModuleTraits>
    class T_Buried_surface_area_with_labels_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Buried_surface_area_with_labels_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                               Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Model of the alpha-complpex of a molecular model.
      typedef typename ModuleTraits::Alpha_complex              Alpha_complex;

      //! @}
      //! \name Internal Types
      //! @{

    public:

      typedef SBL::CSB::T_Buried_surface_area_with_labels
      <typename Alpha_complex::Alpha_complex_of_molecular_model_traits::Particle_traits>                          Buried_surface_area;

    private:

      typedef typename Buried_surface_area::Molecular_structure_traits::Partner_labels_forest              Partner_labels_forest;

      typedef typename Buried_surface_area::Molecular_structure_traits::Partner_labels_traits              Partner_labels_traits;

      //! \name Attributes
      //! @{

    private:

      //! Input
      Alpha_complex*       m_alpha_complex;

      //! Output bsa
      Buried_surface_area* m_buried_surface_area;

      //! For iterating over the partners
      Partner_labels_forest m_partners_forest;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Buried_surface_area_with_labels_module(void);
  
      //! Constructs the module.
      inline T_Buried_surface_area_with_labels_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Buried_surface_area_with_labels_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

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

      inline std::string get_name(void)const;

      inline Self* clone(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      inline bool is_runnable(void)const;

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      inline void run(bool verbose, std::ostream& out);

      inline void reset(void);

      //! @}

    };//end class T_Buried_surface_area_with_labels_module
  
    //Implementation

    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    T_Buried_surface_area_with_labels_module(void)
      : Base("Buried Surface Area"),
	m_buried_surface_area(NULL)
    {
      // this->get_options()->add_options()
      //  	("bsa-intervals",
      //  	 boost::program_options::value<bool>(&this->m_alpha)->default_value(0.), "alpha value for the alpha-complex");
    }

    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    T_Buried_surface_area_with_labels_module(const Self& other)
      : Base(),
	m_alpha_complex(NULL),
	m_buried_surface_area(NULL)
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    ~T_Buried_surface_area_with_labels_module(void)
    {
      if(this->m_buried_surface_area != NULL) 
	delete this->m_buried_surface_area;
      this->m_buried_surface_area = NULL;
    }
    //! \endcond

    template <class ModuleTraits>
    typename T_Buried_surface_area_with_labels_module<ModuleTraits>::Alpha_complex*&
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_alpha_complex(void)
    {
      return this->m_alpha_complex;
    }

    template <class ModuleTraits>
    const typename T_Buried_surface_area_with_labels_module<ModuleTraits>::Buried_surface_area&
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_buried_surface_area(void)const
    {
      assert(this->m_buried_surface_area != NULL);
      return *this->m_buried_surface_area;
    }

    template <class ModuleTraits>
    typename T_Buried_surface_area_with_labels_module<ModuleTraits>::Buried_surface_area&
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_buried_surface_area(void)
    {
      assert(this->m_buried_surface_area != NULL);
      return *this->m_buried_surface_area;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      if(this->m_buried_surface_area != NULL)
	delete this->m_buried_surface_area;
      this->m_buried_surface_area = new Buried_surface_area(*this->get_alpha_complex());
    }

    template <class ModuleTraits>
    std::string
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Buried_surface_area_with_labels_module";
    }

    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>*
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_buried_surface_area == NULL)
	return;
      
      out << "Buried Surface Areas for each partner (in squared Angstrom): " << std::endl;
      for(typename Partner_labels_forest::Labels_iterator 
	    it = this->m_partners_forest.labels_begin(); it != this->m_partners_forest.labels_end(); it++)
	out << Partner_labels_traits::to_string(*it) << ": " << (*this->m_buried_surface_area)(*it) << std::endl;

    }

    template <class ModuleTraits>
    bool
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_alpha_complex != NULL;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_buried_surface_area.xml").c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

      for(typename Partner_labels_forest::Labels_iterator 
	    it = this->m_partners_forest.labels_begin(); it != this->m_partners_forest.labels_end(); it++)
	{
	  double d = CGAL::to_double((*this->m_buried_surface_area)(*it));
	  *xml & boost::serialization::make_nvp(Partner_labels_traits::to_string(*it).c_str(), d);
	}

      delete xml;
      out.close();
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    reset(void)
    {
      this->m_alpha_complex = NULL;
    }

  }//end namespace Modules

}//end namespace SBL

#endif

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
#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_
#define _SBL_MODULES_BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_

/**
   \file Buried_surface_area_without_label_module.hpp

   \brief Module building the buried surface area of a partner from the alpha-complex of a molecular model.

   \author Frederic Cazals and Tom Dreyfus
   \details 
   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :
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
       Module building the buried surface area of a partner from the alpha-complex of a molecular model.,

       \details It builds from an input \eql{\alpha}-complex of type
       SBL::Modules::T_Buried_surface_area_without_label_module::Alpha_complex\,
       an object of type
       SBL::Modules::T_Buried_surface_area_without_label_module::Buried_surface_area:
       it is a functor that returns the buried surface area of the
       input \eql{\alpha}-complex restricted to a partner defined by
       an input predicate of type
       SBL::Modules::T_Buried_surface_area_without_label_module::Is_in_partner. This
       predicate simply checks that an input particle is in the
       requested partner. Note that contrarily to the module
       SBL::Modules::T_Buried_surface_area_with_labels_module\, this
       module computes the buried surface area of only one partner.

       The input \eql{\alpha}-complex can be set using the method
       SBL::Modules::T_Buried_surface_area_without_label_module::get_alpha_complex\,
       that returns a reference over a pointer on the input
       \eql{\alpha}-complex.

       The input partner's predicate be set using the method
       SBL::Modules::T_Buried_surface_area_without_label_module::get_is_in_partner\,
       that returns a reference over a pointer on the input predicate.

       The built functor for computing the buried surfacve area is
       accessible with the method
       SBL::Modules::T_Buried_surface_area_without_label_module::get_buried_surface_area.

       \tparam ModuleTraits Traits class defining the types SBL::Modules::T_Buried_surface_area_without_label_module::Alpha_complex and SBL::Modules::T_Buried_surface_area_without_label_module::Is_in_partner.

       }
    */
    template <class ModuleTraits>
    class T_Buried_surface_area_without_label_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Buried_surface_area_without_label_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
      typedef typename ModuleTraits::Alpha_complex                     Alpha_complex;

      //! Predicate checking that an input particle is in a given partner.
      typedef typename ModuleTraits::Is_in_partner                     Is_in_partner;

      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Buried_surface_area_without_label
      typedef SBL::CSB::T_Buried_surface_area_without_label
      <typename Alpha_complex::Alpha_complex_of_molecular_model_traits::Particle_traits>  Buried_surface_area;

      //! \name Attributes
      //! @{

    private:

      //! Input \eql{\alpha}-complex.
      Alpha_complex*       m_alpha_complex;

      //! Predicate checking that an input particled is in a given partner.
      Is_in_partner        m_is_in_partner;

      //! Output buried surface area functor.
      Buried_surface_area* m_buried_surface_area;

      //! Parameter checking that the output number type is interval.
      bool                 m_is_interval;

      //! Tag checking that this object was cloned (used in the destructor)
      bool                 m_is_cloned;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Buried_surface_area_without_label_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Buried_surface_area_without_label_module(const Self& other);

      //! Deletes the output functor if this is not a clone.
      inline ~T_Buried_surface_area_without_label_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input \eql{\alpha}-complex.
      inline Alpha_complex*& get_alpha_complex(void);

      //! Reference to the input predicate.
      inline Is_in_partner& get_is_in_partner(void);

      //! @}
      //! \name Output Accessors
      //! @{
    
    public:

      //! Const reference to the output buried surface area functor.
      inline const Buried_surface_area& get_buried_surface_area(void)const;

      //! Reference to the output buried surface area functor.
      inline Buried_surface_area& get_buried_surface_area(void);

      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::get_options(void)const
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Module_base::get_options(void)
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::Modules::Module_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}

    };//end class T_Buried_surface_area_without_label_module
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    T_Buried_surface_area_without_label_module(void)
      : Base("Buried Surface Area"),
	m_buried_surface_area(NULL),
	m_is_interval(false),
	m_is_cloned(false)
    {
      this->get_options()->add_options()
	("bsa-intervals",
	 boost::program_options::value<bool>(&this->m_is_interval)->default_value(false)->implicit_value(true), "The BSA is returned as an interval");
    }

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    T_Buried_surface_area_without_label_module(const Self& other)
      : Base(),
	m_alpha_complex(other.m_alpha_complex),
	m_buried_surface_area(other.m_buried_surface_area),
	m_is_interval(other.m_is_interval),
	m_is_cloned(true)
    {
    }
  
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
    typename T_Buried_surface_area_without_label_module<ModuleTraits>::Alpha_complex*&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_alpha_complex(void)
    {
      return this->m_alpha_complex;
    }

    template <class ModuleTraits>
    typename T_Buried_surface_area_without_label_module<ModuleTraits>::Is_in_partner&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_is_in_partner(void)
    {
      return this->m_is_in_partner;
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
    bool
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_alpha_complex != NULL;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_is_interval)
	out << "Buried Surface Area in squared Angstrom: " << (*this->m_buried_surface_area)(this->m_is_in_partner) << std::endl;
      else
	out << "Buried Surface Area in squared Angstrom: " << CGAL::to_double((*this->m_buried_surface_area)(this->m_is_in_partner)) << std::endl;
    }

    template <class ModuleTraits>
    T_Buried_surface_area_without_label_module<ModuleTraits>*
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }

    template <class ModuleTraits>
    std::string
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Buried_surface_area_without_label_module";
    }

    template <class ModuleTraits>
    const boost::program_options::options_description*
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_options(void)const
    {
      return Base::get_options();
    }

    template <class ModuleTraits>
    boost::program_options::options_description*&
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_options(void)
    {
      return Base::get_options();
    }

    template <class ModuleTraits>
    bool
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_without_label_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    }

  }//end namespace Modules

}//end namespace SBL

#endif

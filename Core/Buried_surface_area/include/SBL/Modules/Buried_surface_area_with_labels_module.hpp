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
#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_
#define _SBL_MODULES_BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_

/**
   \file Buried_surface_area_with_labels_module.hpp

   \brief Module building the buried surface areas from the alpha-complex of a molecular model.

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

#include <boost/serialization/list.hpp>
#include <boost/serialization/nvp.hpp>

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> 
    class T_Buried_surface_area_with_labels_module;

    /**
       \sbl_add_module{Buried_surface_area, T_Buried_surface_area_with_labels_module,
       Module building the buried surface areas from the alpha-complex of a molecular model.,
       Module building the buried surface areas from the alpha-complex of a molecular model.
       \details It builds from an input \sbl_eql{\alpha}-complex of type
       SBL::Modules::T_Buried_surface_area_with_labels_module::Alpha_complex\,
       an object of type
       SBL::Modules::T_Buried_surface_area_with_labels_module::Buried_surface_area:
       it is a functor that returns the buried surface area of the
       input \sbl_eql{\alpha}-complex restricted to an input partner's
       label.

       The input \sbl_eql{\alpha}-complex can be set using the method
       SBL::Modules::T_Buried_surface_area_with_labels_module::get_alpha_complex\,
       that returns a reference over a pointer on the input
       \sbl_eql{\alpha}-complex.

       The built functor for computing the buried surfacve area is
       accessible with the method
       SBL::Modules::T_Buried_surface_area_with_labels_module::get_buried_surface_area.

       \tparam ModuleTraits Traits class defining the type SBL::Modules::T_Buried_surface_area_with_labels_module::Alpha_complex.

       }
    */
    template <class ModuleTraits>
    class T_Buried_surface_area_with_labels_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Buried_surface_area_with_labels_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                              Base;

      //! \name Traits Requirements
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
      typedef typename ModuleTraits::Alpha_complex                   Alpha_complex;
      
      //!  \copydoc SBL::CSB::T_BSA_record_atomic or SBL::CSB::T_BSA_record_pseudoatom
      typedef typename ModuleTraits::Particle_BSA_record Particle_BSA_record;
      
      //! @}
      //! \name Other Types
      //! @{

    public:

      //! \copydoc SBL::CSB::T_Buried_surface_area_with_labels 
      typedef SBL::CSB::T_Buried_surface_area_with_labels<typename Alpha_complex::Alpha_complex_of_molecular_model_traits::Particle_traits, Particle_BSA_record>                   Buried_surface_area;

    private:

      //! \copydoc SBL::CSB::T_Molecular_structure_traits::Partner_labels_forest        
      typedef typename Buried_surface_area::Molecular_structure_traits::Partner_labels_forest              Partner_labels_forest;

      //! \copydoc SBL::CSB::T_Molecular_tructure_traits::Partner_labels_traits
      typedef typename Buried_surface_area::Molecular_structure_traits::Partner_labels_traits              Partner_labels_traits;

      //! \name Attributes
      //! @{

    private:

      //! Input \sbl_eql{\alpha}-complex.
      Alpha_complex*       m_alpha_complex;

      //! Output buried surface area functor.
      Buried_surface_area* m_buried_surface_area;

      //! Parameter checking that the output number type is interval.
      static bool          s_is_interval;

      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Buried_surface_area_with_labels_module(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Buried_surface_area_with_labels_module(const Self& other);

      //! Deletes the output functor.
      inline ~T_Buried_surface_area_with_labels_module(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      //! Reference to a pointer over the input \sbl_eql{\alpha}-complex.
      inline Alpha_complex*& get_alpha_complex(void);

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

    };//end class T_Buried_surface_area_with_labels_module
  
    //Implementation

    //! \cond INTERNAL_PUBLIC_METHODS

    template <class ModuleTraits>
    bool T_Buried_surface_area_with_labels_module<ModuleTraits>::s_is_interval = false;

    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    T_Buried_surface_area_with_labels_module(void)
      : Base(),
	m_buried_surface_area(NULL)
    {
    }

    template <class ModuleTraits>
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    T_Buried_surface_area_with_labels_module(const Self& other)
      : Base(),
	m_alpha_complex(other.m_alpha_complex),
	m_buried_surface_area(other.m_buried_surface_area)
    {
    }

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
    run(unsigned verbose, std::ostream& out)
    {
      if(this->m_buried_surface_area != NULL)
	delete this->m_buried_surface_area;
      this->m_buried_surface_area = new Buried_surface_area(*this->get_alpha_complex());
    }

    template <class ModuleTraits>
    bool
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    is_runnable(void)const
    {
      return true;
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_buried_surface_area == NULL)
	return;

      Partner_labels_forest partners_forest;
      
      out << "Buried Surface Areas for each partner (in squared Angstrom): " << std::endl;
      for(typename Partner_labels_forest::Labels_iterator 
	    it = partners_forest.labels_begin(); it != partners_forest.labels_end(); it++)
	if(Self::s_is_interval)
	  out << Partner_labels_traits::to_string(*it) << ": " << (*this->m_buried_surface_area)(*it) << std::endl;
	else
	  out << Partner_labels_traits::to_string(*it) << ": " << CGAL::to_double((*this->m_buried_surface_area)(*it)) << std::endl;

    }

    template <class ModuleTraits>
    std::string
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_name(void)const
    {
      return "Buried_surface_area";
    }

    template <class ModuleTraits>
    boost::program_options::options_description
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    add_options(void)
    {
      boost::program_options::options_description options("Buried Surface Area");
      options.add_options()
	("bsa-intervals",
	 boost::program_options::bool_switch(&Self::s_is_interval)->default_value(false)->implicit_value(true), "The BSA is returned as an interval");

      return options;
    }

    template <class ModuleTraits>
    bool
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    }

    template <class ModuleTraits>
    std::string
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      return Base::get_output_prefix();
    }

    template <class ModuleTraits>
    void
    T_Buried_surface_area_with_labels_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_buried_surface_area.xml").c_str());
      boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);

      Partner_labels_forest partners_forest;

      for(typename Partner_labels_forest::Labels_iterator 
	    it = partners_forest.labels_begin(); it != partners_forest.labels_end(); it++)
	{
	  if(Self::s_is_interval)
	    {
	      double inf = (*this->m_buried_surface_area)(*it).inf();
	      double sup = (*this->m_buried_surface_area)(*it).sup();
	      *xml & boost::serialization::make_nvp((Partner_labels_traits::to_string(*it) + "_inf").c_str(), inf);
	      *xml & boost::serialization::make_nvp((Partner_labels_traits::to_string(*it) + "_sup").c_str(), sup);
	    }
	  else
	    {
	      double d = CGAL::to_double((*this->m_buried_surface_area)(*it));
	      *xml & boost::serialization::make_nvp(Partner_labels_traits::to_string(*it).c_str(), d);
	    }
	}
      // Serialization per particle
      *xml & boost::serialization::make_nvp( "bsa_per_particle", this->m_buried_surface_area->get_by_particle_list() );
      
      delete xml;
      out.close();
    }

  }//end namespace Modules

}//end namespace SBL

#endif

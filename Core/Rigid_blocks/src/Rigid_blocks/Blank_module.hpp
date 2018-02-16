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
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _BLANK_MODULE_HPP_
#define _BLANK_MODULE_HPP_


/**
   \file Blank_module.hpp

   \brief Module for aligning two structures.

   \author Romain Tetley

   \details 

   <b>Namespace</b>: Modules\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleTraits> class T_Blank_module;

    /**
       \sbl_add_module{Blank_module, T_Blank_module,
       Module which computes a pairwise structural alignment of two protein structures,

       \details It is designed such that the input can be either a
       collection of 3D spheres representing the particles\, or a
       collection of particles with the type derived from
       \sbl_ref_package{ParticleTraits}\, depending on the type of the
       output \eql{\alpha}-complex:

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */

    template <class ModuleTraits>
    class T_Blank_module : public SBL::Modules::Module_base
    {

    public:

      //-------------------------------------- Base requirements ---------------------------------//

      typedef ModuleTraits                                              Module_traits;

      typedef T_Blank_module<Module_traits>                             Self;

      typedef SBL::Modules::Module_base                                 Base;

      typedef typename Module_traits::Structure                         Structure;

    private:

      double                                                            m_lRMSD;


      //! The aligned residues for the output
      Structure*                                                        m_aligned_residues_1;
      Structure*                                                        m_aligned_residues_2;

 
    public:
  
      inline T_Blank_module(void);
  
      inline T_Blank_module(const Self& other);
  
      //! @}
      //! \name Mandatory Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out);

      //! @}
      //! \name Optional Requirements
      //! @{
  
    public:
  
      //! \copydoc SBL::Modules::Module_base::get_options
      inline const boost::program_options::options_description* get_options(void)const;

      //! \copydoc SBL::Modules::Module_base::get_options
      inline boost::program_options::options_description*& get_options(void);

      //! \copydoc SBL::Modules::Module_base::add_options
      inline boost::program_options::options_description add_options() const;
  
      //! \copydoc SBL::Modules::Module_base::check_options
      inline bool check_options(std::string& message)const;
  
      // //! \copydoc SBL::Modules::Module_base::get_output_prefix
      // inline std::string get_output_prefix(void)const;
  
      //! \copydoc SBL::Modules::Module_base::report
      inline void report(const std::string& prefix);

      //! @}
      //! \name Accessors
      //! @{


      //! Return the aligned residues belonging to the first chain
      inline Structure*& get_aligned_structure_1(){return this->m_aligned_residues_1; };

      //! Return the aligned residues belonging to the second chain  
      inline Structure*& get_aligned_structure_2(){return this->m_aligned_residues_2; };

      //! Return the least RMSD
      inline double get_alignment_lRMSD() const {return this->m_lRMSD; };

      //! For modification
      inline double& get_alignment_lRMSD() {return this->m_lRMSD; };


      //! @}

    };//end class T_Blank_module

    //Implementation

    template <class ModuleTraits>
    T_Blank_module<ModuleTraits>::
    T_Blank_module(void)
      : Base()
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();
    }

    template <class ModuleTraits>
    T_Blank_module<ModuleTraits>::
    T_Blank_module(const Self& other)
      : Base(other)
    {
      m_aligned_residues_1 = new Structure();
      m_aligned_residues_2 = new Structure();
    }

    template <class ModuleTraits>
    const boost::program_options::options_description*
    T_Blank_module<ModuleTraits>::
    get_options(void)const
    {
      return Base::get_options();
    };

    template <class ModuleTraits>
    boost::program_options::options_description*&
    T_Blank_module<ModuleTraits>::
    get_options(void)
    {
      return Base::get_options();
    };
    
    template <class ModuleTraits>
    boost::program_options::options_description
    T_Blank_module<ModuleTraits>::
    add_options(void)const
    {

    };

    template <class ModuleTraits>
    bool
    T_Blank_module<ModuleTraits>::
    check_options(std::string& message)const
    {
      return Base::check_options(message);
    };


    template <class ModuleTraits>
    void
    T_Blank_module<ModuleTraits>::
    run(unsigned verbose, std::ostream& out)
    {

    }

    template <class ModuleTraits>
    void
    T_Blank_module<ModuleTraits>::
    report(const std::string& prefix)
    {
    };

    //! \endcond
    
  }//end namespace Modules
}//end namespace SBL


#endif

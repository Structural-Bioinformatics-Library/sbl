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
#ifndef _SBL_IO_LOADER_BASE_HPP_
#define _SBL_IO_LOADER_BASE_HPP_

/**
   \file Loader_base.hpp

   \brief Base loader from which any loader should inherit.

   \author Frederic Cazals and Tom Dreyfus
 */

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _STL_STRING_
#define _STL_STRING_
#include <string>
#endif

namespace SBL
{

  namespace IO
  {

    //List of classes
    class Loader_base;

    /**
       \sbl_add_package_main_class{Module_base, Loader_base,
       Base loader from which any loader should inherit.,
       
       Requirements are...
       }
    */
    class  Loader_base : public SBL::Modules::T_Module_option_description<>
    {

      //Types

    public:

      typedef Loader_base                                 Self;

      typedef SBL::Modules::T_Module_option_description<> Base;

      //Attributes

    private:

      std::string m_loader_instance_name;


    public:

      inline Loader_base(void)
	: Base(),
	  m_loader_instance_name("")
      {
      }

      inline virtual ~Loader_base(void)
      {
      }

      //! \name Requirements
      //! @{

    public:

      /*!
       * @brief Load function
       * @param verbose Verbosity level.
       * @param[out] out Output stream.
       * @return True if loading is successful, false otherwise.
       * Function to call to execute the main function of a Loader
       */
      virtual bool load(unsigned verbose, std::ostream& out) {return true;};
      //! Return the name of the class itself.
      virtual std::string get_name(void) const {return "SBL::Modules::Loader_base";}

      //! \name Management
      //! @{

    public:


      void set_loader_instance_name(const std::string& loader_instance_name)
      {
	this->m_loader_instance_name = loader_instance_name;
      }

      const std::string& get_loader_instance_name(void)const
      {
	return this->m_loader_instance_name;
      }

      //! @}

    };//end class Loader_base
  
  }//end namespace IO

}//end namespace SBL

#endif

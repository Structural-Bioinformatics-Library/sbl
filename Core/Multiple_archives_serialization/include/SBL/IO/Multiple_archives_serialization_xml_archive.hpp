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
#ifndef _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_
#define _SBL_IO_MULTIPLE_ARCHIVES_SERIALIZATION_XML_ARCHIVE_HPP_

/**
   \file Multiple_archives_serialization_xml_archive.hpp
   \brief XML archives for partially serializing data.
   \author Tom Dreyfus
   \details
   <b>Namespace</b>: IO\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n
 
   <b>External Dependency list</b> : \n

   \li boost/serialization   

*/


#ifndef _BOOST_SERIALIZATION_SERIALIZATION_HPP_
#define _BOOST_SERIALIZATION_SERIALIZATION_HPP_
#include <boost/serialization/serialization.hpp>
#endif

namespace SBL
{
  namespace IO
  {

    //! \brief Check that the input archive is a main archive. 
    //! \details By default, any archive is not a main
    //! archive. Use partial template specialization for overriding
    //! this method for a particular archive type that you want to be a main one.
    template <class Archive>
    inline static bool is_main_archive(Archive& ar)
    {
      return false;
    }
    
  }//end namespace IO 
}//end namespace SBL

#endif

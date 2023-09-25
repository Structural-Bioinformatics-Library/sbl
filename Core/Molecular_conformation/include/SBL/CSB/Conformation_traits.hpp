#pragma once

#include <iostream>
#include <list>
#include <fstream>
#include <cassert>

namespace SBL {
  namespace CSB {

    /*!
      \addtogroup Molecular_conformation-package
      @{
        \li <b> T_Conformation_traits<Conformation></b>: traits class to be specialized.
      @}
    */
    /*!
      \ingroup Molecular_conformation-ref-manual
      \tparam Conformation
      \brief Traits class to be specialized.
      \details See examples of specialization: SBL::CSB::T_Conformation_traits<std::vector<NT>>, SBL::CSB::T_Conformation_traits<T_Conformation_with_height<ConformationBase, HeightType>>...
     */
    template <class Conformation>
    class T_Conformation_traits
    {
    }; //end class T_Conformation_traits

  } //end namespace CSB
} //end namespace SBL

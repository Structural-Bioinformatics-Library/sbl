#pragma once

#include <SBL/CSB/Conformation_traits.hpp>

namespace SBL {
    namespace CSB {
        /*!
          \addtogroup Molecular_conformation-package
          @{
          \li <b> T_Conformation_builder_cartesian_default<Conformation></b>: default builder for conformations with cartesian coordinates.
          @}
        */
/*!
  \ingroup Molecular_conformation-ref-manual
  \tparam Conformation A conformation with coordinates
  \brief Default builder for conformations with cartesian coordinates,
  \details Default builder for conformations with cartesian coordinates. It uses the \func build of the SBL::CSB::T_Conformation_traits or one of its specializations to construct the Conformation object.
*/
        template <class Conformation_>
        class T_Conformation_builder_cartesian_default
        {
        public:
            typedef Conformation_ Conformation;

        public:
            inline T_Conformation_builder_cartesian_default(void){}
            template <class Model>
            inline T_Conformation_builder_cartesian_default(const Model& model){}
            template <class InputIterator>
            inline Conformation operator()(int dimension, InputIterator begin, InputIterator end) {
                Conformation C;
                SBL::CSB::T_Conformation_traits<Conformation>::build(dimension, begin, end, C);
                return C;
            }

        };// class T_Conformation_builder_cartesian_default
    } // namespace CSB
} // namespace SBL

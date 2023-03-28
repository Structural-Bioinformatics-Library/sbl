#pragma once

/**
   \sbl_add_package_internal_class{MolecularGeometryLoader,T_Conformation_builder_cartesian_default,
   Default builder for conformations with cartesian coordinates,
   Default builder for conformations with cartesian coordinates
   \details Default builder for conformations with cartesian coordinates.

   \tparam Conformation_ Output conformation type
   }
*/

namespace SBL {
    namespace Models {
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
                SBL::Models::T_Conformation_traits<Conformation>::build(dimension, begin, end, C);
                return C;
            }

        };// class T_Conformation_builder_cartesian_default
    } // namespace IO
} // namespace SBL

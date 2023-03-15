#pragma once

namespace SBL
{
    namespace Models
    {
/**
   \sbl_add_package_internal_class{MolecularGeometryLoader,T_Conformation_builder_cartesian_default,
   Default builder for conformations with cartesian coordinates,
   Default builder for conformations with cartesian coordinates
   \details Default builder for conformations with cartesian coordinates.

   \tparam ConformationType Output conformation type.
   }
*/
        template <class ConformationType>
        class T_Conformation_builder_cartesian_default
        {
        public:
            inline T_Conformation_builder_cartesian_default(void){}
            template <class Model>
            inline T_Conformation_builder_cartesian_default(const Model& model){}
            template <class InputIterator>
            inline ConformationType operator()(int dimension, InputIterator begin, InputIterator end)
            {
                ConformationType C;
                SBL::Models::T_Conformation_traits<ConformationType>::build(dimension, begin, end, C);
                return C;
            }

        };//end class T_Conformation_builder_cartesian_default
    } // namespace Models
} // namespace SBL

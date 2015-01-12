#ifndef _SBL_MODELS_DEFAULT_SOLVATION_PARAMETERS_FOR_ATOMS_HPP_
#define _SBL_MODELS_DEFAULT_SOLVATION_PARAMETERS_FOR_ATOMS_HPP_

namespace SBL
{

  namespace Models
  {

    struct Default_solvation_parameters_for_atoms
    {
      template <class Map>
      inline void operator()(Map& solvation_parameters_map)const
      {
	solvation_parameters_map["C"] = 1;
	solvation_parameters_map["N"] = 1;
	solvation_parameters_map["O"] = 1;
	solvation_parameters_map["S"] = 1;	
      }
    };

  }

}

# endif

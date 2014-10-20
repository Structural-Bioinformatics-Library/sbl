#ifndef _SBL_MODELS_DEFAULT_ANNOTATED_NAME_FOR_PSEUDO_ATOMS_HPP_
#define _SBL_MODELS_DEFAULT_ANNOTATED_NAME_FOR_PSEUDO_ATOMS_HPP_


namespace SBL
{

  namespace Models
  {

    struct Default_annotated_name_for_pseudo_atoms
    {
      template <class Map>
      inline void operator()(Map& annotated_names_map)const
      {
	annotated_names_map["ALA"]    = "ALA";
	annotated_names_map["VAL"]    = "VAL";
	annotated_names_map["LEU"]    = "LEU";
	annotated_names_map["ILE"]    = "ILE";
	annotated_names_map["CYS"]    = "CYS";
	annotated_names_map["MET"]    = "MET";
	annotated_names_map["MSE"]    = "MSE";
	annotated_names_map["PRO"]    = "PRO";
	annotated_names_map["PHE"]    = "PHE";
	annotated_names_map["TYR"]    = "TYR";
	annotated_names_map["TRP"]    = "TRP";
	annotated_names_map["ASP"]    = "ASP";
	annotated_names_map["ASN"]    = "ASN";
	annotated_names_map["GLU"]    = "GLU";
	annotated_names_map["GLN"]    = "GLN";
	annotated_names_map["HIS"]    = "HIS";
	annotated_names_map["SER"]    = "SER";
	annotated_names_map["THR"]    = "THR";
	annotated_names_map["ARG"]    = "ARG";
	annotated_names_map["LYS"]    = "LYS";
	annotated_names_map["GLY"]    = "GLY";
      }
    };

  }

}

#endif

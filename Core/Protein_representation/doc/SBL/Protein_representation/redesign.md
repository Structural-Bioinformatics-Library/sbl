

#  class T_Linear_polymer_representation

* defines a static data member 
  static Dihedral_angles_map_type s_da_map;
that is initialized in the constructor of derived classes


## class Dihedral_angle:
* uses the map s_da_map and  supports a query has_type(DA_map::key_value) to check whether it is of a certain
type


#  T_Polypeptide_chain_representation
* The constructor of  T_Polypeptide_chain_representation
defines the backbone trace and also the map mapping the dihedral angle names to the corresponding 4-tupes

* The functions Is_phi() Is_psi() Is_omega() are just calling the has_type() function from Dihedral_angle

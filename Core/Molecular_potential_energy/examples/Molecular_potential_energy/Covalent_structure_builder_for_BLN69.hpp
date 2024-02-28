#pragma once

/** \file examples/Molecular_potential_energy/Covalent_structure_builder_for_BLN69.hpp
    \brief Functor building the BLN69 covalent structure.
    \author Frederic Cazals and Tom Dreyfus
    \details
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n

    <b>Dependency list</b>: None\n
 
    <b>External Dependency list</b> :

*/

template <class Covalent_structure_>
class T_Covalent_structure_builder_for_BLN69
{
public:
  typedef Covalent_structure_ Covalent_structure;
  
  inline void operator()(Covalent_structure& S) const {
    for (std::size_t i = 0; i < 69; ++i) {
      typename Covalent_structure::Particle_rep p;
      if (i < 9 || i == 13 || i == 15 || i == 17 || i == 19 || (i > 22 && i < 32) || i == 36 || i == 38 || i == 40 || i == 42 || (i > 45 && i < 55) || i == 59 || i == 61 || i == 63 || i == 65 || i == 67) {
        p = S.add_particle("B-B");
      }
      if (i == 12 || i == 14 || i == 16 || i == 18 || i == 35 || i == 37 || i == 39 || i == 41 || i == 58 || i == 60 || i == 62 || i == 64 || i == 66 || i == 68) {
        p = S.add_particle("L-L");
      }
      if (i == 9 || i == 10 || i == 11 || i == 20 || i == 21 || i == 22 || i == 32 || i == 33 || i == 34 || i == 43 || i == 44 || i == 45 || i == 55 || i == 56 || i == 57) {
        p = S.add_particle("N-N");
      }
      // Mapping is linear, i th particle match 3 * i + k coordinates in the conformation
      S.set_particle_position(p, i);
      if (i > 0) {
        S.add_bond(i-1, i);
      }
    }
  }
    
};//end class T_Covalent_structure_builder_for_BLN69

#include <SBL/lib/Potential_energy_amber.hpp>

Potential_energy_amber::Molar_energy Potential_energy_amber::get_energy(const Potential_energy_amber::Covalent_structure& S, const Potential_energy_amber::Conformation& C)const
{
  Potential_energy_amber::Molecular_potential_energy comp;
  return comp(C, S);
}

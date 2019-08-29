#ifndef _SBL_IO_ATOMIC_FILTERS_AND_FLAGS_FOR_LOADERS_HPP_
#define _SBL_IO_ATOMIC_FILTERS_AND_FLAGS_FOR_LOADERS_HPP_

#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

namespace SBL
{

  namespace IO
  {
  class Atomic_filters_and_flags_for_loaders;
  /**
     \sbl_add_package_main_class{Base_for_molecular_conformation_and_topology_loaders, Atomic_filters_and_flags_for_loaders,
     Common code used when using loaders SBL::Models::T_Conformations_file_loader and SBL::IO::T_Molecular_covalent_structure_loader_from_PDB.,

     \details

     Note that this base class inherits from Loader_base (file Core/Module_base/include/SBL/IO/Loader_base.hpp), in order for loaders to be considered as modules within workflows.
     */

class Atomic_filters_and_flags_for_loaders: public SBL::IO::Loader_base
{
public:
    typedef Atomic_filters_and_flags_for_loaders self;

    //! Tag checking that water molecules are loaded.
    static  bool                                        s_is_loaded_water;

    //! Tag checking that atoms not specified for any system are loaded in a supplemental system.
    static  bool                                        s_is_loaded_hetatoms;

    //! Tag checking that hydrogen is loaded.
    static bool                                        s_is_loaded_hydrogens;

    struct Is_loaded_atom;

    //! Check that water molecules are loaded.
    inline bool is_loaded_water(void)const{return s_is_loaded_water;}
    //! \fn void set_loaded_water(bool with_water)
    //! \brief Configure the loader to load or not the water molecules
    //! \param with_water Tag to set with or without water
    static inline void set_loaded_water(bool with_water){  s_is_loaded_water = with_water;}

    //! Check that hydrogen are loaded.
    inline bool is_loaded_hydrogen(void)const{return s_is_loaded_hydrogens;}
    //! \fn void set_loaded_hetatoms(bool with_hydrogens)
    //! \brief Configure the loader to load or not the hydrogen atoms
    //! \param with_hydrogens Tag to set with or without hydrogen atoms
    inline void set_loaded_hydrogen(bool with_hydrogens){s_is_loaded_hydrogens = with_hydrogens;}

    //! Check that hetatoms are loaded.
    inline bool is_loaded_hetatoms(void)const{return s_is_loaded_hetatoms;}
    //! \fn void set_loaded_hetatoms(bool with_hetatoms)
    //! \brief Configure the loader to load or not the hetero-atoms
    //! \param with_hetatoms Tag to set with or without hetero-atoms
    inline void set_loaded_hetatoms(bool with_hetatoms){s_is_loaded_hetatoms = with_hetatoms;}


};// end class Atomic_filters_and_flags_for_loaders
struct Atomic_filters_and_flags_for_loaders::
  Is_loaded_atom
{
  bool m_load_water;

  bool m_load_hydrogen;

  bool m_load_heteroatom;

  std::string m_loaded_chains;

  inline Is_loaded_atom(bool load_water, bool load_hydrogen, bool load_heteroatom, const std::string& loaded_chains = "")
    : m_load_water(load_water),
      m_load_hydrogen(load_hydrogen),
      m_load_heteroatom(load_heteroatom),
      m_loaded_chains(loaded_chains)
  {
  }

  // Operator returning a bool stating whether the atom will be embeded -- depending on its nature
  // and the options passed to the loader
  template <class Atom>
  inline  bool operator()(const Atom& atom)const
  {
      // (TOD) Bug correction:
      //The particle is checked for being a heteroatom and hydrogen and embedded only if both are authorized
        if(!this->m_loaded_chains.empty())
            if(this->m_loaded_chains.find_first_of(ESBTL::get_chain_identifier(atom)) == std::string::npos)
                return false;
        if(atom.first.is_hetatm())
            if(!this->m_load_heteroatom)
                return false;
        if(ESBTL::is_hydrogen(atom))
              if(!this->m_load_hydrogen)
                  return false;
        if(ESBTL::is_hydrogen(atom))
              if(!this->m_load_water)
                  return false;

    return true;
  }
};//end struct Is_loaded_atom


bool Atomic_filters_and_flags_for_loaders::s_is_loaded_water = false;
bool Atomic_filters_and_flags_for_loaders::s_is_loaded_hetatoms = false;
bool Atomic_filters_and_flags_for_loaders::s_is_loaded_hydrogens = false;


}
}
#endif //

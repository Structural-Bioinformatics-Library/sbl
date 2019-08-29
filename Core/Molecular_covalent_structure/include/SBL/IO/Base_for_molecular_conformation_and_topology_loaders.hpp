#ifndef T_LOADER_FOR_CONFORMATION_AND_TOPOLOGY_HPP
#define T_LOADER_FOR_CONFORMATION_AND_TOPOLOGY_HPP

namespace SBL
{

  namespace IO
  {
  class T_Base_loader_for_conformation_and_topology;
  /**
     \sbl_add_package_main_class{Base_for_molecular_conformation_and_topology_loaders, T_Base_loader_for_conformation_and_topology,
     Common code used when loading conformations todo add name of classes and a covalent structures instances.,

Core/Molecular_covalent_structure/include/SBL/IO/T_Molecular_covalent_structure_loader_from_PDB
Models/MolecularGeometryLoader/include/SBL/Models/Conformations_file_loader.hpp

     todo remove T_ which is meant for templates only

     \details

     Note that this base class inherits from Loader_base (file Core/Module_base/include/SBL/IO/Loader_base.hpp), in order for loaders to be considered as modules within workflows.
     */
todo rename class Atomic_filters_and_flags_for_loaders

class T_Base_loader_for_conformation_and_topology: public SBL::IO::Loader_base
{
public:
    typedef T_Base_loader_for_conformation_and_topology self;

    //! Tag checking that water molecules are loaded.
    static  bool                                        s_is_loaded_water;

    //! Tag checking that atoms not specified for any system are loaded in a supplemental system.
    static  bool                                        s_is_loaded_hetatoms;

    //! Tag checking that hydrogen is loaded.
    static bool                                        s_is_loaded_hydrogens;

    struct Is_loaded_atom;

todo one line function with their signature
    //! Check that water molecules are loaded.
    inline bool is_loaded_water(void)const;

    //! \fn void set_loaded_water(bool with_water)
    //! \brief Configure the loader to load or not the water molecules
    //! \param with_water Tag to set with or without water
    static inline void set_loaded_water(bool with_water);

    //! Check that hydrogen are loaded.
    inline bool is_loaded_hydrogen(void)const;

    inline void set_loaded_hydrogen(bool b);

    //! Check that hetatoms are loaded.
    inline bool is_loaded_hetatoms(void)const;
    //! \fn void set_loaded_hetatoms(bool with_hetatoms)
    //! \brief Configure the loader to load or not the hetero-atoms
    //! \param with_hetatoms Tag to set with or without hetero-atoms
    inline void set_loaded_hetatoms(bool b);



};
struct T_Base_loader_for_conformation_and_topology::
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


bool T_Base_loader_for_conformation_and_topology::s_is_loaded_water = false;
bool T_Base_loader_for_conformation_and_topology::s_is_loaded_hetatoms = false;
bool T_Base_loader_for_conformation_and_topology::s_is_loaded_hydrogens = false;

  void
  T_Base_loader_for_conformation_and_topology::
  set_loaded_water(bool b)
  {
    s_is_loaded_water = b;
  }

  bool
  T_Base_loader_for_conformation_and_topology::
  is_loaded_water(void)const
  {
    return s_is_loaded_water;
  }
  bool
  T_Base_loader_for_conformation_and_topology::
  is_loaded_hydrogen(void)const
  {
    return s_is_loaded_hydrogens;
  }

  void
  T_Base_loader_for_conformation_and_topology::
  set_loaded_hydrogen(bool b)
  {
    s_is_loaded_hydrogens = b;
  }
  void
  T_Base_loader_for_conformation_and_topology::
  set_loaded_hetatoms(bool b)
  {
    s_is_loaded_hetatoms = b;
  }
  bool
  T_Base_loader_for_conformation_and_topology::
  is_loaded_hetatoms(void)const
  {
    return s_is_loaded_hetatoms;
  }
}
}
#endif // T_LOADER_FOR_CONFORMATION_AND_TOPOLOGY_HPP

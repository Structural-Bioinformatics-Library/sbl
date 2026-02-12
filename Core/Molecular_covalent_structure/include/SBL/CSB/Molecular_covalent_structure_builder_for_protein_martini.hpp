#pragma once

/**
   \file Molecular_covalent_structure_builder_for_proteins.hpp
   \brief Builds a covalent structure from a given molecular model.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b> :

   <b>External Dependency list</b> :

*/

#include <list>
#include <map>

#include <SBL/CSB/Molecular_covalent_structure.hpp>

namespace SBL {
  namespace CSB {

    //List of classes
    template <class CovalentStructure> class T_Molecular_covalent_structure_builder_for_protein_martini;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_builder_for_protein_martini,
       Builds a covalent structure from a given model.,

       \details Builds a covalent structure from a given model with the Martini representation. The input is a map from chain identifiers to list of pairs (res_id\, res_name) representing the residues.

       \tparam CovalentStructure Representation of a covalent structure of a conformation.

       }
    */
    template <class Molecular_covalent_structure_>
    class T_Molecular_covalent_structure_builder_for_protein_martini
    {

    public:
      typedef Molecular_covalent_structure_ Molecular_covalent_structure;

    private:
      typedef T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure_> Self;

      typedef typename Molecular_covalent_structure::Particle_info Particle_info;

      typedef typename Particle_info::Particle_traits::Molecular_system::Model MS_model;

      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;

      typedef typename Particle_info_traits::Aliases Particle_info_aliases;

      typedef typename Particle_info_traits::Builder Particle_info_builder;

      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;

    private:
      MS_model* m_model;
      Particle_info_builder m_info_builder;

    public:

      inline T_Molecular_covalent_structure_builder_for_protein_martini(MS_model* model, int coarse_level, bool allow_incomplete_chains, bool residue_natural, bool residue_unknown);

    private:
      template <class Residue>
      inline void make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue>
      inline void make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_martini(Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      bool
      make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c_alpha, int ter = 0) const;

      template <class Residue_info>
      bool
      make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_first_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_last_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      Particle_rep make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter = 0) const;

    public:
      template <class Residue_info>
      bool operator()(const std::map<std::string, std::vector<Residue_info>>& sys_res_ids, Molecular_covalent_structure& S) const;

      //! Adds a water molecule to the covalent structure and returns
      //! the oxygen / HOH particle.
      template <class Residue_info>
      inline Particle_rep add_water(const Residue_info& residue_info, Molecular_covalent_structure& S) const;

    };//end class T_Molecular_covalent_structure_builder_for_protein_martini

    template <class Molecular_covalent_structure>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    T_Molecular_covalent_structure_builder_for_protein_martini(MS_model* model, int coarse_level, bool allow_incomplete_chains, bool residue_natural, bool residue_unknown) :
    m_model(model)
    {
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter) const {
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "P1-SER-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "P1-THR-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C5-CYS-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C2-VAL-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C1-LEU-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C1-ISO-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C5-MET-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C2-PRO-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "SC4-PHE-1");
      Particle_rep p2 = this->make_atom(residue, S, "SC4-PHE-2");
      Particle_rep p3 = this->make_atom(residue, S, "SC4-PHE-3");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      S.add_bond(p1, p3);
      S.add_bond(p2, p3);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "SC4-TYR-1");
      Particle_rep p2 = this->make_atom(residue, S, "SC4-TYR-2");
      Particle_rep p3 = this->make_atom(residue, S, "SP1-TYR-3");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      S.add_bond(p1, p3);
      S.add_bond(p2, p3);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "SC4-TRP-1");
      Particle_rep p2 = this->make_atom(residue, S, "SP1-TRP-2");
      Particle_rep p3 = this->make_atom(residue, S, "SC4-TRP-3");
      Particle_rep p4 = this->make_atom(residue, S, "SC4-TRP-4");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      S.add_bond(p1, p3);
      S.add_bond(p2, p3);
      S.add_bond(p2, p4);
      S.add_bond(p3, p4);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "Qa-ASP-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "Qa-GLU-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "P5-ASP-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "P4-GLN-1");
      S.add_bond(c_alpha, p1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "SC4-HIS-1");
      Particle_rep p2 = this->make_atom(residue, S, "SP1-HIS-2");
      Particle_rep p3 = this->make_atom(residue, S, "SP1-HIS-3");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      S.add_bond(p1, p3);
      S.add_bond(p2, p3);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "C3-LYS-1");
      Particle_rep p2 = this->make_atom(residue, S, "Qd-LYS-2");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      Particle_rep p1 = this->make_atom(residue, S, "P5-ARG-1");
      Particle_rep p2 = this->make_atom(residue, S, "N0-ARG-2");
      S.add_bond(c_alpha, p1);
      S.add_bond(p1, p2);
      return;
    }

    // Specialization of the construction of an atom based on the residue ids provided by the sequence of residues only
    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter) const {
      int res_id = residue_info.seqnum;
      char ins_code = residue_info.inscode == "" ? ' ' : residue_info.inscode[0];
      const std::string& residue_name = residue_info.name;
      char chain_name = residue_info.chain_name[0];
      return S.add_particle(this->m_info_builder(S, chain_name, res_id, ins_code, residue_name, atom_name, ter));
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter, bool& b) const
    {
      std::string residue_name = residue_info.name;

      if (residue_name == "GLY" || residue_name == "G") { this->make_glycine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "ALA" || residue_name == "A") { this->make_alanine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "SER" || residue_name == "S") { this->make_serine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "THR" || residue_name == "T") { this->make_threonine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "CYS" || residue_name == "C") { this->make_cysteine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "VAL" || residue_name == "V") { this->make_valine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "LEU" || residue_name == "L") { this->make_leucine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "ILE" || residue_name == "I") { this->make_isoleucine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "MET" || residue_name == "M") { this->make_methionine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "PRO" || residue_name == "P") { this->make_proline(residue_info, S, c_alpha, ter); }
      else if (residue_name == "PHE" || residue_name == "F") { this->make_phenylalanine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "TYR" || residue_name == "Y") { this->make_tyrosine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "TRP" || residue_name == "W") { this->make_tryptophan(residue_info, S, c_alpha, ter); }
      else if (residue_name == "ASP" || residue_name == "D") { this->make_aspartic_acid(residue_info, S, c_alpha, ter); }
      else if (residue_name == "GLU" || residue_name == "E") { this->make_glutamic_acid(residue_info, S, c_alpha, ter); }
      else if (residue_name == "ASN" || residue_name == "N") { this->make_asparagine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "GLN" || residue_name == "Q") { this->make_glutamine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "HIS" || residue_name == "H") { this->make_histidine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "LYS" || residue_name == "K") { this->make_lysine(residue_info, S, c_alpha, ter); }
      else if (residue_name == "ARG" || residue_name == "R") { this->make_arginine(residue_info, S, c_alpha, ter); }
      else {
        std::cerr << "Error : residue " << residue_name << " number " << residue_info.seqid << " in chain " << residue_info.chain_name << " is not a conventional residue. Aborting the current covalent structure building." << std::endl;
	b = false; // xfc: fixed this serious omission !!!
        return false;
      }
      return true;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_martini(Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
      std::string residue_name = residue_info.name;
      //Make backbone particle
      std::string atom_name;
      if (residue_name == "ALA" || residue_name == "A") {
        atom_name = "P4-ALA-0";
      } else {
        atom_name = "P5-" + residue_name + "-0";
      }
      Particle_rep bb = this->make_atom(residue_info, S, atom_name);

      this->make_sidechain(residue_info, S, bb, 0, b);
      return std::make_pair(bb, bb);
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c_alpha, int ter) const {
      c_alpha = this->make_atom(residue_info, S, "CA");
      return std::make_pair(c_alpha, c_alpha);
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_first_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
      return this->make_martini(residue_info, S, b);
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
      return this->make_martini(residue_info, S, b);
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_last_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const
    {
      return this->make_martini(residue_info, S, b);
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const {

      bool b = true;

      if(residue_infos.empty()) { return false; }

      // Suppose residues from the seqres can't be water

      auto bb = this->make_first_residue(residue_infos[0], S, b);
      //TODO write the loop in a nicer fashion
      auto residue_info = residue_infos.begin();
      ++residue_info;
      auto last_residue = residue_infos.end();
      --last_residue;
      while (residue_info != last_residue) {
        auto new_bb = this->make_residue((*residue_info), S, b);
        S.add_bond(bb.second, new_bb.first);
        bb = new_bb;
        ++residue_info;
      }
      auto new_bb = this->make_last_residue((*last_residue), S, b);
      S.add_bond(bb.second, new_bb.first);
      return b;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    operator()(const std::map<std::string, std::vector<Residue_info>>& chain_residue_info, Molecular_covalent_structure& S) const {

      // Returns true if all chains are sucessfully created, false otherwise
      bool b = true;
      // The residues are created and linked chain by chain
      for(auto& residue_infos : chain_residue_info) {
        b = this->make_residues(residue_infos.second, S);
      }

      return b;
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_protein_martini<Molecular_covalent_structure>::
    add_water(const Residue_info& residue_info, Molecular_covalent_structure& S) const {
      Particle_rep o = this->make_atom(residue_info, S, "O");
      return o;
    }

  }//end namespace CSB
}//end namespace SBL

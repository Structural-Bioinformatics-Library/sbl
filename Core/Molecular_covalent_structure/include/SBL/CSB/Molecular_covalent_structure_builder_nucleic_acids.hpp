#pragma once

/**
   \file Molecular_covalent_structure_builder_for_proteins.hpp
   \brief Builds a covalent structure from a given molecular model.
   \author Frederic Cazals and Charles Robert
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

    template <class Molecular_covalent_structure_>
    class T_Molecular_covalent_structure_builder_for_nucleic_acids
    {
    public:
      typedef Molecular_covalent_structure_ Molecular_covalent_structure;
    private:
      typedef T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure_> Self;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef typename Particle_info::Particle_traits::Molecular_system::Model MS_model;
      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Aliases Particle_info_aliases;
      typedef typename Particle_info_traits::Builder Particle_info_builder;
      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
      
    private:

      MS_model* m_model;  
      //Level of coarse graining the structure : 0 for none, 1 for
      //only heavy atoms, 2 for one vertex per residue, 3 martini coarse grain.
      unsigned m_coarse_level = 0;
      // Chain construction returns false if aminoacids ids are not contiguous
      bool m_allow_incomplete_chains = false;
      bool m_residue_natural = true;
      bool m_residue_unknown = false;
      Particle_info_builder m_info_builder;
      
    private:
      // Specialized functions
     template <class Residue_info>
      Particle_rep make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter = 0) const;    
      
     template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& anchor, int ter = 0, bool phosphate = true) const;

      // Whether the residue of the file (first model) has the atom atom_name: false without model
      template <class Residue_info>
      bool has_atom(const Residue_info& residue_info, const std::string& atom_name) const;
 
      template <class Residue_info>
      bool
      make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep anchor, int ter, bool& b) const;    
      
      template <class Residue>      
      inline void make_uracil(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_thymine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_cytosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_guanosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_adenosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
    public:
      
      T_Molecular_covalent_structure_builder_for_nucleic_acids(MS_model* model=nullptr, unsigned coarse_level = 0, bool allow_incomplete_chains=false, bool residue_natural=true, bool residue_unknown=false) : 
	m_model(model), m_coarse_level(coarse_level), m_allow_incomplete_chains(allow_incomplete_chains), m_residue_natural(residue_natural), m_residue_unknown(residue_unknown) {}

	// The 3 methods required by T_Molecular_covalent_structure_builder_generic
      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_first_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_last_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;
    };//end class T_Molecular_covalent_structure_builder_for_nucleic_acids

//i===============================================================================

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_first_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {

        // The 5' end has a phosphate only if the file gives one: otherwise, as in the force fields (e.g. the
        // residue DA5 of Amber) and in most PDB files, the chain starts at O5', which carries HO5'
        const bool phosphate = this->has_atom(residue_info, "P");
        Particle_rep c1p;
        std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c1p, 1, phosphate);

        // Recall in general bb is a pair of particle reps: the first ready to be glued to the end of the
        // growing polymer, and the second which will in turn become the new end for the following residue.
        // For a typical *interior* residue, bb should be (p, o3p), i.e., the 5' phosphorus and 3' oxygen.
        
        // Assume the "capping" phosphoryl oxygen is called OP3
        //
        //         OP3(-1)        capping oxylate
        //         |
        //   OP2 = P - OP1(-1)    1st phosphate
        //         |
        //         O5'
        //         |
        //  (rest of nucleotide 1)
		//         |
		//         O3'            (terminal oxygen)
        //         |
        //   OP2 = P - OP1(-1)    2nd phosphate
        //         |
        //         O4'
        //         |
        //  (rest of nucleotide 2)
		//         |
		//         O3'
		//         |
        //        etc.

        // Createc capping oxygen and connect to first atom of bb unit.
        if (phosphate) {
          Particle_rep op3 = this->make_atom(residue_info, S, "OP3", 1);
          S.add_bond(bb.first, op3);
        } else if (this->m_coarse_level < 1) {
          Particle_rep ho5p = this->make_atom(residue_info, S, "HO5'", 1);
          S.add_bond(bb.first, ho5p);
        }

        if(this->m_coarse_level < 2) {
          
		  // @fc What is this boolean argument 'b' for? It doesn't seem to get assigned in make_sidechain,
		  // neither for proteins or nucleic acids...

          this->make_sidechain(residue_info, S, c1p, 1, b);
          
          //if (this->m_coarse_level < 1) {
          //    // Nothing hydrogens to add at neutral pH, but could be added later if low pH.
          //    // (If the phosphate hydroxyl pKas are taken as approximately 0.7 and 6, at neutral pH
          //    // the first nucleotide phosphate should have charge -2, i.e., no hydrogen on op3)
          //}

          if (!b) { return bb; }
        }
 
        return bb;
  }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {

        Particle_rep c1p;
        std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c1p, 0);
   
        if(this->m_coarse_level < 2) {
          this->make_sidechain(residue_info, S, c1p, 0, b);
   
          if (this->m_coarse_level < 1) {
              // If the phosphate hydroxyl pKas are taken as approximately 0.7 and 6, at neutral pH
              // the first nucleotide phosphate should have charge -2, i.e., no hydrogen on op3
          }

          if (!b) { return bb; }
        }
   
        return bb;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_last_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
    
        Particle_rep c1p;
        std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c1p, -1);
   
        if(this->m_coarse_level < 2) {
          this->make_sidechain(residue_info, S, c1p, -1, b);
  
          if (this->m_coarse_level < 1) {
			  Particle_rep ho3p = this->make_atom(residue_info, S, "HO3'", -1);
        	  S.add_bond(bb.second, ho3p);
          }

          if (!b) { return bb; }
        }
  
        return bb;

    }

// Private functions
//i===============================================================================
     // Specialization of the construction of an atom based on the residue ids provided by the sequence of residues only
    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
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
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    has_atom(const Residue_info& residue_info, const std::string& atom_name) const {
      if (this->m_model == nullptr)
        return false;
      const char ins_code = residue_info.inscode == "" ? ' ' : residue_info.inscode[0];
      for (auto chain = this->m_model->chains_begin(); chain != this->m_model->chains_end(); ++chain) {
        if (chain->chain_identifier() != residue_info.chain_name[0])
          continue;
        for (auto residue = chain->residues_begin(); residue != chain->residues_end(); ++residue)
          if (residue->residue_sequence_number() == residue_info.seqnum && residue->insertion_code() == ins_code)
            for (auto atom = residue->atoms_begin(); atom != residue->atoms_end(); ++atom)
              if (atom->atom_name() == atom_name)
                return true;
      }
      return false;
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c1p, int ter, bool phosphate) const {
 
        // Here the backbone requires distinguishing DNA from RNA (the latter has a ribose 2' OH)
        // This distinction is made based on PDB residue name.
        bool is_dna = (residue_info.name.size() == 2 && residue_info.name[0] == 'D');

        if(this->m_coarse_level < 2) {
  
            c1p = this->make_atom(residue_info, S, "C1'", ter);
            Particle_rep p, op1, op2;
            if (phosphate) {
              p = this->make_atom(residue_info, S, "P", ter);
              op1 = this->make_atom(residue_info, S, "OP1", ter);
              op2 = this->make_atom(residue_info, S, "OP2", ter);
            }
            Particle_rep o5p = this->make_atom(residue_info, S, "O5'", ter);
            Particle_rep c5p = this->make_atom(residue_info, S, "C5'", ter);
            Particle_rep c4p = this->make_atom(residue_info, S, "C4'", ter);
            Particle_rep c3p = this->make_atom(residue_info, S, "C3'", ter);
            Particle_rep c2p = this->make_atom(residue_info, S, "C2'", ter);
            Particle_rep o4p = this->make_atom(residue_info, S, "O4'", ter);
            Particle_rep o3p = this->make_atom(residue_info, S, "O3'", ter);
            Particle_rep o2p; // Declare o2p for RNA, it will remain unused for DNA
               
            if (!is_dna) {
      		o2p = this->make_atom(residue_info, S, "O2'", ter);
         		S.add_bond(c2p, o2p);
      	  }
            if (phosphate) {
              S.add_bond(op1, p);
              S.add_bond(op2, p, Molecular_covalent_structure::DOUBLE_BOND); // Pick op2 over op1 arbitrarily
              S.add_bond(p, o5p);
            }
            S.add_bond(o5p, c5p);
            S.add_bond(c5p, c4p);
            S.add_bond(c4p, c3p);
            S.add_bond(c3p, c2p);
            S.add_bond(c2p, c1p);
            S.add_bond(c1p, o4p);
            S.add_bond(c4p, o4p);
            S.add_bond(c3p, o3p);
      
            if(this->m_coarse_level < 1) {
              Particle_rep h1p = this->make_atom(residue_info, S, "H1'", ter);
              Particle_rep h2p = this->make_atom(residue_info, S, "H2'", ter);
              Particle_rep h3p = this->make_atom(residue_info, S, "H3'", ter);
              Particle_rep h4p = this->make_atom(residue_info, S, "H4'", ter);
              Particle_rep h5p = this->make_atom(residue_info, S, "H5'", ter);
              Particle_rep h5pp = this->make_atom(residue_info, S, "H5''", ter);
              S.add_bond(c1p, h1p);
              S.add_bond(c2p, h2p);

              if (is_dna) {
                // The RNA ribose has an O2' hydroxyl -- DNA is 02' deoxygenated RNA
                Particle_rep h2pp = this->make_atom(residue_info, S, "H2''", ter);
                S.add_bond(c2p, h2pp);
              } else {
                Particle_rep ho2p = this->make_atom(residue_info, S, "HO2'", ter);
                S.add_bond(o2p, ho2p);
              }

              S.add_bond(c3p, h3p);
              S.add_bond(c4p, h4p);
              S.add_bond(c5p, h5p);
              S.add_bond(c5p, h5pp);
            }
  
            // bb is defined as the pair (first, last) nodes of the backbone_unit (the two terminal nodes): the
            // phosphorus, or O5' without phosphate (5' end)
            return std::make_pair(phosphate ? p : o5p, o3p);

		} else {

            std::cerr << "Error : Unimplemented coarse-graining level in building NA residue " << residue_info.name << " number " << residue_info.seqid << " in chain " << residue_info.chain_name << ". Aborting the current covalent structure building." << std::endl;

			exit(0);

        }
   }
 

   template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep anchor, int ter, bool& b) const {
      std::string residue_name = residue_info.name;

      if (residue_name == "U" || residue_name == "DU") { this->make_uracil(residue_info, S, anchor, ter); }
      else if (residue_name == "T" || residue_name == "DT") { this->make_thymine(residue_info, S, anchor, ter); }
      else if (residue_name == "C" || residue_name == "DC") { this->make_cytosine(residue_info, S, anchor, ter); }
      else if (residue_name == "G" || residue_name == "DG") { this->make_guanosine(residue_info, S, anchor, ter); }
      else if (residue_name == "A" || residue_name == "DA") { this->make_adenosine(residue_info, S, anchor, ter); }
      else {
        std::cerr << "Error : residue " << residue_name << " number " << residue_info.seqid << " in chain " << residue_info.chain_name << " is not a conventional residue. Aborting the current covalent structure building." << std::endl;
	b = false; // xfc: fixed this serious omission !!!
        return false;
      }
      return true;
    }

	
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_uracil(Residue& residue, Molecular_covalent_structure& S, Particle_rep c1p, int ter)const
    {
      // Note: No coarse-graining level above 1 implemented
      
      Particle_rep n1 = this->make_atom(residue, S, "N1", ter);
      Particle_rep c2 = this->make_atom(residue, S, "C2", ter);
      Particle_rep o2 = this->make_atom(residue, S, "O2", ter);
      Particle_rep n3 = this->make_atom(residue, S, "N3", ter);
      Particle_rep c4 = this->make_atom(residue, S, "C4", ter);
      Particle_rep o4 = this->make_atom(residue, S, "O4", ter);
      Particle_rep c5 = this->make_atom(residue, S, "C5", ter);
      Particle_rep c6 = this->make_atom(residue, S, "C6", ter);
      S.add_bond(c1p, n1);
      S.add_bond(n1, c2);
      S.add_bond(c2, n3);
      S.add_bond(n3, c4);
      S.add_bond(c4, c5);
      S.add_bond(c5, c6, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c2, o2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c4, o4, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c6, n1);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep h3 = this->make_atom(residue, S, "H3", ter);
      Particle_rep h5 = this->make_atom(residue, S, "H5", ter);
      Particle_rep h6 = this->make_atom(residue, S, "H6", ter);
      S.add_bond(n3, h3);
      S.add_bond(c5, h5);
      S.add_bond(c6, h6);

      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_thymine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c1p, int ter) const
    {
      // Note: No coarse-graining level above 1 implemented
       
      Particle_rep n1 = this->make_atom(residue, S, "N1", ter);
      Particle_rep c2 = this->make_atom(residue, S, "C2", ter);
      Particle_rep o2 = this->make_atom(residue, S, "O2", ter);
      Particle_rep n3 = this->make_atom(residue, S, "N3", ter);
      Particle_rep c4 = this->make_atom(residue, S, "C4", ter);
      Particle_rep o4 = this->make_atom(residue, S, "O4", ter);
      Particle_rep c5 = this->make_atom(residue, S, "C5", ter);
      Particle_rep c6 = this->make_atom(residue, S, "C6", ter);
      Particle_rep c7 = this->make_atom(residue, S, "C7", ter);
      S.add_bond(c1p, n1);
      S.add_bond(n1, c2);
      S.add_bond(c2, n3);
      S.add_bond(n3, c4);
      S.add_bond(c4, c5);
      S.add_bond(c5, c6, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c2, o2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c4, o4, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c6, n1);
      S.add_bond(c5, c7); // the methyl group of the thymine, on C5 (no H5)
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep h3 = this->make_atom(residue, S, "H3", ter);
      Particle_rep h6 = this->make_atom(residue, S, "H6", ter);
      Particle_rep h71 = this->make_atom(residue, S, "H71", ter);
      Particle_rep h72 = this->make_atom(residue, S, "H72", ter);
      Particle_rep h73 = this->make_atom(residue, S, "H73", ter);
      S.add_bond(n3, h3);
      S.add_bond(c6, h6);
      S.add_bond(c7, h71);
      S.add_bond(c7, h72);
      S.add_bond(c7, h73);

      return;
    }
	
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_cytosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c1p, int ter)const
    {
      // Note: No coarse-graining level above 1 implemented
      
      Particle_rep n1 = this->make_atom(residue, S, "N1", ter);
      Particle_rep c2 = this->make_atom(residue, S, "C2", ter);
      Particle_rep o2 = this->make_atom(residue, S, "O2", ter);
      Particle_rep n3 = this->make_atom(residue, S, "N3", ter);
      Particle_rep c4 = this->make_atom(residue, S, "C4", ter);
      Particle_rep n4 = this->make_atom(residue, S, "N4", ter);
      Particle_rep c5 = this->make_atom(residue, S, "C5", ter);
      Particle_rep c6 = this->make_atom(residue, S, "C6", ter);
      S.add_bond(c1p, n1);
      S.add_bond(n1, c2);
      S.add_bond(c2, n3);
      S.add_bond(n3, c4);
      S.add_bond(c4, c5);
      S.add_bond(c5, c6, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c2, o2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c4, n4);
      S.add_bond(c6, n1);
      
      if(this->m_coarse_level > 0)
        return;
      // N3 of the cytosine is not protonated (no H3)
      Particle_rep h5 = this->make_atom(residue, S, "H5", ter);
      Particle_rep h6 = this->make_atom(residue, S, "H6", ter);
      Particle_rep h41 = this->make_atom(residue, S, "H41", ter);
      Particle_rep h42 = this->make_atom(residue, S, "H42", ter);
      S.add_bond(n4, h41);
      S.add_bond(n4, h42);
      S.add_bond(c5, h5);
      S.add_bond(c6, h6);

      return;
    }
	
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_guanosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c1p, int ter)const
    {
      // Note: No coarse-graining level above 1 implemented
      
      Particle_rep n1 = this->make_atom(residue, S, "N1", ter);
      Particle_rep c2 = this->make_atom(residue, S, "C2", ter);
      Particle_rep n3 = this->make_atom(residue, S, "N3", ter);
      Particle_rep c4 = this->make_atom(residue, S, "C4", ter);
      Particle_rep c5 = this->make_atom(residue, S, "C5", ter);
      Particle_rep c6 = this->make_atom(residue, S, "C6", ter);
      Particle_rep n7 = this->make_atom(residue, S, "N7", ter);
      Particle_rep c8 = this->make_atom(residue, S, "C8", ter);
      Particle_rep n9 = this->make_atom(residue, S, "N9", ter);
      S.add_bond(c1p, n9);
      S.add_bond(n1, c2);
      S.add_bond(c2, n3, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(n3, c4);
      S.add_bond(c4, c5, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c5, c6);
      S.add_bond(c5, n7);
      S.add_bond(c6, n1);
      S.add_bond(n7, c8, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c8, n9);
      S.add_bond(c4, n9);

      Particle_rep n2 = this->make_atom(residue, S, "N2", ter);
      Particle_rep o6 = this->make_atom(residue, S, "O6", ter);
      S.add_bond(c2, n2);
      S.add_bond(c6, o6, Molecular_covalent_structure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep h1 = this->make_atom(residue, S, "H1", ter);
      Particle_rep h21 = this->make_atom(residue, S, "H21", ter);
      Particle_rep h22 = this->make_atom(residue, S, "H22", ter);
      Particle_rep h8 = this->make_atom(residue, S, "H8", ter);
      S.add_bond(n1, h1);
      S.add_bond(n2, h21);
      S.add_bond(n2, h22);
      S.add_bond(c8, h8);

      return;
    }
	
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure>::
    make_adenosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c1p, int ter)const
    {
      // Note: No coarse-graining level above 1 implemented.
       
      Particle_rep n1 = this->make_atom(residue, S, "N1", ter);
      Particle_rep c2 = this->make_atom(residue, S, "C2", ter);
      Particle_rep n3 = this->make_atom(residue, S, "N3", ter);
      Particle_rep c4 = this->make_atom(residue, S, "C4", ter);
      Particle_rep c5 = this->make_atom(residue, S, "C5", ter);
      Particle_rep c6 = this->make_atom(residue, S, "C6", ter);
      Particle_rep n7 = this->make_atom(residue, S, "N7", ter);
      Particle_rep c8 = this->make_atom(residue, S, "C8", ter);
      Particle_rep n9 = this->make_atom(residue, S, "N9", ter);
      S.add_bond(c1p, n9);
      S.add_bond(n1, c2);
      S.add_bond(c2, n3, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(n3, c4);
      S.add_bond(c4, c5, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c5, c6);
      S.add_bond(c5, n7);
      S.add_bond(c6, n1);
      S.add_bond(n7, c8, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c8, n9);
      S.add_bond(c4, n9);

      Particle_rep n6 = this->make_atom(residue, S, "N6", ter);
      S.add_bond(c6, n6);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep h2 = this->make_atom(residue, S, "H2", ter);
      Particle_rep h61 = this->make_atom(residue, S, "H61", ter);
      Particle_rep h62 = this->make_atom(residue, S, "H62", ter);
      Particle_rep h8 = this->make_atom(residue, S, "H8", ter);
      S.add_bond(c2, h2);
      S.add_bond(n6, h61);
      S.add_bond(n6, h62);
      S.add_bond(c8, h8);

      return;
    }

 

 




  }//end namespace CSB
}//end namespace SBL

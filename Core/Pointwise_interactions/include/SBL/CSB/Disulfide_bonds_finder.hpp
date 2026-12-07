// Copyright (c) 2008-2017 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                
#ifndef _SBL_DISULFIDE_BONDS_FINDER_HPP_
#define _SBL_DISULFIDE_BONDS_FINDER_HPP_

#include <CGAL/squared_distance_3.h> //for 3D functions
#include <CGAL/centroid.h>
#include <boost/program_options/options_description.hpp>
#include <boost/serialization/vector.hpp>
#include <boost/iterator/filter_iterator.hpp>
#include <string>

/**
   \file Disulfide_bonds_finder.hpp

   \brief A small class which searches for disulfide bonds in a given structure.

   \author Romain Tetley

   \details 

   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

 */


namespace SBL
{
  namespace CSB
  {
    //List of classes
    template <class ParticleTraits> class T_Disulfide_bonds_finder;

    template <class ParticleTraits>
    class T_Disulfide_bonds_finder
    {

    public:
      
      typedef ParticleTraits                                         Particle_traits;
      typedef T_Disulfide_bonds_finder<Particle_traits>              Self;
      typedef typename Particle_traits::Molecular_system             Molecular_system;
      typedef typename Molecular_system::Residue                     Residue;
      typedef typename Residue::Atom                                 Atom;
      typedef typename Residue::Atoms_iterator                       Atoms_iterator;
      typedef typename Residue::Atoms_const_iterator                 Atoms_const_iterator;
      typedef typename Particle_traits::Get_geometric_representation Get_geometric_representation;
      typedef typename Get_geometric_representation::Point_3         Point_3;

      static double disulfide_bond_distance_threshold;
      struct Residue_info
      { 
        char chain;
        std::string resname;
        unsigned resid;
        char inscode;

        Residue_info() {};

        Residue_info(const Residue* res)
        {
          chain = res->chain_identifier();
          resname = res->residue_name();
          resid = res->residue_sequence_number();
          inscode = res->insertion_code();
        }

        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
        {
          ar & boost::serialization::make_nvp("Chain", chain);
          ar & boost::serialization::make_nvp("Residue_name", resname);
          ar & boost::serialization::make_nvp("Residue_sequence_number", resid);
          ar & boost::serialization::make_nvp("Insertion_code", inscode);
        }
      };

      struct Disulfide_bond
      {
        Residue_info cys_one;
        Residue_info cys_two;
        double distance;

        Disulfide_bond(const Residue* c_one, const Residue* c_two, double dist) : cys_one(c_one), cys_two(c_two), distance(dist) {};

        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
        {
          ar & boost::serialization::make_nvp("First_cystein", cys_one);
          ar & boost::serialization::make_nvp("Second_cystein", cys_two);
          ar & boost::serialization::make_nvp("Distance", distance);
        }

      };

      typedef std::vector<Disulfide_bond>                            Disulfide_bonds;

      typedef std::vector<const Residue*>                            Structure;  

    private:

      Structure m_struct;

      Disulfide_bonds m_disulfide_bonds;

      std::vector<int> m_ss_bonds_residues;
      

    public:

      inline T_Disulfide_bonds_finder(){};

      
    public:
      void find_disulfide_bonds(unsigned verbose=2, std::ostream& log = std::cout);

      template <class InputIterator>
      void add_residues(InputIterator begin, InputIterator end);

      std::vector<int> m_ss_bonds_residues_get() const;
      
      const Disulfide_bonds& get_disulfide_bonds(void)const;

      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version) const
      {
        ar & boost::serialization::make_nvp("Disulfide_bonds", this->m_disulfide_bonds);
      };


    private:

      bool is_cystein(const Residue& res) const;

      double compute_distance(const Residue& acidic, const Residue& basic) const;

      Point_3 get_sulfur_atom(const Residue& res) const;

      void record_disulfide_bond(const Residue* cys_one, const Residue* cys_two, double distance);

  
    
    };//end class T_Disulfide_bonds_finder

    //Implementation

    template <class ParticleTraits>
    template <class InputIterator>
    void
    T_Disulfide_bonds_finder<ParticleTraits>::
    add_residues(InputIterator begin, InputIterator end)
    {
      while(begin != end)
        {
          this->m_struct.push_back(&*begin);
          begin++;
        }
    }

    template <class ParticleTraits>
    double T_Disulfide_bonds_finder<ParticleTraits>::disulfide_bond_distance_threshold = 2.1;
      
    template <class ParticleTraits>
    const typename T_Disulfide_bonds_finder<ParticleTraits>::Disulfide_bonds&
    T_Disulfide_bonds_finder<ParticleTraits>::
    get_disulfide_bonds(void)const
    {
      return this->m_disulfide_bonds;
    }

    template <class ParticleTraits>
    void
    T_Disulfide_bonds_finder<ParticleTraits>::
    find_disulfide_bonds(unsigned verbose, std::ostream& log)
    {
      std::vector<const Residue*> cysteines;
      for(typename Structure::iterator it = this->m_struct.begin(); it != this->m_struct.end(); it++)
	if(this->is_cystein(**it))
	  cysteines.push_back(*it);

      for(std::size_t i = 0; i < cysteines.size(); i++)
	for(std::size_t j = i+1; j < cysteines.size(); j++)
	  {
	    double distance = this->compute_distance(*cysteines[i], *cysteines[j]);
	    // The SS Bond is about 2.05 Angstroms
	    if(distance < Self::disulfide_bond_distance_threshold)
	      {
          if(verbose > 2 ){
            log << "SS BOND: " << cysteines[i]->residue_name() << " " << cysteines[i]->residue_sequence_number() << cysteines[i]->insertion_code()
                << " <--> " << cysteines[j]->residue_name() << " " << cysteines[j]->residue_sequence_number() << cysteines[i]->insertion_code()
                << " distance: " << distance
                << std::endl;
          }
          m_ss_bonds_residues.push_back(cysteines[i]->residue_sequence_number());
          m_ss_bonds_residues.push_back(cysteines[j]->residue_sequence_number());
          this->record_disulfide_bond(cysteines[i], cysteines[j], distance);
	      }
	  }
    }
    
    template <class ParticleTraits>
    std::vector<int> T_Disulfide_bonds_finder<ParticleTraits>::m_ss_bonds_residues_get() const {
        return m_ss_bonds_residues;
    }


    template <class ParticleTraits>
    void
    T_Disulfide_bonds_finder<ParticleTraits>::
    record_disulfide_bond(const Residue* cys_one, const Residue* cys_two, double distance)
    {
      Disulfide_bond new_ss_bond(cys_one, cys_two, distance);
      this->m_disulfide_bonds.push_back(new_ss_bond);
    }

    template <class ParticleTraits>
    bool
    T_Disulfide_bonds_finder<ParticleTraits>::
    is_cystein(const Residue& res) const
    {
      if(res.residue_name().compare("CYS") != 0)
	return false;
      //We have to check that the sulfure atom in the CYS has a model
      //(in particular because of occupancy policies, sulfure can be
      //discarded)
      Atoms_const_iterator begin = res.atoms_begin();
      Atoms_const_iterator end = res.atoms_end();
      for(; begin != end; begin++)
	if(begin->atom_name().compare("SG") == 0)
	  return true;

      std::cerr << "Warning : SG atom of CYS " << res.residue_sequence_number() << res.insertion_code() << " in chain " << res.chain().chain_identifier() << " has no model, the CYS will not be used in disulfide bonds calculations. Hints : check that SG is defined in the input file and that the occupancy factor is coherent with the occupancy policy." << std::endl;
      return false;
    }

    template <class ParticleTraits>
    double
    T_Disulfide_bonds_finder<ParticleTraits>::
    compute_distance(const Residue& cys_one, const Residue& cys_two) const
    {
      Point_3 sulfur_one = this->get_sulfur_atom(cys_one);
      Point_3 sulfur_two = this->get_sulfur_atom(cys_two);
      double distance = CGAL::squared_distance(sulfur_one, sulfur_two);

      return std::sqrt(distance);
    }

    template <class ParticleTraits>
    typename T_Disulfide_bonds_finder<ParticleTraits>::Point_3
    T_Disulfide_bonds_finder<ParticleTraits>::
    get_sulfur_atom(const Residue& res) const 
    {
      assert(this->is_cystein(res));

      Atoms_const_iterator begin = res.atoms_begin();
      Atoms_const_iterator end = res.atoms_end();
      for(; begin != end; begin++)
        {
          if(begin->atom_name().compare("SG") == 0)
            return Point_3(begin->x(), begin->y(), begin->z());
        } 
      assert(false);
      return Point_3(0, 0, 0);
    }


  }//end namespace CSB
}//end namespace SBL


#endif



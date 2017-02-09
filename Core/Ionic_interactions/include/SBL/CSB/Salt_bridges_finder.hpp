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
#ifndef _SBL_CSB_SALT_BRIDGES_FINDER_HPP_
#define _SBL_CSB_SALT_BRIDGES_FINDER_HPP_

#include <CGAL/squared_distance_3.h> //for 3D functions
#include <CGAL/centroid.h>
#include <boost/program_options/options_description.hpp>
#include <boost/serialization/vector.hpp>
#include <string>

/**
   \file Salt_bridges_finder.hpp

   \brief A small class which searches for salt bridges in a given structure.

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
    template <class ParticleTraits> class T_Salt_bridges_finder;

    template <class ParticleTraits>
    class T_Salt_bridges_finder
    {

    public:

      typedef ParticleTraits                                         Particle_traits;

      typedef T_Salt_bridges_finder<Particle_traits>                 Self;

      typedef typename Particle_traits::Molecular_system             Molecular_system;

      typedef typename Molecular_system::Residue                     Residue;

      typedef typename Residue::Atoms_iterator                       Atoms_iterator;

      typedef typename Residue::Atoms_const_iterator                 Atoms_const_iterator;

      typedef typename Particle_traits::Get_geometric_representation Get_geometric_representation;

      typedef typename Get_geometric_representation::Point_3         Point_3;

      struct Residue_info
      { 
        char chain;
        std::string resname;
        unsigned resid;

        Residue_info() {};

        Residue_info(const Residue* res)
        {
          chain = res->chain_identifier();
          resname = res->residue_name();
          resid = res->residue_sequence_number();
        }

        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
        {
          ar & boost::serialization::make_nvp("Chain", chain);
          ar & boost::serialization::make_nvp("Residue_name", resname);
          ar & boost::serialization::make_nvp("Residue_sequence_number", resid);
        }
      };

      struct Salt_bridge
      {
        Residue_info acidic_residue;
        Residue_info basic_residue;
        double distance;

        Salt_bridge(const Residue* acidic, const Residue* basic, double dist) : acidic_residue(acidic), basic_residue(basic), distance(dist) {};

        template <class Archive>
        inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
        {
          ar & boost::serialization::make_nvp("Acidic_residue", acidic_residue);
          ar & boost::serialization::make_nvp("Basic_residue", basic_residue);
          ar & boost::serialization::make_nvp("Distance", distance);
        }

      };

      typedef std::vector<Salt_bridge>                               Salt_bridges;

      typedef std::vector<const Residue*>                            Structure;  

    private:

      Structure m_struct;

      Salt_bridges m_salt_bridges;

    public:

      static double s_threshold;

      static bool s_use_center_of_mass;

    public:

      inline T_Salt_bridges_finder(){};

    public:

      boost::program_options::options_description add_options(void) const;

      void find_salt_bridges(void);

      template <class InputIterator>
      void add_residues(InputIterator begin, InputIterator end);

      
      const Salt_bridges& get_salt_bridges(void)const;

      template <class Archive>
      inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version) const
      {
        ar & boost::serialization::make_nvp("Salt_bridges", this->m_salt_bridges);
      };


    private:

      bool is_acidic_residue(const Residue& res) const;

      bool is_basic_residue(const Residue& res) const;


      double compute_distance(const Residue& acidic, const Residue& basic) const;

      Point_3 get_center_of_mass(const std::vector<Point_3>& points) const;

      void get_charged_atoms_for_basic_residues(const Residue& res, std::vector<Point_3>& atoms_as_points) const;

      void get_charged_atoms_for_acidic_residues(const Residue& res, std::vector<Point_3>& atoms_as_points) const;

      void record_salt_bridge(const Residue* acidic, const Residue* basic, double distance);
    
    };//end class T_Salt_bridges_finder

    //Implementation

    template <class ParticleTraits>
    double T_Salt_bridges_finder<ParticleTraits>::s_threshold = 4;

    template <class ParticleTraits>
    bool T_Salt_bridges_finder<ParticleTraits>::s_use_center_of_mass = false;

    template <class ParticleTraits>
    boost::program_options::options_description
    T_Salt_bridges_finder<ParticleTraits>::
    add_options() const
    {
      boost::program_options::options_description options("Salt bridges finder");
      options.add_options()
        ("threshold, t",
         boost::program_options::value<double>(&this->s_threshold)->default_value(4.0),
         "Distance threshold for salt bridges.")
        ("use-center-of-mass",
         boost::program_options::bool_switch(&this->s_use_center_of_mass),
         "Use the center of mass for distance calculations.");

      return options;
    }

    template <class ParticleTraits>
    template <class InputIterator>
    void
    T_Salt_bridges_finder<ParticleTraits>::
    add_residues(InputIterator begin, InputIterator end)
    {
      while(begin != end)
        {
          this->m_struct.push_back(&*begin);
          begin++;
        }
    }
      
    template <class ParticleTraits>
    const typename T_Salt_bridges_finder<ParticleTraits>::Salt_bridges&
    T_Salt_bridges_finder<ParticleTraits>::
    get_salt_bridges(void)const
    {
      return this->m_salt_bridges;
    }

    template <class ParticleTraits>
    void
    T_Salt_bridges_finder<ParticleTraits>::
    find_salt_bridges()
    {
      for(typename Structure::iterator it_one = this->m_struct.begin();
          it_one != this->m_struct.end();
          it_one++)
        {
          if(this->is_acidic_residue(**it_one))
            {
              for(typename Structure::iterator it_two = this->m_struct.begin();
                  it_two != this->m_struct.end();
                  it_two++)
                {
                  if(this->is_basic_residue(**it_two))
                    {
                      double distance = this->compute_distance(**it_one, **it_two);
                      if(distance < this->s_threshold)
                        {
                          // std::cout << "SALT BRIDGE: " << (*it_one)->residue_name() << " " << (*it_one)->residue_sequence_number()
                                    // << " <--> " << (*it_two)->residue_name() << " " << (*it_two)->residue_sequence_number()
                                    // << std::endl;
                          this->record_salt_bridge(*it_one, *it_two, distance);
                        }
                    }
                }
            }
        }
    }

    template <class ParticleTraits>
    void
    T_Salt_bridges_finder<ParticleTraits>::
    record_salt_bridge(const Residue* acidic, const Residue* basic, double distance)
    {
      Salt_bridge new_bridge(acidic, basic, distance);
      this->m_salt_bridges.push_back(new_bridge);
    }

    template <class ParticleTraits>
    bool
    T_Salt_bridges_finder<ParticleTraits>::
    is_acidic_residue(const Residue& res) const
    {
      return  res.residue_name() == "ASP" | res.residue_name() == "GLU";
    }

    template <class ParticleTraits>
    bool
    T_Salt_bridges_finder<ParticleTraits>::
    is_basic_residue(const Residue& res) const
    {
      return res.residue_name() == "ARG" | res.residue_name() == "LYS" | res.residue_name() == "HIS"; 
    }

    template <class ParticleTraits>
    double
    T_Salt_bridges_finder<ParticleTraits>::
    compute_distance(const Residue& acidic, const Residue& basic) const
    { 

      //We use CGAL::Point_3 as a geometric model for atoms
      std::vector<Point_3> a_atoms, b_atoms;

      // We get the charged atoms as Point_3
      get_charged_atoms_for_acidic_residues(acidic, a_atoms);
      get_charged_atoms_for_basic_residues(basic, b_atoms);

      // It might be that the PDB file is incomplete... We must not record
      // a salt bridge then
      if(a_atoms.empty() | b_atoms.empty())
        return std::numeric_limits<double>::max();

      // The user can choose which strategy to use (either min distance or
      // center of mass).
      if(this->s_use_center_of_mass)
        {
          Point_3 a, b;
          a = this->get_center_of_mass(a_atoms);
          b = this->get_center_of_mass(b_atoms);
          return std::sqrt(CGAL::squared_distance(a, b));
        }
      else
        {
          double min_distance = std::numeric_limits<double>::max();
          for(typename std::vector<Point_3>::iterator it_one = a_atoms.begin();
              it_one != a_atoms.end();
              it_one++)
            {
              for(typename std::vector<Point_3>::iterator it_two = b_atoms.begin();
                  it_two != b_atoms.end();
                  it_two++)
                {
                  double new_distance = CGAL::squared_distance(*it_one, *it_two);
                  if(new_distance < min_distance)
                    min_distance = new_distance; 
                }
            }
          return std::sqrt(min_distance);
        }
    }



    template <class ParticleTraits>
    typename T_Salt_bridges_finder<ParticleTraits>::Point_3
    T_Salt_bridges_finder<ParticleTraits>::
    get_center_of_mass(const std::vector<Point_3>& points) const
    {
      return CGAL::centroid(points.begin(), points.end(), CGAL::Dimension_tag<0>());
    }

    template <class ParticleTraits>
    void
    T_Salt_bridges_finder<ParticleTraits>::
    get_charged_atoms_for_basic_residues(const Residue& res, std::vector<Point_3>& atoms_as_points) const
    {
      Atoms_const_iterator begin = res.atoms_begin();
      Atoms_const_iterator end = res.atoms_end();
      for(; begin != end; begin++)
        {
          if(res.residue_name().compare("ARG"))
            {
              if(begin->atom_name().compare("NH1") == 0 || begin->atom_name().compare("NH2") == 0)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
              if(begin->atom_name().compare("CZ") == 0 && this->s_use_center_of_mass)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
            }
          if(res.residue_name().compare("LYS") == 0)
            {
              if(begin->atom_name().compare("NZ") == 0)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
              if(begin->atom_name().compare("CE") == 0 && this->s_use_center_of_mass)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
            }

          if(res.residue_name().compare("HIS") == 0)
            {
              if(begin->atom_name().compare("ND1") == 0 || begin->atom_name().compare("NE2") == 0)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
              if((begin->atom_name().compare("CG") == 0 || begin->atom_name().compare("CD1") == 0 || begin->atom_name().compare("CE2") == 0) && this->s_use_center_of_mass)
                atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
            }
        }
    };

    template <class ParticleTraits>
    void
    T_Salt_bridges_finder<ParticleTraits>::
    get_charged_atoms_for_acidic_residues(const Residue& res, std::vector<Point_3>& atoms_as_points) const
    {
      Atoms_const_iterator begin = res.atoms_begin();
      Atoms_const_iterator end = res.atoms_end();
      for(; begin != end; begin++)
        {
          if(res.residue_name().compare("ASP") == 0)
            if(begin->atom_name().compare("OD2") == 0)
              atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));

          if(res.residue_name().compare("GLU") == 0)
            if(begin->atom_name().compare("OE2") == 0)
              atoms_as_points.push_back(Point_3(begin->x(), begin->y(), begin->z()));
        }
    };

  }//end namespace CSB
}//end namespace SBL


#endif



#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP_

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

#ifndef _BOOST_ITERATOR_COUNTING_ITERAOR_HPP_
#define _BOOST_ITERATOR_COUNTING_ITERAOR_HPP_
#include <boost/iterator/counting_iterator.hpp>
#endif

namespace SBL
{

  namespace CSB
  {


    struct Particle_info_for_force_field_optimal
    {
      //int particle_type_index;//this index is defined in the force field!
      //! Sequence number of the residue containing the particle
      //int         res_id;

      unsigned int non_bonded_parameters_index;

      //! Residue name (3 letters code)
      //std::string res_name;

      //! Atom name (not the element)
      //std::string atom_name;

      //! Chain identifier containing the particle
      //char        chain_id;

    };//end class Particle_info_for_force_field




    class T_Molecular_covalent_structure_optimal
    {

      //Types

    public:

      typedef T_Molecular_covalent_structure_optimal Self;


      //required typedefs and structs
    public:

      typedef Particle_info_for_force_field_optimal  Particle_info;
      typedef unsigned int Particle_rep;

      enum Bond_type
	{
	  SIMPLE_BOND = 1,
	  DOUBLE_BOND = 2,
	  TRIPLE_BOND = 3
	};

      struct Bond_rep{
        Particle_rep atom_1,atom_2;
        Bond_type    bond_type;
        unsigned int parameter_index;
      };

      struct Bond_angle_rep{
        Particle_rep atom_1,atom_2,atom_3;
        Bond_type    bon_type;
        unsigned int parameter_index;
      };

      struct Torsion_angle_rep{
        Particle_rep atom_1,atom_2,atom_3,atom_4;
        unsigned int number_of_periods;
        unsigned int parameter_index;
      };


      typedef boost::iterators::counting_iterator<int>                           Particles_iterator;
      typedef std::vector<Bond_rep>::const_iterator                              Bonds_iterator;
      typedef std::vector<Bond_angle_rep>::const_iterator                        Bond_angles_iterator;
      //typedef std::vector<Bond_angle_rep>::const_iterator                        Improper_angles_iterator;
      typedef std::vector<Torsion_angle_rep>::const_iterator                     Dihedral_angles_iterator;

      typedef void Improper_angles_iterator;
      typedef void Incident_bonds_iterator;

    public:

      std::vector<Particle_info_for_force_field_optimal> particles_vec;
      std::vector<Bond_rep>                              bonds_rep_vec;
      std::vector<Bond_angle_rep>                        bond_angle_rep_vec;
      std::vector<Bond_angle_rep>                        improper_angle_vec;
      std::vector<Torsion_angle_rep>                     dihedral_angle_rep_vec;
      //TODO:imprper

      //these vectors stores whether 2 atoms are bounded or 14 for LJ14 and Coulomb14 non bounded stuff
      //note: std::vector<bool> is not a container! It's some special black magic which packs the bool as tight as possible in memory
      //so this should have a small memory footprint, hopefully not destroying the cache...
      std::vector<bool> are_12;
      std::vector<bool> are_13;
      std::vector<bool> are_14;

      /*typedef boost::graph_traits<Covalent_structure_graph>                                               Covalent_structure_graph_traits;

	typedef typename Covalent_structure_graph_traits::vertex_descriptor                                 Particle_rep;

	typedef typename Covalent_structure_graph_traits::edge_descriptor                                   Bond_rep;

	typedef typename boost::tuple<Bond_rep, Bond_rep>                                                   Bond_angle_rep;

	typedef typename boost::tuple<Bond_rep, Bond_rep, Bond_rep>                                         Torsion_angle_rep;*/

      //class Has_model;

      //Check that if mapped, the positions of the particles is
      //increasing in the input bond or angle.
      //class Is_valid;

      //class Make_valid;

      //Here, we should iterate only over particles having a model.
      /*typedef typename Covalent_structure_graph_traits::vertex_iterator                                   Particles_iterator_base;

	typedef boost::filter_iterator<Has_model, Particles_iterator_base>                                  Particles_iterator;

	typedef typename Covalent_structure_graph_traits::edge_iterator                                     Bonds_iterator_base;

	typedef boost::filter_iterator<Has_model, Bonds_iterator_base>                                      Bonds_iterator_filtered;

	typedef boost::transform_iterator<Make_valid, Bonds_iterator_filtered>                              Bonds_iterator;

	typedef typename Covalent_structure_graph_traits::out_edge_iterator                                 Incident_bonds_iterator_base;

	typedef boost::filter_iterator<Has_model, Incident_bonds_iterator_base>                             Incident_bonds_iterator;

	class Bond_angles_iterator_base;

	typedef boost::filter_iterator<Is_valid, Bond_angles_iterator_base>                                 Bond_angles_iterator;

	class Dihedral_angles_iterator_base;

	typedef boost::filter_iterator<Is_valid, Dihedral_angles_iterator_base>                             Dihedral_angles_iterator;

	class Improper_angles_iterator_base;

	typedef boost::filter_iterator<Is_valid, Improper_angles_iterator_base>                             Improper_angles_iterator;

	private:

	class Label_writer;

	typedef std::map<ParticleInfo, Particle_rep>                                                        Info_map;*/

      //! \name Attributes
      //! @{

      /*private:

	Covalent_structure_graph             m_graph;

	std::vector<int>                     m_vertex_to_conformation_pos;

	Info_map                             m_info_map;*/


      //! @}
      //! \name Accessors
      //! @{

    public:

      //inline const Covalent_structure_graph& get_graph(void)const;

      //inline Covalent_structure_graph& get_graph(void);

      inline bool are_1_4(const Particle_rep& p,const Particle_rep& q) const{
        return are_14[p * particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline bool are_1_3(const Particle_rep& p,const Particle_rep& q)const{
        return are_13[p * particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline bool are_1_2(const Particle_rep& p,const Particle_rep& q)const{
        return are_12[p * particles_vec.size() + q]; //TODO remove the .size by a precomputed constant?
      }

      inline unsigned get_number_of_particles(void)const;

      inline unsigned get_number_of_modeled_particles(void)const;

      inline unsigned get_number_of_bonds(void)const;

      inline unsigned get_number_of_modeled_bonds(void)const;

      inline Particle_info get_particle_info(Particle_rep p)const{
        return particles_vec[p];
      }

      inline std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b)const;

      Bond_rep get_bond(Bond_angle_rep b,unsigned i)const;

      Bond_rep get_bond(Torsion_angle_rep b,unsigned i)const;

      inline Particle_rep get_particle_rep(Bond_rep b, unsigned i)const;

      inline Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i)const;

      inline Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i)const;

      /*inline std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q)const;

	inline Bond_rep get_mirror_bond_rep(Bond_rep u)const;

	inline std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2)const;

	inline std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3)const;

	inline std::pair<bool, Particle_rep> find_particle(const ParticleInfo& info)const;

	inline bool has_model(Particle_rep p)const;*/

      inline int get_model_position(Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_x(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_y(const Conformation& C, Particle_rep p)const;

      template <class Conformation>
      inline typename SBL::Models::T_Conformation_traits<Conformation>::FT get_z(const Conformation& C, Particle_rep p)const;

      //! @}
      //! \name Modifiers
      //! @{

      /*public:

      //! Add a new particle in the covalent structure corresponding to the ith particle in a given conformation of the molecule.
      inline Particle_rep add_particle(const ParticleInfo& info);

      inline std::pair<Bond_rep, bool> add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type = SIMPLE_BOND);

      inline void set_particle_position(Particle_rep p, int position);*/

      //! @}
      //! \name Traversal
      //! @{

    public:

      inline Particles_iterator particles_begin(bool with_model = true)const;

      inline Particles_iterator particles_end(bool with_model = true)const;

      inline Bonds_iterator bonds_begin(bool with_model = true)const;

      inline Bonds_iterator bonds_end(bool with_model = true)const;

      /*inline Incident_bonds_iterator incident_bonds_begin(Particle_rep p, bool with_model = true)const;

	inline Incident_bonds_iterator incident_bonds_end(Particle_rep p, bool with_model = true)const;*/

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_begin(bool with_model = true)const;

      //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
      inline Bond_angles_iterator bond_angles_end(bool with_model = true)const;



      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_begin(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
      inline Dihedral_angles_iterator dihedral_angles_end(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      /*inline Improper_angles_iterator improper_angles_begin(bool with_model = true)const;

      //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
      inline Improper_angles_iterator improper_angles_end(bool with_model = true)const;*/

      //! @}
      //! \name Subgraphs
      //! @{

      /*public:

      //! Computes the connected components of this graph and returns one vertex for each connected component.
      template <class OutputIterator>
      inline OutputIterator get_molecules(OutputIterator out)const;

      //! Returns the ensemble of particles in the same molecule (i.e connected component) as p.
      template <class OutputIterator>
      inline OutputIterator get_particles_in_molecule(Particle_rep p, OutputIterator out)const;

      //! Builds a new covalent structure containing only the particles in the input range; note that no new copy of the information is created, and modifying the underlying graph of one covalent structure affects the other one.
      template <class InputIterator>
      inline Self get_sub_structure(InputIterator begin, InputIterator end);

      //! Builds a new covalent structure containing only the particles of the molecule containing p;
      inline Self get_molecule(Particle_rep p);

      //! @}
      //! \name Print
      //! @{

      public:

      std::ostream& print(std::ostream& out)const;*/

      //! @}

    };//end class T_Molecular_covalent_structure



    unsigned T_Molecular_covalent_structure_optimal::get_number_of_particles(void)const{
      return particles_vec.size();
    }

    unsigned T_Molecular_covalent_structure_optimal::get_number_of_modeled_particles(void)const{
      return particles_vec.size();
    }

    unsigned T_Molecular_covalent_structure_optimal::get_number_of_bonds(void)const{
      return bonds_rep_vec.size();
    }

    unsigned T_Molecular_covalent_structure_optimal::get_number_of_modeled_bonds(void)const{
      return bonds_rep_vec.size();
    }

    std::pair<T_Molecular_covalent_structure_optimal::Particle_rep, T_Molecular_covalent_structure_optimal::Particle_rep>
    T_Molecular_covalent_structure_optimal::get_particles(T_Molecular_covalent_structure_optimal::Bond_rep b)const{
      return {b.atom_1,b.atom_2};
    }

    T_Molecular_covalent_structure_optimal::Bond_rep
    T_Molecular_covalent_structure_optimal::get_bond(T_Molecular_covalent_structure_optimal::Bond_angle_rep b,unsigned i)const{

      T_Molecular_covalent_structure_optimal::Bond_rep bond;

      if(i == 0){
        bond.atom_1 = b.atom_1;
        bond.atom_2 = b.atom_2;
      }
      else{
        bond.atom_1 = b.atom_2;
        bond.atom_2 = b.atom_3;
      }

      return bond;
    }

    T_Molecular_covalent_structure_optimal::Bond_rep
    T_Molecular_covalent_structure_optimal::get_bond(T_Molecular_covalent_structure_optimal::Torsion_angle_rep b,unsigned i)const{

      T_Molecular_covalent_structure_optimal::Bond_rep bond;

      if(i == 0){
        bond.atom_1 = b.atom_1;
        bond.atom_2 = b.atom_2;
      }
      else if(i == 1){
        bond.atom_1 = b.atom_2;
        bond.atom_2 = b.atom_3;
      }
      else{
        bond.atom_1 = b.atom_3;
        bond.atom_2 = b.atom_4;
      }

      return bond;
    }

    T_Molecular_covalent_structure_optimal::Particle_rep
    T_Molecular_covalent_structure_optimal::get_particle_rep(T_Molecular_covalent_structure_optimal::Bond_rep b, unsigned i)const{
      assert(i < 2);
      if(i == 0)
        return b.atom_1;
      else
        return b.atom_2;
    }

    T_Molecular_covalent_structure_optimal::Particle_rep
    T_Molecular_covalent_structure_optimal::get_particle_rep(T_Molecular_covalent_structure_optimal::Bond_angle_rep b, unsigned i)const{
      assert(i < 3);
      T_Molecular_covalent_structure_optimal::Particle_rep p;
      switch(i)
	{
	case 0 : p = b.atom_1; break;
	case 1 : p = b.atom_2; break;
	case 2 : p = b.atom_3; break;
	default: assert(false);
	}

      return p;
    }

    T_Molecular_covalent_structure_optimal::Particle_rep
    T_Molecular_covalent_structure_optimal::get_particle_rep(T_Molecular_covalent_structure_optimal::Torsion_angle_rep b, unsigned i)const{
      assert(i < 4);
      T_Molecular_covalent_structure_optimal::Particle_rep p;
      switch(i)
	{
	case 0 : p = b.atom_1; break;
	case 1 : p = b.atom_2; break;
	case 2 : p = b.atom_3; break;
	case 3 : p = b.atom_4; break;
	default: assert(false);
	}

      return p;
    }

    /*std::pair<bool, T_Molecular_covalent_structure_optimal::Bond_rep>
      T_Molecular_covalent_structure_optimal::get_bond_rep(Particle_rep p, Particle_rep q)const{

      }

      T_Molecular_covalent_structure_optimal::Bond_rep
      T_Molecular_covalent_structure_optimal::get_mirror_bond_rep(T_Molecular_covalent_structure_optimal::Bond_rep u)const;

      std::pair<bool, T_Molecular_covalent_structure_optimal::Bond_angle_rep>
      T_Molecular_covalent_structure_optimal::get_bond_angle_rep(T_Molecular_covalent_structure_optimal::Bond_rep b_1, T_Molecular_covalent_structure_optimal::Bond_rep b_2)const;

      std::pair<bool, T_Molecular_covalent_structure_optimal::Torsion_angle_rep>
      T_Molecular_covalent_structure_optimal::get_torsion_angle_rep(T_Molecular_covalent_structure_optimal::Bond_rep b_1, T_Molecular_covalent_structure_optimal::Bond_rep b_2, T_Molecular_covalent_structure_optimal::Bond_rep b_3)const;

      std::pair<bool, T_Molecular_covalent_structure_optimal::Particle_rep>
      T_Molecular_covalent_structure_optimal::find_particle(const T_Molecular_covalent_structure_optimal::ParticleInfo& info)const;

      bool T_Molecular_covalent_structure_optimal::has_model(T_Molecular_covalent_structure_optimal::Particle_rep p)const;*/

    int T_Molecular_covalent_structure_optimal::get_model_position(T_Molecular_covalent_structure_optimal::Particle_rep p)const{
      return p; // TODO: check
    }

    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT T_Molecular_covalent_structure_optimal::get_x(const Conformation& C, T_Molecular_covalent_structure_optimal::Particle_rep p)const{
      return C[3*p];
    }

    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT T_Molecular_covalent_structure_optimal::get_y(const Conformation& C, T_Molecular_covalent_structure_optimal::Particle_rep p)const{
      return C[3*p + 1];
    }

    template <class Conformation>
    typename SBL::Models::T_Conformation_traits<Conformation>::FT T_Molecular_covalent_structure_optimal::get_z(const Conformation& C, T_Molecular_covalent_structure_optimal::Particle_rep p)const{
      return C[3*p + 2];
    }





    T_Molecular_covalent_structure_optimal::Particles_iterator T_Molecular_covalent_structure_optimal::particles_begin(bool with_model)const{
      return boost::iterators::counting_iterator<int>(0);//particles_vec.begin();
    }

    T_Molecular_covalent_structure_optimal::Particles_iterator T_Molecular_covalent_structure_optimal::particles_end(bool with_model)const{
      return boost::iterators::counting_iterator<int>(particles_vec.size());//particles_vec.end();
    }

    T_Molecular_covalent_structure_optimal::Bonds_iterator T_Molecular_covalent_structure_optimal::bonds_begin(bool with_model)const{
      return bonds_rep_vec.begin();
    }

    T_Molecular_covalent_structure_optimal::Bonds_iterator T_Molecular_covalent_structure_optimal::bonds_end(bool with_model)const{
      return bonds_rep_vec.end();
    }

    /*T_Molecular_covalent_structure_optimal::Incident_bonds_iterator T_Molecular_covalent_structure_optimal::incident_bonds_begin(Particle_rep p, bool with_model = true)const{

      }

      T_Molecular_covalent_structure_optimal::Incident_bonds_iterator T_Molecular_covalent_structure_optimal::incident_bonds_end(Particle_rep p, bool with_model = true)const;*/

    //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
    T_Molecular_covalent_structure_optimal::Bond_angles_iterator T_Molecular_covalent_structure_optimal::bond_angles_begin(bool with_model)const{
      return bond_angle_rep_vec.begin();
    }

    //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
    T_Molecular_covalent_structure_optimal::Bond_angles_iterator T_Molecular_covalent_structure_optimal::bond_angles_end(bool with_model)const{
      return bond_angle_rep_vec.end();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
    T_Molecular_covalent_structure_optimal::Dihedral_angles_iterator T_Molecular_covalent_structure_optimal::dihedral_angles_begin(bool with_model)const{
      return dihedral_angle_rep_vec.begin();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
    T_Molecular_covalent_structure_optimal::Dihedral_angles_iterator T_Molecular_covalent_structure_optimal::dihedral_angles_end(bool with_model)const{
      return dihedral_angle_rep_vec.end();
    }

    //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
    /*T_Molecular_covalent_structure_optimal::Improper_angles_iterator T_Molecular_covalent_structure_optimal::improper_angles_begin(bool with_model = true)const;

    //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
    T_Molecular_covalent_structure_optimal::Improper_angles_iterator T_Molecular_covalent_structure_optimal::improper_angles_end(bool with_model = true)const;*/


  }
}


#endif // MOLECULAR_COVALENT_STRUCTURE_OPTIMAL_HPP

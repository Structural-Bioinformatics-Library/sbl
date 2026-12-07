#pragma once

/**
   \file Molecular_covalent_structure.hpp
   \brief Generic representation of a covalent structure of a molecular conformation.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n

   <b>Dependency list</b> :


   <b>External Dependency list</b> :

   \li CGAL

   \li Boost
*/

#include <CGAL/utility.h>

#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/graph/subgraph.hpp>

#include <boost/tuple/tuple.hpp>
#include <boost/tuple/tuple_comparison.hpp>

#include <boost/iterator/filter_iterator.hpp>

#include <boost/graph/graphviz.hpp>

#include <SBL/CSB/Conformation_traits.hpp>
#include <SBL/CSB/Particle_info_biomolecules.hpp>
#include <SBL/CSB/Particle_info_traits.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

namespace SBL
{
    namespace CSB
    {

        enum MCS_type
        {
            BUILD_NONE,
            BUILD_PROTEIN,
            BUILD_NA
        };
        std::vector<std::string> MCS_type_str{"BUILD_NONE", "BUILD_PROTEIN", "BUILD_NA"};

        template <class ParticleInfo>
        class T_Molecular_covalent_structure;

        /*!
           \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure,
           Representation of the covalent structure of a molecular conformation.,
           \details It uses a boost graph for encoding that covalent structure and offers the possibility to access internal and cartesian coordinates of the structure.
           \tparam ParticleInfo Information to attached to the particle (default is a simple string). It should be comparable (less operator) and streamable.
           }
        */
        template <class Particle_info_ = std::string>
        class T_Molecular_covalent_structure
        {
        public:
            typedef Particle_info_ Particle_info;
            // TODO: It might be interesting to template the covalent structure by the Particle_info_traits rather that the Particle_info
            typedef T_Particle_info_traits<Particle_info> Particle_info_traits;

        private:
            typedef T_Molecular_covalent_structure<Particle_info> Self;

        public:
            enum Bond_type
            {
                SIMPLE_BOND = 1,
                DOUBLE_BOND = 2,
                TRIPLE_BOND = 3
            };

            typedef boost::subgraph<boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Particle_info, boost::property<boost::edge_index_t, int, Bond_type>>> Covalent_structure_graph;
            typedef boost::graph_traits<Covalent_structure_graph> Covalent_structure_graph_traits;

            // The following represenations are reps in the context of boost graphs
            typedef typename Covalent_structure_graph_traits::vertex_descriptor Particle_rep;
            typedef typename Covalent_structure_graph_traits::edge_descriptor Bond_rep;
            typedef typename boost::tuple<Bond_rep, Bond_rep> Bond_angle_rep;
            typedef typename boost::tuple<Bond_rep, Bond_rep, Bond_rep> Torsion_angle_rep;

            class Is_embedded;

            // Check that if mapped, the positions of the particles is increasing in the input bond or angle.
            class Is_valid;
            class Make_valid;

            // Iterators involving embedded particles only -- via filtered iterators
            typedef typename Covalent_structure_graph_traits::vertex_iterator Particles_iterator_base;
            typedef boost::filter_iterator<Is_embedded, Particles_iterator_base> Particles_iterator;

            // For bonds: tranformed iterators to make sure the canonical rep of the bond is returned
            typedef typename Covalent_structure_graph_traits::edge_iterator Bonds_iterator_base;
            typedef boost::filter_iterator<Is_embedded, Bonds_iterator_base> Bonds_iterator_filtered;
            typedef boost::transform_iterator<Make_valid, Bonds_iterator_filtered> Bonds_iterator;

            typedef typename Covalent_structure_graph_traits::out_edge_iterator Incident_bonds_iterator_base;
            typedef boost::filter_iterator<Is_embedded, Incident_bonds_iterator_base> Incident_bonds_iterator;

            class Bond_angles_iterator_base;
            typedef boost::filter_iterator<Is_valid, Bond_angles_iterator_base> Bond_angles_iterator;

            class Dihedral_angles_iterator_base;
            typedef boost::filter_iterator<Is_valid, Dihedral_angles_iterator_base> Dihedral_angles_iterator;

            typedef typename std::vector<Torsion_angle_rep>::const_iterator Improper_angles_iterator_base;
            typedef boost::filter_iterator<Is_valid, Improper_angles_iterator_base> Improper_angles_iterator;

        private:
            typedef typename Particle_info_traits::Less Particle_info_less;
            typedef std::map<Particle_info, Particle_rep, Particle_info_less> ParticleInfo_to_particleRep_map_type;
            typedef std::map<int, Particle_rep> AtomSerialNumber_to_particleRep_map_type;

            class Label_writer;

            //! @}
            //! \name Predicates
            //! @{

        public:
            /*!
             * \brief Check that p and q share a bond
             * \details Check a particle indentified by the Particle_rep p and a particle identified by the Particle_rep q share a bond.
             */
            inline bool are_1_2(Particle_rep p, Particle_rep q) const;

            /*!
             * \brief Check that p and q an incident particle
             * \details Check a particle indentified by the Particle_rep p and a particle identified by the Particle_rep q share an incident particle.
             */
            inline bool are_1_3(Particle_rep p, Particle_rep q) const;
            /*!
             * \brief Check that p and q share a common incident bond
             * \details Check a particle indentified by the Particle_rep p and a particle identified by the Particle_rep q share a common incident bond.
             */
            inline bool are_1_4(Particle_rep p, Particle_rep q) const;

            //! @}
            //! \name Accessors
            //! @{
        protected:
            std::map<char, MCS_type> m_build_types; // one build type for each chain: see e.g. 5i9f.pdb: on PROTEIN, one RNA

        public:
            void record_type(char chainid, MCS_type type)
            {
                std::map<char, MCS_type>::iterator it = m_build_types.find(chainid);
                assert(it == m_build_types.end());
                m_build_types.insert(std::make_pair(chainid, type));
            }

            MCS_type get_type(char chainid) const
            {
                std::map<char, MCS_type>::const_iterator it = m_build_types.find(chainid);
                assert(it != m_build_types.end());
                return (*it).second;
            }
            MCS_type get_my_chain_type() const
            {
                assert(m_build_types.size() == 1);
                std::map<char, MCS_type>::const_iterator it = m_build_types.begin();
                return (*it).second;
            }
            std::string get_my_chain_type_str() const
            {
                return MCS_type_str[get_my_chain_type()];
            }

            inline const Covalent_structure_graph &get_graph(void) const;
            inline Covalent_structure_graph &get_graph(void);

            /*!
             * /brief Provides the total number of particles
             * /details Returns the total number of particles in the graph (its number of vertices)
             * /returns an unsigned in counting the total number of particles in the graph
             */
            inline unsigned get_number_of_particles(void) const;
            /*!
             * \copydoc T_Molecular_covalent_strcuture::get_number_of_embedded_particles
             */
            inline unsigned get_number_of_modeled_particles(void) const;
            inline unsigned get_number_of_embedded_particles(void) const;

            inline bool is_fully_embedded(void) const;

            inline unsigned get_number_of_bonds(void) const;
            inline unsigned get_number_of_modeled_bonds(void) const;
            inline unsigned get_number_of_embedded_bonds(void) const;

            inline std::pair<Particle_rep, Particle_rep> get_particles(Bond_rep b) const;

            //! Get the (i+1)-th bond from a bond angle, with i = 0 or 1
            inline Bond_rep get_bond(Bond_angle_rep b, unsigned i) const;

            //! Get the (i+1)-th bond from a torsion angle, with i = 0,1 or 2
            inline Bond_rep get_bond(Torsion_angle_rep b, unsigned i) const;

            //! Get the (i+1)-th particle from a bond, with i = 0 or 1
            inline Particle_rep get_particle_rep(Bond_rep b, unsigned i) const;

            //! Get the (i+1)-th particle from a bond angle, with i = 0,1 or 2
            inline Particle_rep get_particle_rep(Bond_angle_rep b, unsigned i) const;

            //! Get the (i+1)-th particle from a torsion angle, with i = 0, 1, 2 or 3
            inline Particle_rep get_particle_rep(Torsion_angle_rep b, unsigned i) const;

            //! Get the bond represented by the two input particles, if any.
            inline std::pair<bool, Bond_rep> get_bond_rep(Particle_rep p, Particle_rep q) const;

            inline Bond_rep get_mirror_bond_rep(Bond_rep u) const;
            inline std::pair<bool, Bond_angle_rep> get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2) const;
            inline std::pair<bool, Torsion_angle_rep> get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3) const;

            //! Return the bond such that the smallest vertex index is first
            inline Bond_rep get_canonical_rep(Bond_rep b) const;

            //! Return the bond angle such that the smallest vertex index is first -- out of the first and third vertices
            inline Bond_angle_rep get_canonical_rep(Bond_angle_rep a) const;

            //! If a proper angle: second and third vertices sorted; if improper angle: central atom first, remaining three sorted
            inline Torsion_angle_rep get_canonical_rep(Torsion_angle_rep a) const;

            inline std::pair<bool, Particle_rep> find_particle(const Particle_info &info) const;

            inline bool has_model(Particle_rep p) const;

            inline bool is_embedded(Particle_rep p) const;

            inline int get_particle_linearPosition(Particle_rep p) const;
            //! Get the Particle_rep of an atom from the atom's serial number
            inline Particle_rep get_atom_serial_number_particle(int atom_serial_number) const;

            template <class Conformation>
            inline const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_x(const Conformation &C, Particle_rep p) const;

            template <class Conformation>
            inline typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_x(Conformation &C, Particle_rep p) const;

            template <class Conformation>
            inline const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_y(const Conformation &C, Particle_rep p) const;

            template <class Conformation>
            inline typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_y(Conformation &C, Particle_rep p) const;

            template <class Conformation>
            inline const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_z(const Conformation &C, Particle_rep p) const;

            template <class Conformation>
            inline typename SBL::CSB::T_Conformation_traits<Conformation>::FT &get_z(Conformation &C, Particle_rep p) const;

            //! @}
            //! \name Modifiers
            //! @{

        public:
            //! Add a new particle in the covalent structure corresponding to the ith particle in a given conformation of the molecule.
            inline Particle_rep add_particle(const Particle_info &info);

            inline void remove_particle(Particle_rep rep);

            //! Add a new bond to the covalent structure
            inline std::pair<Bond_rep, bool> add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type = SIMPLE_BOND);

            inline std::pair<bool, Torsion_angle_rep> add_improper_constraint(Particle_rep p, Particle_rep q, Particle_rep r, Particle_rep s);

            inline void set_particle_linear_position(Particle_rep p, int position) { this->m_particleRep_to_linearPosition[p] = position; }
            inline void set_atom_serial_number_particle(int atom_serial_number, Particle_rep p);

            //! @}
            //! \name Traversal
            //! @{

        public:
            /*!
              \brief Provides an iterator (on embedded or not particles
              \details If embedded is set to true, only the particleRep of embedded particles are
             */
            inline Particles_iterator particles_begin(bool is_embedded = true) const;

            inline Particles_iterator particles_end(bool is_embedded = true) const;

            inline Bonds_iterator bonds_begin(bool is_embedded = true) const;

            inline Bonds_iterator bonds_end(bool is_embedded = true) const;

            inline Incident_bonds_iterator incident_bonds_begin(Particle_rep p, bool is_embedded = true) const;

            inline Incident_bonds_iterator incident_bonds_end(Particle_rep p, bool is_embedded = true) const;

            //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
            inline Bond_angles_iterator bond_angles_begin(bool is_embedded = true) const;

            //! Iterate over the bond angles (u, v, w) so that u and v are the largest indices lower than w such that (u, v) and (v, w) are bonds.
            inline Bond_angles_iterator bond_angles_end(bool is_embedded = true) const;

            //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
            inline Dihedral_angles_iterator dihedral_angles_begin(bool is_embedded = true) const;

            //! Iterate over the torsion angles (u, v, w, t) so that u, v and w are the largest indices lower than t such that (u, v), (v, w) and (w, t) are bonds.
            inline Dihedral_angles_iterator dihedral_angles_end(bool is_embedded = true) const;

            //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
            inline Improper_angles_iterator improper_angles_begin(bool is_embedded = true) const;

            //! Iterate over the torsion angles (u, v, w, t) so that (u, v), (u, w) and (u, t) are bonds.
            inline Improper_angles_iterator improper_angles_end(bool is_embedded = true) const;

            //! @}
            //! \name Subgraphs
            //! @{

        public:
            //! Computes the connected components of this graph and returns one vertex for each connected component.
            template <class OutputIterator>
            inline OutputIterator get_molecules(OutputIterator out) const;

            //! Returns the ensemble of particles in the same molecule (i.e connected component) as p.
            template <class OutputIterator>
            inline OutputIterator get_particles_in_molecule(Particle_rep p, OutputIterator out) const;

            //! \brief The covalent structure of the particles in the input range, and of the bonds between them
            //  \details The new structure has its own copies of the particles and bonds: it does not depend on this
            //  structure, which may be changed or destroyed afterwards. Its embedded particles keep the order of their
            //  linear positions in this structure, renumbered from 0.
            template <class InputIterator>
            inline Self get_sub_structure(InputIterator begin, InputIterator end) const;

            //! \brief The same, built in S (whose previous content is lost); returns S
            template <class InputIterator>
            inline Self &get_sub_structure(InputIterator begin, InputIterator end, Self &S) const;

            //! \brief The covalent structure of the molecule (connected component) containing p, as get_sub_structure
            inline Self get_molecule(Particle_rep p) const;

            //! \brief The same, built in S (whose previous content is lost); returns S
            inline Self &get_molecule(Particle_rep p, Self &S) const;

            //! \brief The covalent structure of the chain chain_id, as get_sub_structure, with the build type of the chain
            //  \details Requires the Particle_info to have a chain_id member of type 'char'.
            inline Self get_chain(char chain_id) const;

            //! \brief The same, built in S (whose previous content is lost)
            void
            get_chain(char chain_id, Self &S) const;

            //! @}
            //! \name Print
            //! @{

        public:
            /*!
              /brief Writes to "out" the Molecular_covalent_structure in the graphviz format
            */
            std::ostream &print(std::ostream &out) const;

            //! @}

            //! \name Attributes
            //! @{

        private:
            //! Graph representation of the covalent structure : it can be subdivided in subgraphs with the following hierarchy : chains, residues, (backbone, sidechain)
            Covalent_structure_graph m_graph;

            // Mapping particleInfo to graph vertexId/particleRep
            ParticleInfo_to_particleRep_map_type m_particleInfo_to_particleRep;

            // Mapping the vertexId/particleRep (an int, actually), to the linear position used in the conformation
            std::vector<int> m_particleRep_to_linearPosition;

            // Mapping the atom serial number from the molecular  system to the particleRep
            AtomSerialNumber_to_particleRep_map_type m_atomSerialNumber_to_particleRep;
            // std::map<int, Particle_rep>             m_atomSerialNumber_to_particleRep;

            std::vector<Torsion_angle_rep> m_improper_constraints;
            //! @}
        }; // end class T_Molecular_covalent_structure

        // i===============================================================================
        // Implementation
        // i===============================================================================
        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Label_writer
        {
            const Covalent_structure_graph *m_graph;

        public:
            inline Label_writer(const Covalent_structure_graph *graph)
                : m_graph(graph)
            {
            }

        public:
            inline void operator()(std::ostream &out, Particle_rep p) const
            {
                out << "[label=\"";
                typename Particle_info_traits::Printer()(out, (*this->m_graph)[p]);
                out << "\"]";
            }

            inline void operator()(std::ostream &out, Bond_rep b) const
            {
                if ((*this->m_graph)[b] == DOUBLE_BOND)
                    out << "[color=\"black:white:black\"]";
            }

        }; // end class Label_writer

        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Is_embedded
        {
            const Self *m_self;
            bool m_is_embedded;

        public:
            Is_embedded(const Self *self = NULL, bool is_embedded = true)
                : m_self(self),
                  m_is_embedded(is_embedded)
            {
            }
            Is_embedded(const Is_embedded &other)
                : m_self(other.m_self),
                  m_is_embedded(other.m_is_embedded)
            {
            }
            bool operator()(Particle_rep p) const
            {
                return !this->m_is_embedded || this->m_self->is_embedded(p);
            }
            bool operator()(Bond_rep b) const
            {
                return (*this)(boost::target(b, this->m_self->m_graph)) &&
                       (*this)(boost::source(b, this->m_self->m_graph));
            }
        }; // end class Is_embedded

        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Is_valid
        {
            const Self *m_self;
            bool m_is_embedded;

        public:
            Is_valid(const Self *self = NULL, bool is_embedded = true)
                : m_self(self),
                  m_is_embedded(is_embedded)
            {
            }
            Is_valid(const Is_embedded &other)
                : m_self(other.m_self),
                  m_is_embedded(other.m_is_embedded)
            {
            }
            // no filter
            template <class T>
            bool operator()(T a) const
            {
                return true;
            }
            // bool operator()(const Bond_angle_rep& p)const{
            // 	return !this->m_is_embedded ||
            // 	  (this->m_self->is_embedded(this->m_self->get_particle_rep(p, 0)) &&
            // 	   this->m_self->is_embedded(this->m_self->get_particle_rep(p, 1)) &&
            // 	   this->m_self->is_embedded(this->m_self->get_particle_rep(p, 2)));
            // }
            // bool operator()(const Torsion_angle_rep& p)const{
            // 	return !this->m_is_embedded ||
            // 	  (this->m_self->is_embedded(this->m_self->get_particle_rep(p, 0)) &&
            // 	   this->m_self->is_embedded(this->m_self->get_particle_rep(p, 1)) &&
            // 	   this->m_self->is_embedded(this->m_self->get_particle_rep(p, 2)) &&
            // 	   this->m_self->is_embedded(this->m_self->get_particle_rep(p, 3)));
            // }

        }; // end class Is_valid

        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Make_valid
        {
            const Self *m_self;
            bool m_is_embedded;

        public:
            typedef Bond_rep result_type;
            Make_valid(const Self *self = NULL, bool is_embedded = true)
                : m_self(self),
                  m_is_embedded(is_embedded)
            {
            }
            Make_valid(const Is_embedded &other)
                : m_self(other.m_self),
                  m_is_embedded(other.m_is_embedded)
            {
            }
            Bond_rep operator()(Bond_rep b) const
            {
                if (!this->m_is_embedded)
                    return b;

                if (this->m_self->m_particleRep_to_linearPosition[boost::source(b, this->m_self->m_graph)] >
                    this->m_self->m_particleRep_to_linearPosition[boost::target(b, this->m_self->m_graph)])
                    return this->m_self->get_mirror_bond_rep(b);
                else
                    return b;
            }
        }; // end class Make_valid

        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator_base
        {
        public:
            typedef std::ptrdiff_t difference_type;              // almost always ptrdif_t
            typedef Bond_angle_rep value_type;                   // almost always T
            typedef Bond_angle_rep reference;                    // almost always T& or const T&
            typedef Bond_angle_rep *pointer;                     // almost always T* or const T*
            typedef std::forward_iterator_tag iterator_category; // usually std::forward_iterator_tag or similar

        private:
            const Self *m_C;

            Particles_iterator m_p_it;

            Incident_bonds_iterator m_lbond_it;

            Incident_bonds_iterator m_rbond_it;

            Incident_bonds_iterator m_ebond_it;

            Particles_iterator m_end_it;

            bool m_is_embedded;

        public:
            Bond_angles_iterator_base(const Bond_angles_iterator_base &it, bool is_embedded)
                : m_C(it.m_C),
                  m_p_it(it.m_p_it),
                  m_lbond_it(it.m_lbond_it),
                  m_rbond_it(it.m_rbond_it),
                  m_ebond_it(it.m_ebond_it),
                  m_end_it(it.m_end_it),
                  m_is_embedded(is_embedded)
            {
            }

            Bond_angles_iterator_base(const Self *C, const Particles_iterator &p_it, const Particles_iterator &end_it, bool is_embedded)
                : m_C(C),
                  m_p_it(p_it),
                  m_end_it(end_it),
                  m_is_embedded(is_embedded)
            {
            }

            Bond_angles_iterator_base &operator=(const Bond_angles_iterator_base &it)
            {
                this->m_C = it.m_C;
                this->m_p_it = it.m_p_it;
                this->m_lbond_it = it.m_lbond_it;
                this->m_rbond_it = it.m_rbond_it;
                this->m_ebond_it = it.m_ebond_it;
                this->m_end_it = it.m_end_it;
                this->m_is_embedded = it.m_is_embedded;
                return *this;
            }

            static Bond_angles_iterator_base make_begin(const Self &C, bool is_embedded = true)
            {
                Bond_angles_iterator_base it(&C, C.particles_begin(is_embedded), C.particles_end(is_embedded), is_embedded);

                // Find the first particle with at least two neighbors.
                while (it.m_p_it != it.m_end_it &&
                       std::distance(C.incident_bonds_begin(*it.m_p_it, is_embedded),
                                     C.incident_bonds_end(*it.m_p_it, is_embedded)) < 2)
                    it.m_p_it++;

                if (it.m_p_it == it.m_end_it)
                    return it;

                it.m_ebond_it = C.incident_bonds_end(*it.m_p_it, is_embedded);
                it.m_lbond_it = C.incident_bonds_begin(*it.m_p_it, is_embedded);
                it.m_rbond_it = it.m_lbond_it;
                it.m_rbond_it++;

                return it;
            }

            static Bond_angles_iterator_base make_end(const Self &C, bool is_embedded = true)
            {
                return Bond_angles_iterator_base(&C, C.particles_end(is_embedded), C.particles_end(is_embedded), is_embedded);
            }

            bool operator==(const Bond_angles_iterator_base &it) const
            {
                return (this->m_p_it == this->m_end_it && it.m_p_it == it.m_end_it) || (this->m_p_it == it.m_p_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
            }

            bool operator!=(const Bond_angles_iterator_base &it) const
            {
                return !(*this == it);
            }

        public:
            Bond_angles_iterator_base &operator++()
            {
                // If already at the end, do nothing
                if (this->m_p_it == this->m_end_it)
                    return *this;

                // Otherwise, increments the right bond
                this->m_rbond_it++;

                // If not at the end, returns this;
                if (this->m_rbond_it != this->m_ebond_it)
                    return *this;

                // Otherwise, increments the left bond
                this->m_lbond_it++;

                // If not at the end, set the right bond
                if (this->m_lbond_it != this->m_ebond_it)
                {
                    this->m_rbond_it = this->m_lbond_it;
                    this->m_rbond_it++;

                    // If not at the end, returns this;
                    if (this->m_rbond_it != this->m_ebond_it)
                        return *this;
                }

                do
                {
                    // In both cases, otherwise, increments the particle until a
                    // particle with two adjacent bonds is found:
                    do
                    {
                        this->m_p_it++;
                    } while (this->m_p_it != this->m_end_it &&
                             boost::degree(*this->m_p_it, this->m_C->m_graph) < 2);

                    // If at the end, returns this :
                    if (this->m_p_it == this->m_end_it)
                        return *this;

                    // If not at the end, set the left and right bonds:
                    this->m_ebond_it = this->m_C->incident_bonds_end(*this->m_p_it, this->m_is_embedded);
                    this->m_lbond_it = this->m_C->incident_bonds_begin(*this->m_p_it, this->m_is_embedded);
                    this->m_rbond_it = this->m_lbond_it;
                    if (this->m_rbond_it != this->m_ebond_it)
                        this->m_rbond_it++;

                    while (this->m_rbond_it == this->m_ebond_it && this->m_lbond_it != this->m_ebond_it)
                    {
                        this->m_lbond_it++;
                        this->m_rbond_it = this->m_lbond_it;
                        if (this->m_lbond_it != this->m_ebond_it)
                            this->m_rbond_it++;
                    }
                } while (this->m_lbond_it == this->m_ebond_it);

                return *this;
            }

            friend Bond_angles_iterator_base &operator++(Bond_angles_iterator_base &it, int)
            {
                return ++it;
            }
            reference operator*() const
            {
                Bond_angle_rep a(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_rbond_it);
                return a;
                // return this->m_C->get_canonical_rep(a);
            }
        }; // end class Bond_angles_iterator_base

        template <class ParticleInfo>
        class T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator_base
        {
        public:
            typedef std::ptrdiff_t difference_type;              // almost always ptrdif_t
            typedef Torsion_angle_rep value_type;                // almost always T
            typedef Torsion_angle_rep reference;                 // almost always T& or const T&
            typedef Torsion_angle_rep *pointer;                  // almost always T* or const T*
            typedef std::forward_iterator_tag iterator_category; // usually std::forward_iterator_tag or similar

        private:
            const Self *m_C;

            Bonds_iterator m_bond_it;

            Incident_bonds_iterator m_lbond_it;

            Incident_bonds_iterator m_rbond_it;

            Incident_bonds_iterator m_elbond_it;

            Incident_bonds_iterator m_erbond_it;

            Bonds_iterator m_end_it;

            bool m_is_embedded;

        public:
            Dihedral_angles_iterator_base(const Dihedral_angles_iterator_base &it, bool is_embedded)
                : m_C(it.m_C),
                  m_bond_it(it.m_bond_it),
                  m_lbond_it(it.m_lbond_it),
                  m_rbond_it(it.m_rbond_it),
                  m_elbond_it(it.m_elbond_it),
                  m_erbond_it(it.m_erbond_it),
                  m_end_it(it.m_end_it),
                  m_is_embedded(is_embedded)
            {
            }

            Dihedral_angles_iterator_base(const Self *C, const Bonds_iterator &bond_it, const Bonds_iterator &end_it, bool is_embedded)
                : m_C(C),
                  m_bond_it(bond_it),
                  m_end_it(end_it),
                  m_is_embedded(is_embedded)
            {
            }

            Dihedral_angles_iterator_base &operator=(const Dihedral_angles_iterator_base &it)
            {
                this->m_C = it.m_C;
                this->m_bond_it = it.m_bond_it;
                this->m_lbond_it = it.m_lbond_it;
                this->m_rbond_it = it.m_rbond_it;
                this->m_elbond_it = it.m_elbond_it;
                this->m_erbond_it = it.m_erbond_it;
                this->m_end_it = it.m_end_it;
                this->m_is_embedded = it.m_is_embedded;
                return *this;
            }

            // Internal
        private:
            bool is_valid_central_bond(void) const
            {
                return this->m_bond_it == this->m_end_it ||
                       (boost::degree(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_C->m_graph) >= 2 &&
                        boost::degree(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_C->m_graph) >= 2);
            }

            Dihedral_angles_iterator_base &set_valid_central_bond(void)
            {
                while (!this->is_valid_central_bond())
                    this->m_bond_it++;

                return *this;
            }

            Dihedral_angles_iterator_base &set_next_central_bond(void)
            {
                if (this->m_bond_it != this->m_end_it)
                {
                    do
                    {
                        this->m_bond_it++;
                    } while (!this->is_valid_central_bond());
                }

                return *this;
            }

            bool is_valid_left_bond(void) const
            {
                return this->m_lbond_it == this->m_elbond_it ||
                       boost::target(*this->m_lbond_it, this->m_C->m_graph) != boost::target(*this->m_bond_it, this->m_C->m_graph);
            }

            Dihedral_angles_iterator_base &set_valid_left_bond(void)
            {
                while (!this->is_valid_left_bond())
                    this->m_lbond_it++;

                return *this;
            }

            Dihedral_angles_iterator_base &set_next_left_bond(void)
            {
                if (this->m_lbond_it != this->m_elbond_it)
                {
                    do
                    {
                        this->m_lbond_it++;
                    } while (!this->is_valid_left_bond());
                }

                return *this;
            }

            bool is_valid_right_bond(void) const
            {
                return this->m_rbond_it == this->m_erbond_it ||
                       (boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::source(*this->m_bond_it, this->m_C->m_graph) &&
                        boost::target(*this->m_rbond_it, this->m_C->m_graph) != boost::target(*this->m_lbond_it, this->m_C->m_graph));
            }

            Dihedral_angles_iterator_base &set_valid_right_bond(void)
            {
                while (!this->is_valid_right_bond())
                    this->m_rbond_it++;

                return *this;
            }

            Dihedral_angles_iterator_base &set_next_right_bond(void)
            {
                if (this->m_rbond_it != this->m_erbond_it)
                {
                    do
                    {
                        this->m_rbond_it++;
                    } while (!this->is_valid_right_bond());
                }
                return *this;
            }

            Dihedral_angles_iterator_base &init_r_bond(void)
            {
                if (this->m_lbond_it == this->m_elbond_it)
                    return *this;

                this->m_erbond_it = this->m_C->incident_bonds_end(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_is_embedded);
                this->m_rbond_it = this->m_C->incident_bonds_begin(boost::target(*this->m_bond_it, this->m_C->m_graph), this->m_is_embedded);
                this->set_valid_right_bond();

                return *this;
            }

            Dihedral_angles_iterator_base &init_lr_bonds(void)
            {
                // init the lbond
                this->m_elbond_it = this->m_C->incident_bonds_end(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_is_embedded);
                this->m_lbond_it = this->m_C->incident_bonds_begin(boost::source(*this->m_bond_it, this->m_C->m_graph), this->m_is_embedded);

                this->set_valid_left_bond();

                if (this->m_lbond_it == this->m_elbond_it)
                    return *this;

                // init the rbond : iterate until rbond is not at the end and
                // lbond is in the worst case at the end.
                this->init_r_bond();
                while (this->m_rbond_it == this->m_erbond_it && this->m_lbond_it != this->m_elbond_it)
                {
                    this->m_lbond_it++;
                    this->init_r_bond();
                }

                return *this;
            }

        public:
            static Dihedral_angles_iterator_base make_begin(const Self &C, bool is_embedded)
            {
                Dihedral_angles_iterator_base it(&C, C.bonds_begin(is_embedded), C.bonds_end(is_embedded), is_embedded);

                // Find the first bond for which each particle has at least two neighbors.
                it.set_valid_central_bond();

                if (it.m_bond_it == it.m_end_it)
                    return it;

                it.init_lr_bonds();

                while (it.m_lbond_it == it.m_elbond_it && it.m_bond_it != it.m_end_it)
                {
                    it.m_bond_it++;
                    it.set_valid_central_bond();
                    if (it.m_bond_it != it.m_end_it)
                        it.init_lr_bonds();
                }

                return it;
            }

            static Dihedral_angles_iterator_base make_end(const Self &C, bool is_embedded)
            {
                return Dihedral_angles_iterator_base(&C, C.bonds_end(is_embedded), C.bonds_end(is_embedded), is_embedded);
            }

            bool operator==(const Dihedral_angles_iterator_base &it) const
            {
                return (this->m_bond_it == this->m_end_it && it.m_bond_it == it.m_end_it) || (this->m_bond_it == it.m_bond_it && this->m_lbond_it == it.m_lbond_it && this->m_rbond_it == it.m_rbond_it);
            }

            bool operator!=(const Dihedral_angles_iterator_base &it) const
            {
                return !(*this == it);
            }

            Dihedral_angles_iterator_base &operator++()
            {
                // If already at the end, do nothing
                if (this->m_bond_it == this->m_end_it)
                    return *this;

                // Otherwise, increments the right bond :
                this->set_next_right_bond();

                // If not at the end, returns this;
                if (this->m_rbond_it != this->m_erbond_it)
                    return *this;

                // Otherwise, increments the left bond and restarts the right bond :
                this->set_next_left_bond();
                this->init_r_bond();

                // If not at the end, returns this;
                if (this->m_lbond_it != this->m_elbond_it)
                    return *this;

                // Otherwise increments the central bond :
                this->set_next_central_bond();

                // If no more central bond, returns this, otherwise sets the
                // incident bonds.
                if (this->m_bond_it == this->m_end_it)
                    return *this;

                this->init_lr_bonds();
                while (this->m_lbond_it == this->m_elbond_it && this->m_bond_it != this->m_end_it)
                {
                    this->m_bond_it++;
                    this->set_valid_central_bond();
                    if (this->m_bond_it != this->m_end_it)
                        this->init_lr_bonds();
                }

                return *this;
            }

            friend Dihedral_angles_iterator_base &operator++(Dihedral_angles_iterator_base &it, int)
            {
                return ++it;
            }
            reference operator*() const
            {
                Torsion_angle_rep a(this->m_C->get_mirror_bond_rep(*this->m_lbond_it), *this->m_bond_it, *this->m_rbond_it);
                return a;
                // return this->m_C->get_canonical_rep(a);
            }
        }; // end class Dihedral_angles_iterator_base

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::
            are_1_2(Particle_rep p, Particle_rep q) const
        {
            return this->get_bond_rep(p, q).first;
        }

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::
            are_1_3(Particle_rep p, Particle_rep q) const
        {
            for (Incident_bonds_iterator it = this->incident_bonds_begin(p); it != this->incident_bonds_end(p); it++)
                if (this->are_1_2(q, this->get_particles(*it).second))
                    return true;
            return false;
        }

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::
            are_1_4(Particle_rep p, Particle_rep q) const
        {
            for (Incident_bonds_iterator it = this->incident_bonds_begin(p);
                 it != this->incident_bonds_end(p); it++)
                for (Incident_bonds_iterator jt = this->incident_bonds_begin(q);
                     jt != this->incident_bonds_end(q); jt++)
                    if (this->get_particles(*it).second != q &&
                        this->get_particles(*jt).second != p &&
                        this->are_1_2(this->get_particles(*it).second,
                                      this->get_particles(*jt).second))
                        return true;
            return false;
        }

        template <class ParticleInfo>
        const typename T_Molecular_covalent_structure<ParticleInfo>::Covalent_structure_graph &
        T_Molecular_covalent_structure<ParticleInfo>::
            get_graph(void) const
        {
            return this->m_graph;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Covalent_structure_graph &
        T_Molecular_covalent_structure<ParticleInfo>::
            get_graph(void)
        {
            return this->m_graph;
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_particles(void) const
        {
            return boost::num_vertices(this->m_graph);
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_embedded_particles(void) const
        {
            unsigned n = 0;
            for (unsigned i = 0; i < this->get_number_of_particles(); i++)
                if (this->is_embedded(i))
                    n++;
            return n;
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_modeled_particles(void) const
        {
            return this->get_number_of_embedded_particles();
        }

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::
            is_fully_embedded(void) const
        {
            return this->get_number_of_particles() == this->get_number_of_embedded_particles();
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_bonds(void) const
        {
            return boost::num_edges(this->m_graph);
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_embedded_bonds(void) const
        {
            unsigned n = 0;
            for (Bonds_iterator it = this->bonds_begin(); it != this->bonds_end(); it++)
                n++;
            return n;
        }

        template <class ParticleInfo>
        unsigned
        T_Molecular_covalent_structure<ParticleInfo>::
            get_number_of_modeled_bonds(void) const
        {
            return this->get_number_of_embedded_bonds();
        }

        template <class ParticleInfo>
        std::pair<typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep,
                  typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep>
        T_Molecular_covalent_structure<ParticleInfo>::get_particles(Bond_rep b) const
        {
            return std::make_pair(boost::source(b, this->m_graph), boost::target(b, this->m_graph));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_bond(Bond_angle_rep b, unsigned i) const
        {

            assert(i < 2);
            if (i == 0)
                return b.template get<0>();
            else
                return b.template get<1>();
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_bond(Torsion_angle_rep b, unsigned i) const
        {

            Bond_rep bond;
            switch (i)
            {
            case 0:
                bond = b.template get<0>();
                break;
            case 1:
                bond = b.template get<1>();
                break;
            case 2:
                bond = b.template get<2>();
                break;
            default:
                assert(false);
            }

            return bond;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
        T_Molecular_covalent_structure<ParticleInfo>::
            get_particle_rep(Bond_rep b, unsigned i) const
        {
            assert(i < 2);
            if (i == 0)
                return boost::source(b, this->m_graph);
            else
                return boost::target(b, this->m_graph);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
        T_Molecular_covalent_structure<ParticleInfo>::
            get_particle_rep(Bond_angle_rep b, unsigned i) const
        {
            assert(i < 3);
            Particle_rep p;
            switch (i)
            {
            case 0:
                p = boost::source(boost::get<0>(b), this->m_graph);
                break;
            case 1:
                p = boost::target(boost::get<0>(b), this->m_graph);
                break;
            case 2:
                p = boost::target(boost::get<1>(b), this->m_graph);
                break;
            default:
                assert(false);
            }

            return p;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
        T_Molecular_covalent_structure<ParticleInfo>::
            get_particle_rep(Torsion_angle_rep b, unsigned i) const
        {
            assert(i < 4);
            Particle_rep p;
            switch (i)
            {
            case 0:
                p = boost::source(boost::get<0>(b), this->m_graph);
                break;
            case 1:
                p = boost::target(boost::get<0>(b), this->m_graph);
                break;
            case 2:
                p = boost::target(boost::get<1>(b), this->m_graph);
                break;
            case 3:
                p = boost::target(boost::get<2>(b), this->m_graph);
                break;
            default:
                assert(false);
            }

            return p;
        }

        template <class ParticleInfo>
        std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep>
        T_Molecular_covalent_structure<ParticleInfo>::get_bond_rep(Particle_rep p, Particle_rep q) const
        {
            std::pair<Bond_rep, bool> b = boost::edge(p, q, this->m_graph);
            return std::make_pair(b.second, b.first);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_mirror_bond_rep(Bond_rep u) const
        {
            std::pair<Particle_rep, Particle_rep> p = this->get_particles(u);
            return this->get_bond_rep(p.second, p.first).second;
        }

        template <class ParticleInfo>
        std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angle_rep>
        T_Molecular_covalent_structure<ParticleInfo>::get_bond_angle_rep(Bond_rep b_1, Bond_rep b_2) const
        {
            std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
            std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
            if (pb1.second == pb2.first && pb1.first != pb2.second)
                return std::make_pair(true, Bond_angle_rep(b_1, b_2));
            else
                return std::make_pair(false, Bond_angle_rep());
        }

        template <class ParticleInfo>
        std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Torsion_angle_rep>
        T_Molecular_covalent_structure<ParticleInfo>::get_torsion_angle_rep(Bond_rep b_1, Bond_rep b_2, Bond_rep b_3) const
        {
            std::pair<Particle_rep, Particle_rep> pb1 = this->get_particles(b_1);
            std::pair<Particle_rep, Particle_rep> pb2 = this->get_particles(b_2);
            std::pair<Particle_rep, Particle_rep> pb3 = this->get_particles(b_3);
            if (pb1.second == pb2.first && pb2.second == pb3.first && pb1.first != pb3.second && pb1.first != pb2.second && pb2.first != pb3.second)
                return std::make_pair(true, Torsion_angle_rep(b_1, b_2, b_3));
            else
                return std::make_pair(false, Torsion_angle_rep());
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_canonical_rep(Bond_rep b) const
        {
            if (this->get_particle_rep(b, 1) < this->get_particle_rep(b, 0))
                return this->get_mirror_bond_rep(b);
            else
                return b;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angle_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_canonical_rep(Bond_angle_rep a) const
        {
            Bond_rep b1 = this->get_bond(a, 0);
            Bond_rep b2 = this->get_bond(a, 1);
            assert(this->get_particle_rep(b1, 1) == this->get_particle_rep(b2, 0));

            if (this->get_particle_rep(b2, 1) < this->get_particle_rep(b1, 0))
                return Bond_angle_rep(this->get_mirror_bond_rep(b2), this->get_mirror_bond_rep(b1));
            else
                return a;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Torsion_angle_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_canonical_rep(Torsion_angle_rep a) const
        {
            Bond_rep b1 = this->get_bond(a, 0);
            Bond_rep b2 = this->get_bond(a, 1);
            Bond_rep b3 = this->get_bond(a, 2);

            // proper angle: the three bonds form a linear chain
            if (this->get_particle_rep(b1, 1) == this->get_particle_rep(b2, 0) && this->get_particle_rep(b2, 1) == this->get_particle_rep(b3, 0))
            {
                if (this->get_particle_rep(b3, 0) < this->get_particle_rep(b1, 1))
                    return Torsion_angle_rep(this->get_mirror_bond_rep(b3), this->get_mirror_bond_rep(b2), this->get_mirror_bond_rep(b1));
                else
                    return a;
            }
            // Improper: check that we have a star centered on the first atom
            else if (get_particle_rep(b1, 0) == get_particle_rep(b2, 0) && get_particle_rep(b1, 0) == get_particle_rep(b3, 0))
            {
                // process the 6 possible combinations: 123 132 231 213 321 312
                if (this->get_particle_rep(b1, 1) < this->get_particle_rep(b2, 1))
                {
                    if (this->get_particle_rep(b2, 1) < this->get_particle_rep(b3, 1))
                        return a;
                    if (this->get_particle_rep(b1, 1) < this->get_particle_rep(b3, 1))
                        return Torsion_angle_rep(b1, b3, b2);
                    return Torsion_angle_rep(b3, b1, b2);
                }
                if (this->get_particle_rep(b1, 1) < this->get_particle_rep(b3, 1))
                    return Torsion_angle_rep(b2, b1, b3);
                if (this->get_particle_rep(b2, 1) < this->get_particle_rep(b3, 1))
                    return Torsion_angle_rep(b2, b3, b1);
                return Torsion_angle_rep(b3, b2, b1);
            } // else Improper

            // This should not happen since a linear path or a star is expected
            assert(0);
            return a;
        }

        template <class ParticleInfo>
        int
        T_Molecular_covalent_structure<ParticleInfo>::get_particle_linearPosition(Particle_rep p) const
        {
            assert(p < this->m_particleRep_to_linearPosition.size());
            return this->m_particleRep_to_linearPosition[p];
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
        T_Molecular_covalent_structure<ParticleInfo>::get_atom_serial_number_particle(int atom_serial_number) const
        {
            return this->m_atomSerialNumber_to_particleRep.at(atom_serial_number);
        }

        template <class ParticleInfo>
        std::pair<bool,
                  typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep>
        T_Molecular_covalent_structure<ParticleInfo>::find_particle(const Particle_info &info) const
        {
            typename ParticleInfo_to_particleRep_map_type::const_iterator find = this->m_particleInfo_to_particleRep.find(info);
            if (find != this->m_particleInfo_to_particleRep.end())
                return std::make_pair(true, find->second);
            else
                return std::make_pair(false, Particle_rep());
        }

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::is_embedded(Particle_rep p) const
        {
            return this->get_particle_linearPosition(p) >= 0;
        }

        template <class ParticleInfo>
        bool
        T_Molecular_covalent_structure<ParticleInfo>::has_model(Particle_rep p) const
        {
            return this->get_particle_linearPosition(p) >= 0;
        }

        template <class ParticleInfo>
        template <class Conformation>
        const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_x(const Conformation &C, Particle_rep p) const
        {
            assert(this->is_embedded(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p));
        }

        template <class ParticleInfo>
        template <class Conformation>
        typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_x(Conformation &C, Particle_rep p) const
        {
            assert(this->has_model(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p));
        }

        template <class ParticleInfo>
        template <class Conformation>
        const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_y(const Conformation &C, Particle_rep p) const
        {
            assert(this->is_embedded(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p) + 1);
        }

        template <class ParticleInfo>
        template <class Conformation>
        typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_y(Conformation &C, Particle_rep p) const
        {
            assert(this->has_model(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p) + 1);
        }

        template <class ParticleInfo>
        template <class Conformation>
        const typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_z(const Conformation &C, Particle_rep p) const
        {
            assert(this->is_embedded(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p) + 2);
        }

        template <class ParticleInfo>
        template <class Conformation>
        typename SBL::CSB::T_Conformation_traits<Conformation>::FT &
        T_Molecular_covalent_structure<ParticleInfo>::get_z(Conformation &C, Particle_rep p) const
        {
            assert(this->has_model(p));
            return SBL::CSB::T_Conformation_traits<Conformation>::at(C, 3 * this->get_particle_linearPosition(p) + 2);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particle_rep
        T_Molecular_covalent_structure<ParticleInfo>::add_particle(const Particle_info &info)
        {
            Particle_rep p = boost::add_vertex(this->m_graph);
            this->m_graph[p] = info;

            // Particle_info to Particle_rep
            this->m_particleInfo_to_particleRep.insert(std::make_pair(this->m_graph[p], p));

            // boost::format msg = boost::format("info %d %s %s/ %d\n") %
            //  info.res_id % info.res_name % info.atom_name % m_particleInfo_to_particleRep.size();
            //  std::cerr << "xfc debug just added " << info.res_id << " " << m_particleInfo_to_particleRep.size() << "\n";
            //  ParticleRep to linearPosition
            //  By default the particles are not embedded
            this->m_particleRep_to_linearPosition.push_back(-1);

            return p;
        }

        template <class ParticleInfo>
        void
        T_Molecular_covalent_structure<ParticleInfo>::remove_particle(Particle_rep rep)
        {

            auto &info = this->m_graph[rep];

            this->m_particleInfo_to_particleRep.erase(info);

            this->m_particleRep_to_linearPosition.erase(this->m_particleRep_to_linearPosition.begin() + rep);

            boost::clear_vertex(rep, this->m_graph);
            // renumbers all vertices
            boost::remove_vertex(rep, this->m_graph.m_graph);

            // Renumbers all prep larger than rep to match the renumbering achieved by boost on remove_vertex
            for (auto &a : this->m_particleInfo_to_particleRep)
            {
                if (a.second > rep)
                {
                    --a.second;
                }
            }

            return;
        }

        template <class ParticleInfo>
        std::pair<typename T_Molecular_covalent_structure<ParticleInfo>::Bond_rep, bool>
        T_Molecular_covalent_structure<ParticleInfo>::add_bond(Particle_rep p, Particle_rep q, Bond_type bond_type)
        {
            std::pair<Bond_rep, bool> b = boost::add_edge(p, q, this->m_graph);
            if (b.second)
                this->m_graph[b.first] = bond_type;
            return b;
        }

        template <class ParticleInfo>
        std::pair<bool, typename T_Molecular_covalent_structure<ParticleInfo>::Torsion_angle_rep>
        T_Molecular_covalent_structure<ParticleInfo>::
            add_improper_constraint(Particle_rep p, Particle_rep q, Particle_rep r, Particle_rep s)
        {
            std::pair<bool, Bond_rep> pq = this->get_bond_rep(p, q);
            std::pair<bool, Bond_rep> pr = this->get_bond_rep(p, r);
            std::pair<bool, Bond_rep> ps = this->get_bond_rep(p, s);

            return std::make_pair(pq.first && pr.first && ps.first,
                                  Torsion_angle_rep(pq.second, pr.second, ps.second));
        }

        template <class ParticleInfo>
        void
        T_Molecular_covalent_structure<ParticleInfo>::set_atom_serial_number_particle(int atom_serial_number, Particle_rep p)
        {
            this->m_atomSerialNumber_to_particleRep[atom_serial_number] = p;
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::particles_begin(bool is_embedded) const
        {
            return Particles_iterator(Is_embedded(this, is_embedded), boost::vertices(this->m_graph).first, boost::vertices(this->m_graph).second);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Particles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::particles_end(bool is_embedded) const
        {
            return Particles_iterator(Is_embedded(this, is_embedded), boost::vertices(this->m_graph).second, boost::vertices(this->m_graph).second);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bonds_iterator
        T_Molecular_covalent_structure<ParticleInfo>::bonds_begin(bool is_embedded) const
        {
            return Bonds_iterator(Bonds_iterator_filtered(Is_embedded(this, is_embedded), boost::edges(this->m_graph).first, boost::edges(this->m_graph).second), Make_valid(this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bonds_iterator
        T_Molecular_covalent_structure<ParticleInfo>::bonds_end(bool is_embedded) const
        {
            return Bonds_iterator(Bonds_iterator_filtered(Is_embedded(this, is_embedded), boost::edges(this->m_graph).second, boost::edges(this->m_graph).second), Make_valid(this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Incident_bonds_iterator
        T_Molecular_covalent_structure<ParticleInfo>::incident_bonds_begin(Particle_rep p, bool is_embedded) const
        {
            return Incident_bonds_iterator(Is_embedded(this, is_embedded), boost::out_edges(p, this->m_graph).first, boost::out_edges(p, this->m_graph).second);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Incident_bonds_iterator
        T_Molecular_covalent_structure<ParticleInfo>::incident_bonds_end(Particle_rep p, bool is_embedded) const
        {
            return Incident_bonds_iterator(Is_embedded(this, is_embedded), boost::out_edges(p, this->m_graph).second, boost::out_edges(p, this->m_graph).second);
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::bond_angles_begin(bool is_embedded) const
        {
            return Bond_angles_iterator(Is_valid(this, is_embedded), Bond_angles_iterator_base::make_begin(*this, is_embedded), Bond_angles_iterator_base::make_end(*this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Bond_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::bond_angles_end(bool is_embedded) const
        {
            return Bond_angles_iterator(Is_valid(this, is_embedded), Bond_angles_iterator_base::make_end(*this, is_embedded), Bond_angles_iterator_base::make_end(*this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::dihedral_angles_begin(bool is_embedded) const
        {
            return Dihedral_angles_iterator(Is_valid(this, is_embedded), Dihedral_angles_iterator_base::make_begin(*this, is_embedded), Dihedral_angles_iterator_base::make_end(*this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Dihedral_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::dihedral_angles_end(bool is_embedded) const
        {
            return Dihedral_angles_iterator(Is_valid(this, is_embedded), Dihedral_angles_iterator_base::make_end(*this, is_embedded), Dihedral_angles_iterator_base::make_end(*this, is_embedded));
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Improper_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::improper_angles_begin(bool is_embedded) const
        {
            return Improper_angles_iterator(Is_valid(this, is_embedded), this->m_improper_constraints.begin(), this->m_improper_constraints.end());
        }

        template <class ParticleInfo>
        typename T_Molecular_covalent_structure<ParticleInfo>::Improper_angles_iterator
        T_Molecular_covalent_structure<ParticleInfo>::improper_angles_end(bool is_embedded) const
        {
            return Improper_angles_iterator(Is_valid(this, is_embedded), this->m_improper_constraints.end(), this->m_improper_constraints.end());
        }

        template <class ParticleInfo>
        template <class OutputIterator>
        OutputIterator
        T_Molecular_covalent_structure<ParticleInfo>::get_molecules(OutputIterator out) const
        {
            std::vector<int> ccs(boost::num_vertices(this->m_graph));
            // int n = boost::connected_components(this->m_graph, &ccs[0]);
            boost::connected_components(this->m_graph, &ccs[0]);
            std::set<int> indices;
            for (unsigned i = 0; i < ccs.size(); i++)
            {
                if (indices.find(ccs[i]) == indices.end())
                {
                    indices.insert(ccs[i]);
                    *out = i;
                }
            }

            return out;
        }

        template <class ParticleInfo>
        template <class OutputIterator>
        OutputIterator
        T_Molecular_covalent_structure<ParticleInfo>::get_particles_in_molecule(Particle_rep p, OutputIterator out) const
        {
            std::vector<int> ccs(boost::num_vertices(this->m_graph));
            // int n = boost::connected_components(this->m_graph, &ccs[0]);
            boost::connected_components(this->m_graph, &ccs[0]);
            int index = ccs[p];

            for (unsigned i = 0; i < ccs.size(); i++)
            {
                if (ccs[i] == index)
                {
                    *out = i;
                }
            }

            return out;
        }

        template <class ParticleInfo>
        template <class InputIterator>
        T_Molecular_covalent_structure<ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo>::get_sub_structure(InputIterator begin, InputIterator end) const
        {
            // S gets its own graph, with copies of the particles and of the bonds between them: it does not depend
            // on this structure, which may be changed or destroyed afterwards. (It used to be a boost subgraph of
            // this graph, whose particle infos and bond types were read in this graph.)
            Self S;
            std::map<Particle_rep, Particle_rep> old_to_new_particleRep;
            std::map<int, Particle_rep> old_linear_position_to_new_particleRep;
            for (InputIterator it = begin; it != end; it++)
            {
                // Particle_info to Particle_rep, and ParticleRep to linearPosition (-1)
                const Particle_rep new_vi = S.add_particle(this->m_graph[*it]);
                old_to_new_particleRep.insert(std::make_pair(*it, new_vi));

                // To guess the linear position of the subset of particles :
                //   - there are going to be as many coordinates as embedded particles in the new graph
                //   - the ordering will be conserved
                //   original set of particles and conformation mapping
                //     a b c d e f g h i j k l (particles rep with letters)
                //     x 3 7 2 x 1 x 8 4 5 6 0 (mapping to conformation)
                //   sub set of particles      (provided with begin and end input iterators)
                //     c e i k l
                //   conformation mapping in original set
                //     7 x 4 6 0
                //   conformation mapping in sub set
                //     3 x 1 2 0
                int lp = this->m_particleRep_to_linearPosition[*it];
                if (lp != -1)
                {
                    old_linear_position_to_new_particleRep[lp] = new_vi;
                }
            }

            // The bonds between two particles of the subset, with their type, in the order of this structure
            for (auto e : boost::make_iterator_range(boost::edges(this->m_graph)))
            {
                auto p = old_to_new_particleRep.find(boost::source(e, this->m_graph));
                auto q = old_to_new_particleRep.find(boost::target(e, this->m_graph));
                if (p != old_to_new_particleRep.end() && q != old_to_new_particleRep.end())
                    S.add_bond(p->second, q->second, this->m_graph[e]);
            }

            // Atom serial number to Particle_rep, for the particles of the subset only (bug P7: the serial numbers of
            // the other particles used to be mapped to the particle 0, and their infos inserted in the info map)
            for (auto it = this->m_atomSerialNumber_to_particleRep.begin(); it != this->m_atomSerialNumber_to_particleRep.end(); it++)
            {
                auto p = old_to_new_particleRep.find(it->second);
                if (p != old_to_new_particleRep.end())
                    S.set_atom_serial_number_particle(it->first, p->second);
            }

            // To obtain the final conformation mapping
            // The linear positions are ordered in the map, and unembedded particles are handled by default assigning -1 to all linear position, and ignoring them while building the mapping (old_linear_position_to_old_particleRep)
            std::size_t i = 0;
            for (auto lp_i : old_linear_position_to_new_particleRep)
            {
                S.set_particle_linear_position(lp_i.second, i);
                ++i;
            }
            return S;
        }

        // NB: the assignments S = ... below use the implicit assignment of boost::subgraph, which copies the list of
        // child subgraphs as pointers (double deletion if the copied structure had children). No structure has
        // children since get_sub_structure no longer calls create_subgraph.
        template <class ParticleInfo>
        template <class InputIterator>
        T_Molecular_covalent_structure<ParticleInfo> &
        T_Molecular_covalent_structure<ParticleInfo>::get_sub_structure(InputIterator begin, InputIterator end, Self &S) const
        {
            S = this->get_sub_structure(begin, end);
            return S;
        }

        template <class ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo>::get_molecule(Particle_rep p) const
        {
            std::vector<Particle_rep> particles;
            this->get_particles_in_molecule(p, std::back_inserter(particles));
            return this->get_sub_structure(particles.begin(), particles.end());
        }

        template <class ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo> &
        T_Molecular_covalent_structure<ParticleInfo>::get_molecule(Particle_rep p, Self &S) const
        {
            S = this->get_molecule(p);
            return S;
        }

        template <class ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo>
        T_Molecular_covalent_structure<ParticleInfo>::get_chain(char chain_id) const
        {
            std::vector<Particle_rep> particles;
            for (auto vd : boost::make_iterator_range(boost::vertices(this->m_graph)))
            {
                if (this->m_graph[vd].chain_id == chain_id)
                {
                    particles.push_back(vd);
                }
            }
            Self S = this->get_sub_structure(particles.begin(), particles.end());
            S.record_type(chain_id, this->get_type(chain_id));
            return S;
        }

        template <class ParticleInfo>
        void
        T_Molecular_covalent_structure<ParticleInfo>::get_chain(char chain_id, Self &S) const
        {
            S = this->get_chain(chain_id);
        }

        template <class ParticleInfo>
        std::ostream &
        T_Molecular_covalent_structure<ParticleInfo>::print(std::ostream &out) const
        {
            boost::write_graphviz(out, this->m_graph, Label_writer(&this->m_graph), Label_writer(&this->m_graph));
            return out;
        }

    } // end namespace CSB
} // end namespace SBL

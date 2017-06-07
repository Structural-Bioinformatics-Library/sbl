// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
#ifndef _INCREMENTAL_RESIDUE_CONTACT_MAP_HPP_
#define _INCREMENTAL_RESIDUE_CONTACT_MAP_HPP_

/**
   \file Incremental_residue_contact_map.hpp

   \brief A class which builds the Residue contact history map from an input ordered set of residues. 

   \author Frederic Cazals, Tom Dreyfus and Romain Tetley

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
    template <class Structure, class AlphaComplex> class T_Incremental_residue_contact_map;

    /**
       \addModule{Incremental_residue_contact_map, T_Incremental_residue_contact_map_module,
       Class building the so called incremental residue contact map of an ordered set of particles.

       \details It is designed such that the input must be a
       collection of particles with the type derived from
       \refPackage{ParticleTraits}\, depending on the type of the
       output \eql{\alpha}-complex:

       \li <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Alpha__shape__3.html">Alpha_shape_3</a>
       or <a
       href="http://doc.cgal.org/latest/Alpha_shapes_3/classCGAL_1_1Fixed__alpha__shape__3.html">Fixed_alpha_shape_3</a>
       : the input is a collection of particles represented by
       weighted points (<a
       href="http://doc.cgal.org/latest/Triangulation_2/classCGAL_1_1Weighted__point.html">Weighted_point</a>)\,
       that is a 3D point (the center of a particle represented as a
       3D sphere) with an associated weight (the squared radius of the
       3D sphere).

       \li
       SBL::CSB::T_Alpha_complex_of_molecular_model<\refPackage{ParticleTraits}>:
       the input is a collection of particles represented by the class
       Particle_base defined in \refPackage{ParticleTraits}.

       The input collection of particles can be set using the method
       T_Alpha_complex_of_molecular_model_module::get_particles\, that
       return a reference over the container of particles. Note also
       that the 3D triangulation underlying the output
       \eql{\alpha}-complex can be parametrized using the method
       T_Alpha_complex_of_molecular_model_module::get_triangulation. This
       is particularly useful when an additional radius has to be set
       to all the particles when using the class
       SBL::CSB::T_Alpha_complex_of_molecular_model\, for example in
       the case of the \refdef{def-SAS-model\,solvent accessible model}.
      

       \tparam ModuleTraits Traits class defining the types
       T_Alpha_complex_of_molecular_model_module::Alpha_complex and
       T_Alpha_complex_of_molecular_model_module::Particles_container.
       }
    */

    template <class Structure, class AlphaComplex>
    class T_Incremental_residue_contact_map
    {
  
      //Types
  
    public:

      typedef AlphaComplex                                                          Alpha_complex;

      typedef T_Incremental_residue_contact_map<Structure, Alpha_complex>           Self;

    public:
  

      //! \brief Representation of a molecular residue.
      //! \details Must provide access to all residue information, notably an iterator over its atoms
      //! and all the usual information (i.e. residue name, sequence number...)
      typedef typename Structure::value_type                                        Residue;

      typedef typename Residue::Atoms_iterator                                      Atoms_iterator;


      // Vertex property for the graph used to represent the contact history map
      typedef boost::property<boost::vertex_name_t, double, Residue>                Vertex_property;

      //! Graph used to represent the contact history map
      typedef boost::adjacency_list<boost::vecS, 
                                    boost::vecS, 
                                    boost::undirectedS, 
                                    Vertex_property>                                Contact_history_map;

      typedef typename boost::graph_traits<Contact_history_map>::vertex_descriptor  Vertex;

      typedef typename std::map<unsigned, Vertex>                                   Resnum_to_graph_vertices_map;

      //! @}
      //! \name Attributes
      //! @{

    private:
  
      //! Particle container which contains the residues of the structures.
      Structure*                                                                    m_structure;

      //! The so called Alpha complex in which we will gradually insert the particles
      Alpha_complex                                                                 m_alpha_complex;
  
      //! The residue contact history upon inserting the amino acids in the order of their Calpha ranks
      Contact_history_map                                                           m_residue_contact_map;

      //! The file name, solely for scripting purposes
      std::string                                                                   m_file_name;

      //! \cond INTERNAL_PUBLIC_METHODS
  
      //! @}
      //! \name Constructors / Destructors
      //! @{
  
    public:
  
      //! Constructs the module with default parameters, and no input / output..
      inline T_Incremental_residue_contact_map(void);
  
      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Incremental_residue_contact_map(const Self& other);
  
      //! \endcond

      void statistics(std::ostream& out);

      //! @}
      //! \name Input Accessors
      //! @{

      //! Returns a pointer on the models (used to initialize the data).
      Structure*& get_structure() {return this->m_structure; };

      Alpha_complex& get_alpha_complex() {return this->m_alpha_complex; };
      //! @}
      //! \name Output Accessors
      //! @{

      Contact_history_map& get_residue_contact_map(){return this->m_residue_contact_map; };
  
      //! @}
      //! \name Modifiers
      //! @{

      void set_file_name(std::string name){this->m_file_name = name; }
  
      //! @}
      //! \name Internal Methods
      //! @{

    public:

      //! Build the so caleld residue contact history map. Upon inserting
      // the particles in the order of their calpha ranks, we record each contact
      // and the order in which these contacts occur.
      inline void create_residue_contact_history_map(void);

      //! Writes a PyMol script showing the apparition of contacts
      inline void create_residue_contact_history_map_movie(void);
  
    private:
  
      //! Compares two particles with respect to their calpha ranks
      static inline bool compare_with_filtration_value(Residue r_one, Residue r_two);

      //! Inserts the residue passed as parameter in the alpha complex and records any apparition of new contact
      inline void update_alpha_complex_and_residue_contact_history_map(Residue& res, 
                                                                       Resnum_to_graph_vertices_map& vertices_map);

      //! Adds a contact from the two residues whose residue sequence numbers are passed as paramter
      // at the given date
      inline void add_residue_contact(unsigned src_resnum, 
                                      unsigned tgt_resnum,
                                      Resnum_to_graph_vertices_map& vertices_map);
  
    };//end class T_Incremental_residue_contact_map_module

    //Implementation
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Structure, class AlphaComplex>
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    T_Incremental_residue_contact_map(void)
    {
    };

    template <class Structure, class AlphaComplex>
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    T_Incremental_residue_contact_map(const Self& other)
    {
    };

    //! \endcond

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    statistics(std::ostream& out)
    {
      out << "Number or residues: " << m_structure->size() << std::endl;
      out << "Number of contacts: " << boost::num_edges(m_residue_contact_map) << std::endl;
    };
  
    template <class Structure, class AlphaComplex>
    bool 
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    compare_with_filtration_value(Residue r_one, Residue r_two)
    {
      return r_one.get_filtration() < r_two.get_filtration();
    };

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    create_residue_contact_history_map()
    {
      typename Structure::iterator r_it;
      
      std::sort(m_structure->begin(), m_structure->end(), compare_with_filtration_value);
      
      //Record a map from the resnums to the vertices of the graph to add the edges
      Resnum_to_graph_vertices_map vertices_map;
  
      for(r_it = m_structure->begin(); r_it != m_structure->end(); r_it++)
        {
          double filtration = r_it->get_filtration();

          assert(filtration != -1 && filtration != std::numeric_limits<double>::max());

          //Add a vertex in the graph per residue
          Vertex u = boost::add_vertex(m_residue_contact_map);
          m_residue_contact_map[u] = *r_it;

          boost::put(boost::vertex_name, m_residue_contact_map, u, filtration);
      
          //The residue should have just been inserted (so should not yet be in the map)
          assert(vertices_map.find(r_it->residue()->residue_sequence_number()) == vertices_map.end());

          //insert the residue in the map (to create edges later on)
          vertices_map.insert(std::make_pair(r_it->residue()->residue_sequence_number(), u));
      
          //update the alpha complex and graph incrementally
          update_alpha_complex_and_residue_contact_history_map(*r_it, vertices_map);      
        }
    };


    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    update_alpha_complex_and_residue_contact_history_map(Residue& res, 
                                                         Resnum_to_graph_vertices_map& vertices_map)
    {      
      Atoms_iterator a_it;
      for(a_it = res.atoms_begin(); a_it != res.atoms_end(); a_it++)
        {
          assert(a_it->residue_sequence_number() == res.residue_sequence_number());
      
          // add and build the particle in the alpha complex
          typename Alpha_complex::Vertex_handle vh = m_alpha_complex.insert(*a_it);

          // if the dimension is < 3, find edges manually
          if(m_alpha_complex.dimension() < 3)
            {
              typename Alpha_complex::Finite_vertices_iterator vit1, vit2;
              for(vit1 = m_alpha_complex.finite_vertices_begin(); 
                  vit1 != m_alpha_complex.finite_vertices_end(); 
                  vit1++)
                {
                  vit2 = vit1;
                  vit2++;
                  for(; vit2 != m_alpha_complex.finite_vertices_end(); vit2++){
                    typename Alpha_complex::Vertex* v1 = &*vit1;
                    typename Alpha_complex::Vertex* v2 = &*vit2;
                    double total_weight = v1->point().weight() + v2->point().weight();
                    double dist = CGAL::squared_distance(v1->point().point(), v2->point().point());
                    if(dist <= total_weight) 
                      add_residue_contact(v1->get_particle().residue_sequence_number(),
                                          v2->get_particle().residue_sequence_number(),
                                          vertices_map);
                  }
                }
              continue;
            }
      
          // vh not yet present in the a-complex: should not happen ... 
          if(m_alpha_complex.classify(vh) == Alpha_complex::EXTERIOR) {assert(0); continue;}
    
          // iterate on the edes incident on vh within the a-complex
          // For each such edge, make sure its status is different from exterior
          // If so, record a contact
      
          std::vector<typename Alpha_complex::Edge> i_edges;
          typename std::vector<typename Alpha_complex::Edge>::iterator jt;
      
          // grab all edges
          m_alpha_complex.incident_edges(vh, std::back_inserter(i_edges));
      
          // add edges in graph for edges in the alpha-complex
          for(jt = i_edges.begin(); jt != i_edges.end(); jt++)
            {
              if(m_alpha_complex.classify(*jt) != Alpha_complex::EXTERIOR)
                {
                  typename Alpha_complex::Vertex* u = &*(*jt).first->vertex((*jt).second);
                  typename Alpha_complex::Vertex* v = &*(*jt).first->vertex((*jt).third);
                  add_residue_contact(u->get_particle().residue_sequence_number(), 
                                      v->get_particle().residue_sequence_number(),
                                      vertices_map);
                }
            }
        }
    };

    template <class Structure, class AlphaComplex>
    void 
    T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    add_residue_contact(unsigned src_resnum, 
                        unsigned tgt_resnum,
                        Resnum_to_graph_vertices_map& vertices_map)
    {
      assert(vertices_map.find(src_resnum) != vertices_map.end());
      assert(vertices_map.find(tgt_resnum) != vertices_map.end());
  
      Vertex u = vertices_map[src_resnum];
      Vertex v = vertices_map[tgt_resnum];
  
      if(!boost::edge(u, v, m_residue_contact_map).second)
        if(u != v){
          boost::add_edge(u, v, m_residue_contact_map);
        }
    };


     
    //-------------XRT: FOR RUMENS EXAMPLE --------------------//
    //
    // OLD CODE TO BUILD A PYMOL MOVIE OF THE CONTACT HISTORY MAP
    // KEPT HERE, MIGHT COME IN HANDY SOME DAY
    // 
    // template <class Structure, class AlphaComplex>
    // void
    // T_Incremental_residue_contact_map<Structure, AlphaComplex>::
    // create_residue_contact_history_map_movie(){
  
    //   std::ofstream out;
    //   SBL::IO::PyMOL_viewer* pymol_viewer;
  
    //   typename Structure::iterator p_it;
    //   std::stringstream ss;
    //   int frame_number = 1;
    //   boost::filesystem::path path(m_file_name);

    //   ss << path.stem().string() << "_movie_script.py";
    //   out.open(ss.str().c_str());
    //   pymol_viewer = new SBL::IO::PyMOL_viewer(out);
    //   ss.clear();
    //   ss.str("");

    //   if(s_use_scores)
    //     std::sort(m_structure->begin(), m_structure->end(), compare_with_score);
    //   else 
    //     std::sort(m_structure->begin(), m_structure->end(), compare_with_calpha_rank);

    //   *pymol_viewer << "cmd.delete(\"all\")\n"
    // 		<< "cmd.reset()\n";
    //   *pymol_viewer << "cmd.load(\"" << m_file_name << "\")\n";
  
    //   *pymol_viewer << std::make_pair("Particles", std::make_pair(m_structure->begin(), m_structure->end()));
    //   *pymol_viewer << "cmd.viewport(500, 500)\n";
    //   *pymol_viewer << "cmd.hide()\n";
    //   *pymol_viewer << "cmd.color(\"grey\", \"all\")\n";
    //   *pymol_viewer << "cmd.set(\"cartoon_smooth_loops\", 0)\n";
    //   *pymol_viewer << "cmd.set(\"cartoon_fancy_helices\", 1)\n"
    //       << "cmd.set(\"cartoon_fancy_sheets\", 1)\n";
    //   *pymol_viewer << "cmd.cartoon(\"automatic\")\n";
    //   *pymol_viewer << "cmd.remove(\"solvent\")\n";
    //   *pymol_viewer << "cmd.show(\"cartoon\", \"all\")\n\n";
  
    //   for(p_it = m_structure->begin(); p_it != m_structure->end(); p_it++)
    //     {
    //       ss << "frame_" << frame_number;
    //       *pymol_viewer << "cmd.select(\"sele\", \"resi " << (*p_it)->residue_sequence_number() << "\")\n";
    //       *pymol_viewer << "cmd.color(\"firebrick\", \"sele\")\n";
    //       *pymol_viewer << "cmd.show(\"spheres\", \"sele\")\n";
    //       *pymol_viewer << "cmd.disable(\"sele\")\n";
    //       *pymol_viewer << "cmd.scene(\"" << ss.str() <<"\", \"store\")\n";
    //       ss.clear();
    //       ss.str("");
    //       frame_number++;
    //     }

    //   delete pymol_viewer;
    //   out.close();
    // }
  

    //--------------------------END----------------------------//

  }//end namespace Modules
}//end namespace SBL




#endif

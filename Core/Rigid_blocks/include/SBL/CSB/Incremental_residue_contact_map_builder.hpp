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
#ifndef _SBL_CSB_INCREMENTAL_RESIDUE_CONTACT_MAP_BUILDER_HPP_
#define _SBL_CSB_INCREMENTAL_RESIDUE_CONTACT_MAP_BUILDER_HPP_

/**
   \file Incremental_residue_contact_map_builder.hpp

   \brief A class which builds the Residue contact history map from an input ordered set of residue pairs.
   First computes the so-called C-alpha ranks, then inserts the residues into a space filling model in the
   order defined by their ranks and keeps track of the residue contacts.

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
    template <class Structure, class AlphaComplex> class T_Incremental_residue_contact_map_builder;

    template <class Structure, class AlphaComplex>
    class T_Incremental_residue_contact_map_builder
    {

      //Types

    public:

      typedef AlphaComplex                                                          Alpha_complex;

      typedef T_Incremental_residue_contact_map_builder<Structure, Alpha_complex>   Self;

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
                                    Vertex_property>                                Rigid_components_graph;

      typedef typename boost::graph_traits<Rigid_components_graph>::vertex_descriptor  Vertex;

      typedef typename std::map<unsigned, Vertex>                                   Resnum_to_graph_vertices_map;

      typedef typename std::map<unsigned, unsigned>                                 Resnum_to_index_map;

      typedef typename std::pair<unsigned, unsigned>                                Residue_pair;
 
      //Residue pairs of the first structure ordered according to their distance difference score
      typedef std::vector<std::pair<double, Residue_pair> >                         Ordered_residue_pairs;

      //! @}
      //! \name Attributes
      //! @{

    private:

      //! Particle container which contains the residues of the structures.
      Structure*                                                                    m_structure;

      //! The so called Alpha complex in which we will gradually insert the particles
      Alpha_complex                                                                 m_alpha_complex;

      //! The residue contact history upon inserting the amino acids in the order of their Calpha ranks
      Rigid_components_graph*                                                          m_residue_contact_map;

      //! The ordered residue pairs (to add edges in the graph in the correct order)
      Ordered_residue_pairs                                                         m_ordered_residue_pairs;

      //! The file name, solely for scripting purposes
      std::string                                                                   m_file_name;

      //! Redundancy index
      unsigned                                                                      m_N_r;


      //! \cond INTERNAL_PUBLIC_METHODS

      //! @}
      //! \name Constructors / Destructors
      //! @{

    public:

      //! Constructs the module with default parameters, and no input / output..
      inline T_Incremental_residue_contact_map_builder(void);

      //! Constructs the module by cloning the parameters but not the input / output.
      inline T_Incremental_residue_contact_map_builder(const Self& other);

      //! Destructor
      inline ~T_Incremental_residue_contact_map_builder(void);

      //! \endcond

      //! @}
      //! \name Input Accessors
      //! @{

      //! Returns a pointer on the models (used to initialize the data).
      inline Structure*& get_structure() {return this->m_structure; };

      inline Alpha_complex& get_alpha_complex() {return this->m_alpha_complex; };

      inline Ordered_residue_pairs& get_ordered_residue_pairs(void) {return this->m_ordered_residue_pairs; }

      inline bool is_ready(void)const {return !this->m_ordered_residue_pairs.empty(); }

      //! @}
      //! \name Output Accessors
      //! @{

      // Rigid_components_graph& get_residue_contact_map(){return this->m_residue_contact_map; };

      inline Rigid_components_graph*& get_graph(){return this->m_residue_contact_map; };

      //! @}
      //! \name Modifiers
      //! @{

      inline void set_file_name(std::string name){this->m_file_name = name; }

      //! @}
      //! \name Internal Methods
      //! @{

    public:

      inline void statistics(std::ostream& out);

      //! Build the so called residue contact history map. Upon inserting
      // the particles in the order of their calpha ranks, we record each contact
      // and the order in which these contacts occur.
      inline void build_graph(bool use_scores);

      //! Writes a PyMol script showing the apparition of contacts
      inline void create_residue_contact_history_map_movie(std::string prefix);
  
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

      //! Computes the Calpha atom ranks based on the ordered residue pairs.
      inline void compute_Calpha_atom_ranks(void);

      //! Assigns Calpha ranks and scores to residues
      inline void process_residue_pair(int resnum_i, int resnum_j, double score, unsigned calpha_rank,
                                       const std::set<int>& processed_atoms,
                                       const Resnum_to_index_map& resid_to_index_map,
                                       bool& increment_calpha);
    };//end class T_Incremental_residue_contact_map_builder_module

    //Implementation
    //! \cond INTERNAL_PUBLIC_METHODS

    template <class Structure, class AlphaComplex>
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    T_Incremental_residue_contact_map_builder(void)
    {
      this->m_residue_contact_map = new Rigid_components_graph();
    };

    template <class Structure, class AlphaComplex>
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    T_Incremental_residue_contact_map_builder(const Self& other)
    {
    };

    template <class Structure, class AlphaComplex>
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    ~T_Incremental_residue_contact_map_builder(void)
    {
      delete this->m_structure;
      delete this->m_residue_contact_map;
    };

    //! \endcond

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    statistics(std::ostream& out)
    {
      out << "Number or residues: " << m_structure->size() << std::endl;
      out << "Number of contacts: " << boost::num_edges(*m_residue_contact_map) << std::endl;
    };

    template <class Structure, class AlphaComplex>
    bool 
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    compare_with_filtration_value(Residue r_one, Residue r_two)
    {
      return r_one.get_filtration() < r_two.get_filtration();
    };

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    build_graph(bool use_scores)
    {
      if(use_scores) Residue::use_scores();

      if(this->m_residue_contact_map != NULL)
        delete this->m_residue_contact_map;
      this->m_residue_contact_map = new Rigid_components_graph();

      this->compute_Calpha_atom_ranks();

      typename Structure::iterator r_it;

      std::sort(m_structure->begin(), m_structure->end(), compare_with_filtration_value);

      //Record a map from the resnums to the vertices of the graph to add the edges
      Resnum_to_graph_vertices_map vertices_map;

      for(r_it = m_structure->begin(); r_it != m_structure->end(); r_it++)
        {
          double filtration = r_it->get_filtration();

          assert(filtration != -1 && filtration != std::numeric_limits<double>::max());

          //Add a vertex in the graph per residue
          Vertex u = boost::add_vertex(*m_residue_contact_map);
          (*m_residue_contact_map)[u] = *r_it;

          boost::put(boost::vertex_name, *m_residue_contact_map, u, filtration);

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
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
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
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    add_residue_contact(unsigned src_resnum, 
                        unsigned tgt_resnum,
                        Resnum_to_graph_vertices_map& vertices_map)
    {
      //the residues have necessarily been added to the graph
      assert(vertices_map.find(src_resnum) != vertices_map.end());
      assert(vertices_map.find(tgt_resnum) != vertices_map.end());

      Vertex u = vertices_map[src_resnum];
      Vertex v = vertices_map[tgt_resnum];

      if(!boost::edge(u, v, *m_residue_contact_map).second)
        if(u != v){
          boost::add_edge(u, v, *m_residue_contact_map);
        }
    };

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    compute_Calpha_atom_ranks(){

      std::size_t structure_size = this->m_structure->size();
      Resnum_to_index_map resid_to_index_map;

      for(std::size_t index = 0; index < structure_size; index++)
        resid_to_index_map[(*this->m_structure)[index].residue_sequence_number()] = index;

      //for tracking purposes
      std::set<int> processed_atoms;
      int calpha_rank = 1;
      bool increment_calpha;

      for(std::size_t index = 0; index < this->m_ordered_residue_pairs.size(); index ++){
        //All atoms have been processed
        if(processed_atoms.size() == structure_size) {break; this->m_N_r = index; } 

        int i = this->m_ordered_residue_pairs[index].second.first;
        int j = this->m_ordered_residue_pairs[index].second.second;
        double score = this->m_ordered_residue_pairs[index].first;

        assert(i != j);
        increment_calpha = false;

        //Update residue calpha ranks
        this->process_residue_pair(i, j, score, calpha_rank,
                                   processed_atoms, resid_to_index_map,
                                   increment_calpha);

        if(increment_calpha)
          calpha_rank++;

        processed_atoms.insert(i);
        processed_atoms.insert(j);

      }

    };

    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    process_residue_pair(int i,
                         int j,
                         double score,
                         unsigned calpha_rank,
                         const std::set<int>& processed_atoms,
                         const Resnum_to_index_map& resid_to_index_map,
                         bool& increment_calpha)
    {
      //i and j are residue sequence numbers

      // if either haven't been processed, we update their calpha rank and score
      if(processed_atoms.find(i) == processed_atoms.end()) {
        (*this->m_structure)[resid_to_index_map.at(i)].set_rank(calpha_rank);
        (*this->m_structure)[resid_to_index_map.at(i)].set_score(score);
        increment_calpha = true;
      }

      if(processed_atoms.find(j) == processed_atoms.end()) {
        (*this->m_structure)[resid_to_index_map.at(j)].set_rank(calpha_rank);
        (*this->m_structure)[resid_to_index_map.at(j)].set_score(score);
        increment_calpha = true;
      }

    };


    template <class Structure, class AlphaComplex>
    void
    T_Incremental_residue_contact_map_builder<Structure, AlphaComplex>::
    create_residue_contact_history_map_movie(std::string pdb_filename){

      std::ofstream out;
      SBL::IO::PyMOL_viewer* pymol_viewer;

      typename Structure::iterator p_it;
      std::stringstream ss;
      unsigned frame_number = 1;

      boost::filesystem::path path(pdb_filename);
      ss << path.stem().string() << "_movie_script.py";
      out.open(ss.str().c_str());
      pymol_viewer = new SBL::IO::PyMOL_viewer(out);
      ss.clear();
      ss.str("");

      std::sort(m_structure->begin(), m_structure->end(), compare_with_filtration_value);

      *pymol_viewer << "cmd.delete(\"all\")\n"
    		<< "cmd.reset()\n";
      *pymol_viewer << "cmd.load(\"" << pdb_filename << "\")\n";

      *pymol_viewer << std::make_pair("Particles", std::make_pair(m_structure->begin(), m_structure->end()));
      *pymol_viewer << "cmd.viewport(500, 500)\n";
      *pymol_viewer << "cmd.hide()\n";
      *pymol_viewer << "cmd.color(\"grey\", \"all\")\n";
      *pymol_viewer << "cmd.set(\"cartoon_smooth_loops\", 0)\n";
      *pymol_viewer << "cmd.set(\"cartoon_fancy_helices\", 1)\n"
          << "cmd.set(\"cartoon_fancy_sheets\", 1)\n";
      *pymol_viewer << "cmd.cartoon(\"automatic\")\n";
      *pymol_viewer << "cmd.remove(\"solvent\")\n";
      *pymol_viewer << "cmd.show(\"cartoon\", \"all\")\n\n";

      p_it = m_structure->begin();
      unsigned calpha_rank = 1;

      while(p_it != m_structure->end())
        {
          ss << "frame_" << frame_number;
          *pymol_viewer << "cmd.select(\"sele\", \"resi " << p_it->residue_sequence_number();
          while(p_it->get_calpha_rank() == calpha_rank)
            {
              *pymol_viewer << "+" << p_it->residue_sequence_number();
              p_it++;
            }
          *pymol_viewer << "\")\n";
          *pymol_viewer << "cmd.color(\"firebrick\", \"sele\")\n";
          *pymol_viewer << "cmd.show(\"spheres\", \"sele\")\n";
          *pymol_viewer << "cmd.disable(\"sele\")\n";
          *pymol_viewer << "cmd.scene(\"" << ss.str() <<"\", \"store\")\n";
          ss.clear();
          ss.str("");
          frame_number++;
          calpha_rank++;
        }

      unsigned fps=16;
      *pymol_viewer << "cmd.mset(\"1 x" << (fps * (frame_number-1) + 1) << "\")\n";
      for(unsigned i = 1; i < frame_number; i++)
        {
          // *pymol_viewer << "scene frame_" << i << "\n";
          // *pymol_viewer << "frame " << 1 + (i-1) * fps << "\n";
          *pymol_viewer << "mview store," << 1 + (i-1) * fps << ", scene = frame_" << i <<  "\n";
          //*pymol_viewer << "cmd.scene(\"frame_" << i << "\")\n";
          //*pymol_viewer << "cmd.frame(" << i + (i-1) * fps << ")\n";
          //*pymol_viewer << "cmd.mview(action=\"store\")\n";
        }
      *pymol_viewer << "cmd.mview(action=\"interpolate\")\n";
      delete pymol_viewer;
      out.close();
    }
  

    //--------------------------END----------------------------//

  }//end namespace CSB
}//end namespace SBL




#endif

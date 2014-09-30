#ifndef _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_BUILDER_HPP_
#define _SBL_GT_UNION_OF_BALLS_MEDIAL_AXIS_3_BUILDER_HPP_

/** \file  Union_of_balls_medial_axis_3_builder.hpp
   \brief Builder for the medial axis of a union of balls in 3D.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: GT\n

   <b>Dependency level</b>: 3\n
 
   <b>Dependency list</b> :
 
   <b>External Dependency list</b> :

   \li CGAL

   \li boost/iterator
*/

namespace SBL
{

  namespace GT
  {

    //list of classes
    template <class UnionOfBallsMedialAxis3> 
    class T_Union_of_balls_medial_axis_3_builder;

    /**\addPackageComponent{Union_of_balls_medial_axis_3, T_Union_of_balls_medial_axis_3_builder,

       Algorithm constructing the medial axis of an union of balls.,
     
     The medial axis of a closed surface is the set of centers of
     empty balls which touch the surface at more than one point. For
     an union of balls B\, the medial axis is the intersection of the
     alpha-shape of B for alpha = 0\, with the Voronoi diagram of the
     intersection points at the boundary of B.
    
     The method for computing this medial axis follows the article The
     medial axis of a union of balls from Amenta et al in 2001. It
     consists on 8 steps:
    
     - Step 0: computing the weighted alpha-shape of the input balls.
    
     - Step 1: adding to the medial axis all singular faces of the 0-shape.
    
     - Step 2: computing the Delaunay triangulation of intersection points on the boundary of union of input balls.
    
     - Step 3: determining crossing and alpha-shape edges of dual of the Delaunay triangulation.
    
     - Step 4: tagging as inside of the medial axis all Voronoi vertices that are centers of input balls.
    
     - Step 5: tagging as outside of the medial axis all infinite Voronoi vertices.
    
     - Step 6: for each Voronoi cell with at least one labeled vertex not bounding an alpha-shape edge\, labeling as inside or outside all bounding Voronoi vertices.
    
     - Step 7: adding all full / clipped Voronoi faces that are in the medial axis.
    
     Note that all intermediate data structures are stored during the
     process and the class provides accessors for these data
     structures.
    
     \tparam Kernel Geometric kernel for constant size objects\, predicates and constructions from the CGAL library
    
     \tparam RealType Representation of a real number for Delaunay computation
     }
    */
    template <class UnionOfBallsMedialAxis3> 
    class T_Union_of_balls_medial_axis_3_builder
    {

      /////////////////////////
      //Types
      /////////////////////////
  
    public:

      typedef typename UnionOfBallsMedialAxis3::
      Weighted_alpha_complex_3                                Weighted_alpha_complex_3;

      typedef typename UnionOfBallsMedialAxis3::
      Delaunay_triangulation_3                                Delaunay_triangulation_3;

      typedef typename UnionOfBallsMedialAxis3::
      Vertex_handle                                           Medial_axis_vertex_handle;

      typedef typename UnionOfBallsMedialAxis3::
      Halfedge_handle                                         Medial_axis_halfedge_handle;

      typedef typename UnionOfBallsMedialAxis3::
      Face_handle                                             Medial_axis_face_handle;

      //Enum types
      ////////////

      //Locate a Voronoi vertex inside or outside of the alpha shape
  
      enum Locate_type {NO_TAG = 0, INSIDE_TAG, OUTSIDE_TAG};

      //Weighted Alpha Shape Types
      /////////////////////////////////

      typedef typename Weighted_alpha_complex_3::Cell_handle               Weighted_alpha_complex_cell_handle;
  
      typedef typename Weighted_alpha_complex_3::Facet                     Weighted_alpha_complex_facet;
    
      typedef typename Weighted_alpha_complex_3::Edge                      Weighted_alpha_complex_edge;
  
      typedef typename Weighted_alpha_complex_3::Vertex_handle             Weighted_alpha_complex_vertex_handle;

      typedef boost::tuple<Medial_axis_vertex_handle,
			   Medial_axis_vertex_handle>                      Medial_axis_edge_canonical;

      //Delaunay Triangulation Types
      ///////////////////////////////////
  
      typedef typename Delaunay_triangulation_3::Cell_handle      Delaunay_cell_handle;
  
      typedef typename Delaunay_triangulation_3::Facet            Delaunay_facet;
  
      typedef typename Delaunay_triangulation_3::Edge             Delaunay_edge;
  
      typedef typename Delaunay_triangulation_3::Vertex_handle    Delaunay_vertex_handle;
  
      //Container Types
      ///////////////////////////////////
  
    private:

      typedef std::map<Weighted_alpha_complex_vertex_handle,
		       Medial_axis_vertex_handle>               Alpha_complex_to_medial_axis_vertex_map;

      typedef std::map<Delaunay_cell_handle, 
		       Medial_axis_vertex_handle>               Delaunay_to_medial_axis_cell_map;


      typedef std::map<Medial_axis_edge_canonical,
		       Medial_axis_halfedge_handle>              Medial_axis_vertices_to_edge_map;

      typedef typename std::vector
      <Weighted_alpha_complex_vertex_handle>        Weighted_alpha_complex_vertex_handle_vector;

      typedef typename std::set
      <Weighted_alpha_complex_vertex_handle>        Weighted_alpha_complex_vertex_handle_set;

      typedef typename std::list
      <Delaunay_cell_handle>                        Delaunay_cell_list;

      typedef typename std::set
      <Delaunay_cell_handle>                        Delaunay_cell_set;

      //Map allowing to locate dual of Delaunay cells wrt the alpha-shape.
      typedef typename std::map
      <Delaunay_cell_handle, Locate_type>           Delaunay_cell_to_locate_map;
   
      struct Is_lower_facet
      {

	bool operator()(const Delaunay_facet& f, const Delaunay_facet& g)const
	{
	  Delaunay_facet f_c = f;
	  if(f.first->neighbor(f.second) < f.first)
	    {
	      f_c.first = f.first->neighbor(f.second);
	      f_c.second = f_c.first->index(f.first);
	    }
	  Delaunay_facet g_c = g;
	  if(g.first->neighbor(g.second) < g.first)
	    {
	      g_c.first = g.first->neighbor(g.second);
	      g_c.second = g_c.first->index(g.first);
	    }
	
	  return 
	    (f_c.first < g_c.first) ||
	    (f_c.first == g_c.first && f_c.second < g_c.second);
	}
      };

      //Map the Delaunay facets dual of crossing edges to the alpha-shape
      //vertex that is incident to the crossing-edge.
      typedef typename std::map
      <Delaunay_facet, 
       Weighted_alpha_complex_vertex_handle,
       Is_lower_facet>                              Delaunay_facet_to_vertex_map;
  
      //Map the Delaunay facets dual of alpha-shape edges to the
      //corresponding alpha-shape edges.
      typedef typename std::map
      <Delaunay_facet, 
       Weighted_alpha_complex_edge,
       Is_lower_facet>                              Delaunay_facet_to_edge_map;

      ////////////////
      // Attributes
      ////////////////

    private:

      //Map a Delaunay facet, corresponding to a Voronoi crossing edge, to
      //the alpha-shape vertex that the edge crosses
      Delaunay_facet_to_vertex_map                    m_crossing_edges;

      //Map a Delaunay facet, corresponding to a Voronoi alpha-shape edge,
      //to the alpha-shape edge that is equal to
      Delaunay_facet_to_edge_map                      m_alpha_complex_edges;

      //Map a Voronoi cell to its location (OUTSIDE or INSIDE the medial axis)
      Delaunay_cell_to_locate_map                     m_cells_to_locate;

      //Map vertices of the alpha-complex to their counter part in the medial axis.
      Alpha_complex_to_medial_axis_vertex_map         m_alpha_complex_to_medial_axis_vertices;

      //Map Delaunay cells to the vertices of medial axis representing their dual.
      Delaunay_to_medial_axis_cell_map                m_delaunay_to_medial_axis_cells;

      //Map canonical edges of alpha-complex to their counterpart in the medial axis.
      Medial_axis_vertices_to_edge_map                m_medial_axis_vertices_to_edge;



      ////////////////
      // Constructor
      ////////////////

    public:

      inline T_Union_of_balls_medial_axis_3_builder(void)
      {
      }

      ////////////////
      // Destructor
      ////////////////

    public:

      inline ~T_Union_of_balls_medial_axis_3_builder(void)
      {
      }


      ///////////////////////////////////////
      //! \name Functor 
      //! @{
      ///////////////////////////////////////

    public:
  
      //! \fn OutputIterator operator()(UnionOfBallsMedialAxis3& medial_axis)
      //!
      //! \brief Functor constructing the medial axis of an union of balls
      //!
      //! Given a set of spheres in the range [begin, end), this functor
      //! computes the medial axis of their union and store it in a data
      //! structure via the output iterator out. It is possible to set an
      //! output stream to collect high level information during the
      //! processing.
      inline void operator()(UnionOfBallsMedialAxis3& medial_axis)
      {
	this->reset();
	//Here we assume that the Alpha complex and the Delaunay
	//triangulation were already computed and attached to the medial axis

	this->add_singular_faces_to_medial_axis(medial_axis.get_alpha_complex(), medial_axis);

	//If there is only singular facets, the medial axis is only
	//composed of singular simplices of the alpha-shape
	std::list<Weighted_alpha_complex_facet> facets;
	medial_axis.get_alpha_complex().get_alpha_shape_facets
	  (std::back_inserter(facets), Weighted_alpha_complex_3::REGULAR);
	if(facets.empty())
	  return;

	//If dt has no tetrahedron, it is finished
	if(medial_axis.get_Delaunay_triangulation().dimension() < 3)
	  return;

	this->collect_crossing_and_alpha_complex_edges
	  (medial_axis.get_Delaunay_triangulation(),
	   medial_axis.get_Delaunay_triangulation().finite_facets_begin(),
	   medial_axis.get_Delaunay_triangulation().finite_facets_end(),
	   medial_axis.get_alpha_complex());

	this->label_Voronoi_vertices_being_center_of_balls
	  (medial_axis.get_Delaunay_triangulation(),
	   medial_axis.get_Delaunay_triangulation().finite_cells_begin(),
	   medial_axis.get_Delaunay_triangulation().finite_cells_end());

	this->label_all_infinite_Voronoi_vertices(medial_axis.get_Delaunay_triangulation());

	this->label_Voronoi_vertices_from_Voronoi_cells
	  (medial_axis.get_Delaunay_triangulation(),
	   medial_axis.get_Delaunay_triangulation().finite_vertices_begin(),
	   medial_axis.get_Delaunay_triangulation().finite_vertices_end());

	//vertices are labelled INSIDE to the medial axis
	this->add_not_singular_facets_to_medial_axis
	  (medial_axis.get_Delaunay_triangulation().edges_begin(),
	   medial_axis.get_Delaunay_triangulation().edges_end(),
	   medial_axis);

      }
  
      ////////////////////////////////////////
      //! @}
      ////////////////////////////////////////

      ///////////////////////////////////////
      //Methods  
      ///////////////////////////////////////

      /////////////////////
      //! \name Accessors
      //! @{
      /////////////////////
  
    public:

      //////////////////////////////////////////////////////////////////////////////

      //! \fn const Delaunay_facet_to_vertex_map& get_crossing_edges()const
      //! \brief Return the map from crossing-edges to the incident alpha-shape vertices.
      inline  const Delaunay_facet_to_vertex_map& get_crossing_edges(void)const
      {
	return this->m_crossing_edges;
      }

      //////////////////////////////////////////////////////////////////////////////

      //! \fn const Delaunay_facet_to_edge_map& get_alpha_complex_edges()const
      //! \brief Return the map from alpha-shape edges to the corresponding edges in the alpha-shape
      inline const Delaunay_facet_to_edge_map& get_alpha_complex_edges(void)const
      {
	return this->m_alpha_complex_edges;
      }

      //////////////////////////////////////////////////////////////////////////////

      //! \fn const Delaunay_cell_to_locate_map& get_cells_location()const
      //! \brief Return the map from dual of Voronoi vertices to their location wrt the alpha-shape
      inline const Delaunay_cell_to_locate_map& get_cells_location(void)const
      {
	return this->m_cells_to_locate;
      }

      //////////////////
      //! @}
      //////////////////

      //Private accessors
      /////////////////////

    private:

      //////////////////////////////////////////////////////////////////////////////
  
      //Return the ith % 4 vertex of the cell c
      template <class CellHandle, class VertexHandle>
      inline void get_ith_mod_vertex(unsigned i, CellHandle c, VertexHandle& v)const
      {
	v = c->vertex(i % 4);
      }

      //////////////////////////////////////////////////////////////////////////////

      //search the common tetrahedron of two distinct incident triangles.
      inline Delaunay_cell_handle get_common_cell(const Delaunay_facet& f, const Delaunay_facet& g)const
      {
	assert(!this->are_equal(f,g));
	assert(this->has_common_cell(f, g));

	Delaunay_cell_handle cf1 = f.first;
	Delaunay_cell_handle cf2 = cf1->neighbor(f.second);
	Delaunay_cell_handle cg1 = g.first;
	Delaunay_cell_handle cg2 = cg1->neighbor(g.second);

	assert(cf1 == cg1 || cf1 == cg2 || cf2 == cg1 || cf2 == cg2);

	if(cf1 == cg1 || cf1 == cg2)
	  return cf1;
	else 
	  return cf2;
      }

      //////////////////////////////////////////////////////////////////////////////

      inline Locate_type get_locate_tag(Delaunay_cell_handle c, const Delaunay_triangulation_3& delaunay)const
      {
	assert(this->is_located(c, delaunay));

	if(delaunay.is_infinite(c)) 
	  return OUTSIDE_TAG;
	return this->m_cells_to_locate.find(c)->second;
      }

      //////////////////////////////////////////////////////////////////////////////

      inline unsigned get_number_of_located_cells()const
      {
	return this->m_cells_to_locate.size();
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //Modifiers
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  
    private:

      inline void reset(void)
      {
	this->m_crossing_edges.clear();
	this->m_alpha_complex_edges.clear();
	this->m_cells_to_locate.clear();
	this->m_alpha_complex_to_medial_axis_vertices.clear(); 
	this->m_delaunay_to_medial_axis_cells.clear();
	this->m_medial_axis_vertices_to_edge.clear();
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void insert_crossing_edge
      (const Delaunay_facet& f, Weighted_alpha_complex_vertex_handle v){
    
	this->m_crossing_edges.insert(std::make_pair(f, v));
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void insert_alpha_complex_edge
      (const Delaunay_facet& f, const Weighted_alpha_complex_edge& e)
      {
	this->m_alpha_complex_edges.insert(std::make_pair(f, e));
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void insert_located_cell(Delaunay_cell_handle c, Locate_type l)
      {
	this->m_cells_to_locate.insert(std::make_pair(c, l));
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void tag_outside(const Delaunay_triangulation_3& delaunay, Delaunay_cell_handle c)
      {
	//c is not located
	assert(!this->is_located(c, delaunay));
	//all cells are not located
	assert(!this->all_cells_are_located(delaunay));
    
	unsigned nb = this->get_number_of_located_cells();

	this->insert_located_cell(c, OUTSIDE_TAG);

	//strictly one cell _was located
	assert(nb + 1 == this->get_number_of_located_cells());
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void tag_inside(const Delaunay_triangulation_3& delaunay, Delaunay_cell_handle c)
      {
	//c is not located
	assert(!this->is_located(c, delaunay));
	//all cells are not located
	assert(!this->all_cells_are_located(delaunay));
    
	unsigned nb = this->get_number_of_located_cells();

	this->insert_located_cell(c, INSIDE_TAG);

	//strictly one cell was located
	assert(nb + 1 == this->get_number_of_located_cells());
      }
  
      //////////////////////////////////////////////////////////////////////////////

      inline void tag_same_as(const Delaunay_triangulation_3& delaunay,
			      Delaunay_cell_handle c1, Delaunay_cell_handle c2)
      {
	if(this->is_outside(c2, delaunay))
	  this->tag_outside(delaunay, c1);
	else
	  this->tag_inside(delaunay, c1);
      }
  
      //////////////////////////////////////////////////////////////////////////////

      inline void tag_opposed_to(const Delaunay_triangulation_3& delaunay,
				 Delaunay_cell_handle c1, Delaunay_cell_handle c2)
      {
	if(this->is_outside(c2, delaunay))
	  this->tag_inside(delaunay, c1);
	else
	  this->tag_outside(delaunay, c1);
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //Queries
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  
    private:

      inline bool are_equal(const Delaunay_facet& f, const Delaunay_facet& g)const
      {
	Delaunay_cell_handle cf1 = f.first;
	Delaunay_cell_handle cf2 = cf1->neighbor(f.second);
	Delaunay_cell_handle cg1 = g.first;
	Delaunay_cell_handle cg2 = cg1->neighbor(g.second);

	return
	  (cf1 == cg1 && cf2 == cg2) || 
	  (cf2 == cg1 && cf1 == cg2);
      }
  
      //////////////////////////////////////////////////////////////////////////////

      inline bool has_common_cell(const Delaunay_facet& f, const Delaunay_facet& g)const
      {
	Delaunay_cell_handle cf1 = f.first;
	Delaunay_cell_handle cf2 = cf1->neighbor(f.second);
	Delaunay_cell_handle cg1 = g.first;
	Delaunay_cell_handle cg2 = cg1->neighbor(g.second);

	return (cf1 == cg1 || cf1 == cg2 || cf2 == cg1 || cf2 == cg2);
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool is_crossing_edge(const Delaunay_facet& f)const
      {
	Delaunay_facet mirror(f.first->neighbor(f.second),
			      f.first->neighbor(f.second)->index(f.first));
	return 
	  this->m_crossing_edges.find(f)      != this->m_crossing_edges.end() ||
	  this->m_crossing_edges.find(mirror) != this->m_crossing_edges.end();
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool is_alpha_complex_edge(const Delaunay_facet& f)const
      {
	Delaunay_facet mirror(f.first->neighbor(f.second),
			      f.first->neighbor(f.second)->index(f.first));

	return 
	  this->m_alpha_complex_edges.find(f)      != this->m_alpha_complex_edges.end() ||
	  this->m_alpha_complex_edges.find(mirror) != this->m_alpha_complex_edges.end();
      }

      //////////////////////////////////////////////////////////

      inline bool has_incident_alpha_complex_edge(Delaunay_cell_handle c)const
      {
      
	for(unsigned i = 0; i < 4; i++)
	  if(this->is_alpha_complex_edge(Delaunay_facet(c, i)))
	    return true;
      
	return false;
      }

      //////////////////////////////////////////////////////////

      inline bool has_all_incident_crossing_edges(Delaunay_cell_handle c)const
      {
    
	for(unsigned i = 0; i < 4; i++)
	  if(!this->is_crossing_edge(Delaunay_facet(c, i)))
	    return false;
    
	return true;
      }


      //////////////////////////////////////////////////////////////////////////////

      inline bool is_located(Delaunay_cell_handle c, const Delaunay_triangulation_3& delaunay)const
      {
	return delaunay.is_infinite(c) || 
	  this->m_cells_to_locate.find(c) != this->m_cells_to_locate.end();
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool is_outside(Delaunay_cell_handle c, const Delaunay_triangulation_3& delaunay)const
      {
	return this->get_locate_tag(c, delaunay) == OUTSIDE_TAG;
      }
      //////////////////////////////////////////////////////////////////////////////

      inline bool is_inside(Delaunay_cell_handle c, const Delaunay_triangulation_3& delaunay)const
      {
	return this->get_locate_tag(c, delaunay) == INSIDE_TAG;
      }
      //////////////////////////////////////////////////////////////////////////////

      inline bool is_same_side(Delaunay_cell_handle c1, Delaunay_cell_handle c2, 
			       const Delaunay_triangulation_3& delaunay)const
      {
	return this->get_locate_tag(c1, delaunay) == this->get_locate_tag(c2, delaunay);
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool all_cells_are_located(const Delaunay_triangulation_3& delaunay)const
      {
	return delaunay.number_of_cells() == this->get_number_of_located_cells();
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool has_coherent_tags(const Delaunay_triangulation_3& delaunay, const Delaunay_facet& f)const
      {
	Delaunay_cell_handle c1 = f.first;
	Delaunay_cell_handle c2 = c1->neighbor(f.second);

	if(this->is_crossing_edge(f))
	  return true;
	else
	  return this->is_same_side(c1, c2, delaunay);
      }

      //////////////////////////////////////////////////////////////////////////////

      //four intersection points may have two common spheres bounding them: in
      //such a case, the 4 points are on the intersection circle and the
      //tetrahedron is plate. The center of spheres are both Voronoi
      //vertices, so there is no unicity of the Voronoi vertex associated
      //to such a tetrahedron
      inline bool is_center_of_input_ball(const Delaunay_triangulation_3& delaunay, 
					  Delaunay_cell_handle c)const
      {
      
	Weighted_alpha_complex_vertex_handle_vector vertices;
	this->collect_alpha_complex_vertices_of_delaunay_cell
	  (delaunay, c, std::back_inserter(vertices));
      
	for(unsigned i = 0; i < vertices.size(); i++)
	  if(this->is_Voronoi_vertex_of(delaunay, vertices[i], c))
	    return true;
      
	return false;
      }


      //////////////////////////////////////////////////////////////////////////////

      inline bool
      is_unique_center_of_input_ball(Delaunay_cell_handle c,
				     Weighted_alpha_complex_vertex_handle& v,
				     const Delaunay_triangulation_3& delaunay)const
      {
    
	Weighted_alpha_complex_vertex_handle_vector vertices;
	this->collect_alpha_complex_vertices_of_delaunay_cell
	  (delaunay, c, std::back_inserter(vertices));

	bool is_center = false;
	for(unsigned i = 0; i < vertices.size(); i++)
	  if(this->is_Voronoi_vertex_of(delaunay, vertices[i], c))
	    {
	      if(!is_center)
		{
		  v = vertices[i];
		  is_center = true;
		}
	      else
		return false;
	    }
    
	return is_center;
      }

      //////////////////////////////////////////////////////////////////////////////

      //check that boundary point represented by u is on the sphere
      //represented by v. To do that, we collect the vertices in the
      //alpha-complex bounding the alpha-complex facet associated to u,
      //and look for v.
      inline bool is_on_sphere
      (Delaunay_vertex_handle u, Weighted_alpha_complex_vertex_handle v)const
      {      
	Weighted_alpha_complex_vertex_handle_set vertices;
	this->collect_alpha_complex_vertices_of_delaunay_vertex(u, std::inserter(vertices, vertices.begin()));
	return vertices.find(v) != vertices.end();
      }

      //////////////////////////////////////////////////////////////////////////////

      //check that v is the dual of c
      inline bool is_Voronoi_vertex_of
      (const Delaunay_triangulation_3& delaunay,
       Weighted_alpha_complex_vertex_handle v, Delaunay_cell_handle c)const
      {

	if(delaunay.is_infinite(c)) 
	  return false;

	for(unsigned i = 0; i < 4; i++)
	  if(!this->is_on_sphere(c->vertex(i), v))
	    return false;

	return true;
      }

      //////////////////////////////////////////////////////////////////////////////

      //check that v is a Voronoi vertex bounding the dual of f
      inline bool is_alpha_complex_vertex_bounding_Voronoi_edge
      (const Delaunay_triangulation_3& delaunay,
       Weighted_alpha_complex_vertex_handle v, const Delaunay_facet& f)const
      {
      
	Delaunay_cell_handle c1 = f.first;
	Delaunay_cell_handle c2 = c1->neighbor(f.second);
      
	return
	  this->is_Voronoi_vertex_of(delaunay, v, c1) || 
	  this->is_Voronoi_vertex_of(delaunay, v, c2);  

      }

      //////////////////////////////////////////////////////////////////////////////

      template<class InputIterator>
      inline bool cells_have_coherent_tags(const Delaunay_triangulation_3& delaunay, 
					   InputIterator begin, InputIterator end)const
      {

	for(InputIterator it = begin; it != end; it++)
	  for(unsigned i = 0; i < 4; i++)
	    if(!this->has_coherent_tags(delaunay, Delaunay_facet(it, i)))
	      return false;
      
	return true;
      }

      //////////////////////////////////////////////////////////////////////////////

      template<class InputIterator>
      inline bool has_a_not_boundary_located_Voronoi_vertex
      (InputIterator begin, InputIterator end, Delaunay_cell_handle& c,
       const Delaunay_triangulation_3& delaunay)const
      {
	//std::cout << "inspecting" << std::endl;
	for(InputIterator it = begin; it != end; it++)
	  if(this->is_located(*it, delaunay))
	    if(!this->has_incident_alpha_complex_edge(*it) &&
	       !this->has_all_incident_crossing_edges(*it))
	      {
		//if(delaunay.is_infinite(*it))
		//std::cout << " is infinite !" << std::endl;
		c = *it;
		return true;
	      }

	return false;
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool has_a_not_boundary_located_Voronoi_vertex
      (const Delaunay_triangulation_3& delaunay, Delaunay_vertex_handle v, Delaunay_cell_handle& c)const
      {
	Delaunay_cell_list incident_cells;
	delaunay.incident_cells(v, std::back_inserter(incident_cells));

	return this->has_a_not_boundary_located_Voronoi_vertex
	  (incident_cells.begin(), incident_cells.end(), c, delaunay);
      }
  
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //Steps of the algorithm
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  
    private:

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 1 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      inline Medial_axis_vertex_handle insert_vertex_in_medial_axis
      (Weighted_alpha_complex_vertex_handle u,
       bool is_singular,
       UnionOfBallsMedialAxis3& medial_axis)
      {
	typename Alpha_complex_to_medial_axis_vertex_map::const_iterator 
	  it = this->m_alpha_complex_to_medial_axis_vertices.find(u);
	if(it != this->m_alpha_complex_to_medial_axis_vertices.end())
	  return (*it).second;

	Medial_axis_vertex_handle v = medial_axis.vertices_push_back(u, is_singular);
	this->m_alpha_complex_to_medial_axis_vertices.insert(std::make_pair(u, v));
	return v;
      }


      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      inline Medial_axis_vertex_handle insert_vertex_in_medial_axis
      (Delaunay_cell_handle c,
       UnionOfBallsMedialAxis3& medial_axis)
      {
	typename Delaunay_to_medial_axis_cell_map::const_iterator 
	  it = this->m_delaunay_to_medial_axis_cells.find(c);
	if(it != this->m_delaunay_to_medial_axis_cells.end())
	  return (*it).second;

	Medial_axis_vertex_handle v = medial_axis.vertices_push_back(c);
	this->m_delaunay_to_medial_axis_cells.insert(std::make_pair(c, v));
	return v;
      }


      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      template<class InputIterator>
      inline void add_singular_vertices_to_medial_axis(InputIterator begin,
						       InputIterator end,
						       UnionOfBallsMedialAxis3& medial_axis)
      {
	for(InputIterator it = begin; it != end; it++)
	  this->insert_vertex_in_medial_axis(*it, true, medial_axis);
      }


      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      inline Medial_axis_halfedge_handle insert_edge_in_medial_axis
      (const Medial_axis_edge_canonical& e,
       bool is_singular,
       UnionOfBallsMedialAxis3& medial_axis)
      {
	typename Medial_axis_vertices_to_edge_map::const_iterator 
	  it = this->m_medial_axis_vertices_to_edge.find(e);
	if(it != this->m_medial_axis_vertices_to_edge.end())
	  return (*it).second;

	Medial_axis_halfedge_handle h = medial_axis.edges_push_back(is_singular);
	h->set_vertex(e.get<0>());
	h->opposite()->set_vertex(e.get<1>());
	this->m_medial_axis_vertices_to_edge.insert(std::make_pair(e, h));
	return h;
      }


      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  

      template<class InputIterator>
      inline void add_singular_edges_to_medial_axis(InputIterator begin,
						    InputIterator end,
						    UnionOfBallsMedialAxis3& medial_axis)
      {
	for(InputIterator it = begin; it != end; it++)
	  {
	    Medial_axis_vertex_handle 
	      u = this->insert_vertex_in_medial_axis((*it).first->vertex((*it).second), 
						     false, medial_axis);
	    Medial_axis_vertex_handle 
	      v = this->insert_vertex_in_medial_axis((*it).first->vertex((*it).third), 
						     false, medial_axis);
	    if(u > v)
	      std::swap(u, v);

	    this->insert_edge_in_medial_axis(boost::make_tuple(u, v), true, medial_axis);
	  }
      }


      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  

      template<class InputIterator>
      inline void add_singular_facets_to_medial_axis(InputIterator begin,
						     InputIterator end,
						     UnionOfBallsMedialAxis3& medial_axis)
      {
	for(InputIterator it = begin; it != end; it++)
	  {
	    Medial_axis_vertex_handle 
	      u = this->insert_vertex_in_medial_axis((*it).first->vertex(((*it).second + 1) % 4), 
						     false, medial_axis);
	    Medial_axis_vertex_handle 
	      v = this->insert_vertex_in_medial_axis((*it).first->vertex(((*it).second + 2) % 4), 
						     false, medial_axis);
	    Medial_axis_vertex_handle 
	      w = this->insert_vertex_in_medial_axis((*it).first->vertex(((*it).second + 3) % 4), 
						     false, medial_axis);
	    if(v > w)
	      std::swap(v, w);
	    if(u > v)
	      std::swap(u, v);
	    if(v > w)
	      std::swap(v, w);
	    Medial_axis_halfedge_handle h1 =
	      this->insert_edge_in_medial_axis(boost::make_tuple(u, v), false, medial_axis);
	    Medial_axis_halfedge_handle h2 =
	      this->insert_edge_in_medial_axis(boost::make_tuple(u, w), false, medial_axis);
	    Medial_axis_halfedge_handle h3 =
	      this->insert_edge_in_medial_axis(boost::make_tuple(v, w), false, medial_axis);
	    Medial_axis_face_handle f = medial_axis.faces_push_back(*it);
	    f->add_vertex(u);
	    f->add_vertex(v);
	    f->add_vertex(w);
	  }
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
  
      inline void add_singular_faces_to_medial_axis(const Weighted_alpha_complex_3& alpha_complex,
						    UnionOfBallsMedialAxis3& medial_axis)
      {
	std::list<Weighted_alpha_complex_vertex_handle> vertices;
	alpha_complex.get_alpha_shape_vertices(std::back_inserter(vertices),
					       Weighted_alpha_complex_3::SINGULAR);
	this->add_singular_vertices_to_medial_axis(vertices.begin(), vertices.end(), medial_axis);

	std::list<Weighted_alpha_complex_edge> edges;
	alpha_complex.get_alpha_shape_edges(std::back_inserter(edges),
					    Weighted_alpha_complex_3::SINGULAR);
	this->add_singular_edges_to_medial_axis(edges.begin(), edges.end(), medial_axis);

	std::list<Weighted_alpha_complex_facet> facets;
	alpha_complex.get_alpha_shape_facets(std::back_inserter(facets),
					     Weighted_alpha_complex_3::SINGULAR);
	this->add_singular_facets_to_medial_axis(facets.begin(), facets.end(), medial_axis);

      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 3 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      template <class OutputIterator>
      inline OutputIterator collect_alpha_complex_vertices_of_delaunay_vertex
      (Delaunay_vertex_handle v, OutputIterator out)const
      {
	return v->point().get_spheres(out);
      }

      //////////////////////////////////////////////////////////

      template <class OutputIterator>
      inline OutputIterator collect_alpha_complex_vertices_of_delaunay_facet
      (const Delaunay_facet& f, OutputIterator out)const
      {

	Delaunay_vertex_handle v1, v2, v3;

	this->get_ith_mod_vertex(f.second + 1, f.first, v1);
	this->get_ith_mod_vertex(f.second + 2, f.first, v2);
	this->get_ith_mod_vertex(f.second + 3, f.first, v3);

	Weighted_alpha_complex_vertex_handle_set vertices_of_v1;
	Weighted_alpha_complex_vertex_handle_set vertices_of_v2;
	Weighted_alpha_complex_vertex_handle_set vertices_of_v3;
	this->collect_alpha_complex_vertices_of_delaunay_vertex
	  (v1, std::inserter(vertices_of_v1, vertices_of_v1.begin()));
	this->collect_alpha_complex_vertices_of_delaunay_vertex
	  (v2, std::inserter(vertices_of_v2, vertices_of_v2.begin()));
	this->collect_alpha_complex_vertices_of_delaunay_vertex
	  (v3, std::inserter(vertices_of_v3, vertices_of_v3.begin()));
	for(typename Weighted_alpha_complex_vertex_handle_set::const_iterator it = vertices_of_v1.begin(); it != vertices_of_v1.end(); it++)
	  std::cout << "[" << (*it)->point().point() << "] ";
	std::cout << std::endl;
	for(typename Weighted_alpha_complex_vertex_handle_set::const_iterator it = vertices_of_v2.begin(); it != vertices_of_v2.end(); it++)
	  std::cout << "[" << (*it)->point().point() << "] ";
	std::cout << std::endl; 
	for(typename Weighted_alpha_complex_vertex_handle_set::const_iterator it = vertices_of_v3.begin(); it != vertices_of_v3.end(); it++)
	  std::cout << "[" << (*it)->point().point() << "] ";
	std::cout << std::endl;
            
	Weighted_alpha_complex_vertex_handle_set common_vertices_v1_v2;
	std::set_intersection(vertices_of_v1.begin(),
			      vertices_of_v1.end(),
			      vertices_of_v2.begin(),
			      vertices_of_v2.end(),
			      std::inserter(common_vertices_v1_v2, common_vertices_v1_v2.end()));
	std::cout << "common 1 and 2 ? " << common_vertices_v1_v2.size() << std::endl;
	return std::set_intersection(common_vertices_v1_v2.begin(),
				     common_vertices_v1_v2.end(),
				     vertices_of_v3.begin(),
				     vertices_of_v3.end(),
				     out);
      }

      //////////////////////////////////////////////////////////

      template <class OutputIterator>
      inline OutputIterator collect_alpha_complex_vertices_of_delaunay_cell
      (const Delaunay_triangulation_3& delaunay, Delaunay_cell_handle c, OutputIterator out)const
      {

	Weighted_alpha_complex_vertex_handle_set common_vertices_1;
	Weighted_alpha_complex_vertex_handle_set common_vertices_2;

	assert(!delaunay.is_infinite(c));

	this->collect_alpha_complex_vertices_of_delaunay_vertex
	  (c->vertex(0), std::inserter(common_vertices_1, common_vertices_1.begin()));

	this->collect_alpha_complex_vertices_of_delaunay_facet
	  (Delaunay_facet(c, 0), std::inserter(common_vertices_2, common_vertices_2.end()));
    
	return std::set_intersection(common_vertices_1.begin(), common_vertices_1.end(),
				     common_vertices_2.begin(), common_vertices_2.end(), out);
      }

      //////////////////////////////////////////////////////////

      template<class InputIterator>
      inline void collect_crossing_and_alpha_complex_edges(const Delaunay_triangulation_3& delaunay, 
							   InputIterator begin, InputIterator end,
							   const Weighted_alpha_complex_3& alpha_complex)
      {
    
	// Weighted_alpha_complex_cell_handle c; int i, j;
	for(InputIterator it = begin; it != end; it++)
	  {
	    Weighted_alpha_complex_vertex_handle_vector common_vertices;
	    this->collect_alpha_complex_vertices_of_delaunay_facet
	      (*it, std::back_inserter(common_vertices));
	    assert(common_vertices.size() <= 2);
	    std::cout << "number of common balls of Delaunay facet: " << common_vertices.size() << std::endl;
	    if(common_vertices.size() == 1)
	      {
		std::cout << "expecting only one common vertex " << std::endl;
		this->insert_crossing_edge(*it, common_vertices.front());
	      }

	    //see Amenta: when there are two common input balls (alias
	    //vertices of alpha-complex), the center of one of them
	    //possibly does not bound the dual edge, so its not an
	    //alpha-complex edge but a crossing edge. Question: is it
	    //possible to have none bounding the dual edge ?
	    else if(common_vertices.size() == 2)
	      {
		bool is_Voronoi_u = 
		  this->is_alpha_complex_vertex_bounding_Voronoi_edge(delaunay, common_vertices.back() , *it);
		bool is_Voronoi_v = 
		  this->is_alpha_complex_vertex_bounding_Voronoi_edge(delaunay, common_vertices.front(), *it);
	    
	  
		if(is_Voronoi_u && is_Voronoi_v)
		  {
		    Weighted_alpha_complex_cell_handle c;
		    int i,j;
		    alpha_complex.is_edge(common_vertices.back(), common_vertices.front(), c, i, j);
		    this->insert_alpha_complex_edge(*it, Weighted_alpha_complex_edge(c, i, j));
		  }
		else if(is_Voronoi_u)
		  this->insert_crossing_edge(*it, common_vertices.front());
		else if(is_Voronoi_v)
		  this->insert_crossing_edge(*it, common_vertices.back());
		else
		  assert(false);
	      
	      }
	  }
      
      }
  
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 4 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      template <class InputIterator>
      inline void label_Voronoi_vertices_being_center_of_balls
      (const Delaunay_triangulation_3& delaunay, InputIterator begin, InputIterator end)
      {
	for(InputIterator it = begin; it != end; it++)
	  if(!delaunay.is_infinite(it))
	    if(this->is_center_of_input_ball(delaunay, it))
	      this->tag_inside(delaunay, it);
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 5 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      template <class InputIterator>
      inline void label_all_infinite_Voronoi_vertices
      (InputIterator begin, InputIterator end)
      {
	for(InputIterator it = begin; it != end; it++)
	  this->insert_located_cell(*it, OUTSIDE_TAG);
      }

      //////////////////////////////////////////////////////////////////////////////

      inline void label_all_infinite_Voronoi_vertices(const Delaunay_triangulation_3& delaunay)
      {
	Delaunay_cell_list cells;
	delaunay.incident_cells(delaunay.infinite_vertex(), std::back_inserter(cells));
	this->label_all_infinite_Voronoi_vertices(cells.begin(), cells.end());
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 6 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      //////////////////////////////////////////////////////////////////////////////

      //collect all Voronoi vertices reachable from c bounding the
      //Voronoi cell of v such that we do not follow a crossing edge.
      inline void collect_Voronoi_vertices_from(Delaunay_cell_handle c,
						Delaunay_vertex_handle v,
						Delaunay_cell_set& cells)const
      {

	assert(c->has_vertex(v));

	for(int i = 0; i < 4; i++)
	  if(i != c->index(v))
	    if(!this->is_crossing_edge(Delaunay_facet(c, i)))
	      if(cells.find(c->neighbor(i)) == cells.end())
		{
		  cells.insert(c->neighbor(i));
		  this->collect_Voronoi_vertices_from(c->neighbor(i), v, cells);
		}
      }

      //////////////////////////////////////////////////////////////////////////////

      template <class InputIterator>
      inline bool tag_same_all_unlabel_Voronoi_vertices_in_set
      (const Delaunay_triangulation_3& delaunay, 
       InputIterator begin, InputIterator end, Delaunay_cell_handle c)
      {
	bool b = false;
	for(InputIterator it = begin; it != end; it++)
	  if(!this->is_located(*it, delaunay))
	    {
	      this->tag_same_as(delaunay, *it, c);
	      b = true;
	    }
	return b;
      }
      //////////////////////////////////////////////////////////////////////////////

      template <class InputIterator>
      inline bool tag_oppose_all_unlabel_Voronoi_vertices_in_set
      (const Delaunay_triangulation_3& delaunay, 
       InputIterator begin, InputIterator end, Delaunay_cell_handle c)
      {

	bool b = false;
	for(InputIterator it = begin; it != end; it++)
	  if(!this->is_located(*it, delaunay))
	    {
	      this->tag_opposed_to(delaunay, *it, c);
	      b = true;
	    }
	return b;
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool tag_oppose_all_unlabel_Voronoi_vertices_in_cell
      (const Delaunay_triangulation_3& delaunay, Delaunay_vertex_handle v, Delaunay_cell_handle c)
      {

	Delaunay_cell_list incident_cells;
	delaunay.incident_cells(v, std::back_inserter(incident_cells));
	return this->tag_oppose_all_unlabel_Voronoi_vertices_in_set(delaunay, incident_cells.begin(),
								    incident_cells.end(),
								    c);
      }

      //////////////////////////////////////////////////////////////////////////////

      inline bool label_Voronoi_vertices_from_Voronoi_cell
      (const Delaunay_triangulation_3& delaunay, Delaunay_vertex_handle v)
      {

	//we skip Voronoi vertices bounding an alpha-shape edge since we
	//cannot determine if an adjacent Voronoi vertex is inside or
	//outside
	Delaunay_cell_handle start;
	//std::cout << "poulpe"<< std::endl;
	if(!this->has_a_not_boundary_located_Voronoi_vertex(delaunay, v, start))
	  return false;
	Delaunay_cell_set cells;
	this->collect_Voronoi_vertices_from(start, v, cells);
	//std::cout << "poulpe: " << cells.size() << std::endl;
	
	bool b1 = this->tag_same_all_unlabel_Voronoi_vertices_in_set(delaunay, 
								     cells.begin(), cells.end(), start);
      
	bool b2 = this->tag_oppose_all_unlabel_Voronoi_vertices_in_cell(delaunay, v, start);

	return b1 or b2;
      }

      //////////////////////////////////////////////////////////////////////////////

      template<class InputIterator>
      inline void label_all_remaining_Voronoi_vertices
      (const Delaunay_triangulation_3& delaunay, InputIterator begin, InputIterator end)
      {
	for(InputIterator it = begin; it != end; it++)
	  if(!this->is_located(it, delaunay)) 
	    this->tag_outside(delaunay, it);
      }

      //////////////////////////////////////////////////////////////////////////////

      template<class InputIterator>
      inline void label_Voronoi_vertices_from_Voronoi_cells
      (const Delaunay_triangulation_3& delaunay, InputIterator begin, InputIterator end)
      {

	//we perform this operation until there is no new labelling.
	bool b;
	do
	  {
	    b = false;
	    for(InputIterator it = begin; it != end; it++)
	      if(this->label_Voronoi_vertices_from_Voronoi_cell(delaunay, it))
		b = true;
	  }
	while(b);

	for(typename Delaunay_triangulation_3::Finite_cells_iterator it = delaunay.finite_cells_begin();
	    it != delaunay.finite_cells_end(); it++)
	  std::cout << delaunay.dual(it) << ": " << this->m_cells_to_locate.find(it)->second << std::endl;
    
	//all remaining untagged Voronoi vertices are necessarily outside
	if(!this->all_cells_are_located(delaunay))
	  this->label_all_remaining_Voronoi_vertices(delaunay, 
						     delaunay.finite_cells_begin(),
						     delaunay.finite_cells_end());

	assert(this->all_cells_are_located(delaunay));
	assert(this->cells_have_coherent_tags(delaunay, delaunay.cells_begin(), delaunay.cells_end()));
      }

      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////
      //STEP 7 OF ALGORITHM
      //////////////////////////////////////////////////////////////////////////////
      //////////////////////////////////////////////////////////////////////////////

      template <class Circulator, class OutputIterator>
      inline unsigned construct_face_of_medial_axis
      (Circulator begin, UnionOfBallsMedialAxis3& medial_axis, OutputIterator out)
      {

	unsigned nb_crossing_edges = 0;

	Circulator it = begin;
	Circulator end = it;

	//f is the facet just before it
	Circulator last = it; last--;
	Delaunay_facet f = *last;
	//std::cout << "visiting " << (std::distance(it, last) + 1) << " dual edges of the dual facet." << std::endl;
	Medial_axis_vertex_handle added_vh;
	//now, I should look at the vertices in the medial axis, and if
	//not create it.
	do
	  {
	    //c is the cell common to f and it
	    Delaunay_cell_handle c = this->get_common_cell(f, *it);
	    Weighted_alpha_complex_vertex_handle v;
	    Medial_axis_vertex_handle vh;
	    //if(medial_axis.get_Delaunay_triangulation().is_infinite(c))
	    //std::cout << "iterating over v (dual Del is infinite) " << std::endl;
	    //else
	    //std::cout << "iterating: " << medial_axis.get_Delaunay_triangulation().dual(c) << std::endl;

	    //if the dual of f is a crossing edge, we store the
	    //alpha-complex vertex stoping the dual of f.
	    if(this->is_crossing_edge(f))
	      {
		v = this->m_crossing_edges.find(f)->second;
		vh = this->insert_vertex_in_medial_axis(v, false, medial_axis);
		//std::cout << "crossing edge" << std::endl;
		if(vh != added_vh)
		  {
		    //std::cout << "inserting crossing edge" << std::endl;
		    *out = vh;
		    added_vh = vh;
		  }
		nb_crossing_edges++;
	      }

	    //if the dual of f is a alpha-complex vertex, we check that
	    //the Voronoi center is inside the alpha-complex.
	    if(this->is_inside(c, medial_axis.get_Delaunay_triangulation()))
	      {
		//std::cout << "is inside" << std::endl;
		//if there is an input ball whose center is the dual of c, take it
		if(this->is_unique_center_of_input_ball(c, v, medial_axis.get_Delaunay_triangulation()))
		  vh = this->insert_vertex_in_medial_axis(v, false, medial_axis);
		//if not, just take the dual of c
		else
		  vh = this->insert_vertex_in_medial_axis(c, medial_axis);

		if(vh != added_vh)
		  {
		    //std::cout << "inserting inside" << std::endl;
		    *out = vh;
		    added_vh = vh;
		  }
	      }
      
	    f = *it; 
	    it++;
	  }
	while(it != end);

	//	assert(nb_crossing_edges % 2 == 0);
	return nb_crossing_edges;
      }
    
      //////////////////////////////////////////////////////////////////////////////

      template <class InputIterator>
      inline void add_not_singular_facets_to_medial_axis
      (InputIterator begin, InputIterator end, UnionOfBallsMedialAxis3& medial_axis)
      {
	//std::cout << "number of crossing edges: " << this->m_crossing_edges.size()<< std::endl;
	for(InputIterator it = begin; it != end; it++)
	  {	  
	    std::vector<Medial_axis_vertex_handle> vertices;

	    unsigned nb_crossing_edges = 
	      this->construct_face_of_medial_axis
	      (medial_axis.get_Delaunay_triangulation().incident_facets(*it),
	       medial_axis,
	       std::back_inserter(vertices));
	
	    //if there are two vertices, it is the same vertex
	    if(vertices.size() < 2)
	      continue;

	    Medial_axis_face_handle f = medial_axis.faces_push_back(*it);
	    if(nb_crossing_edges == 0)
	      f->set_full_Voronoi_facet();
	    else
	      f->set_clipped_Voronoi_facet();

	    for(unsigned i = 0; i < vertices.size(); i++)
	      f->add_vertex(vertices[i]);
	    
	    //add the halfedges
	    for(unsigned i = 0; i < vertices.size() - 1; i++)
	      if(vertices[i] < vertices[i+1])
		this->insert_edge_in_medial_axis(boost::make_tuple(vertices[i], vertices[i+1]),
						 false, medial_axis);
	      else if(vertices[i+1] < vertices[i])
		this->insert_edge_in_medial_axis(boost::make_tuple(vertices[i+1], vertices[i]),
						 false, medial_axis);
	          
	    Medial_axis_halfedge_handle h;
	    if(vertices.front() < vertices.back())
	      h = this->insert_edge_in_medial_axis(boost::make_tuple(vertices.front(), vertices.back()),
						   false, medial_axis);
	    else if(vertices.back() < vertices.front())
	      h = this->insert_edge_in_medial_axis(boost::make_tuple(vertices.back(), vertices.front()),
						   false, medial_axis);
	  }
      }

    };

  }//end namespace GT

}//end namespace SBL

#endif

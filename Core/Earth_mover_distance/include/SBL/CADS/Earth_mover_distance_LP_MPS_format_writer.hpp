#ifndef  _SBL_CADS_EMD_LP_MPS_FORMAT_WRITER_HPP_
#define  _SBL_CADS_EMD_LP_MPS_FORMAT_WRITER_HPP_


// http://en.wikipedia.org/wiki/MPS_%28format%29  : MPS file format for LP

namespace SBL
{
  namespace CADS
  {  
   
   template<class VerticesAccessor, class DistanceFunctor> class T_EMD_LP_MPS_writer;
      /**
       \sbl_add_package_internal_class{Earth_mover_distance,

       \class T_EMD_LP_MPS_format_writer

       \brief Writing a LP problem using the MPS format.

       \details 

       \tparam VerticesAccessor Base data structure defining the types
       and accessors\, see Earth_mover_distance.hpp.
       }
    */
    template<class VerticesAccessor, class DistanceFunctor>
    class T_EMD_LP_MPS_format_writer
    {
      public:
      // Description of vertices
      typedef VerticesAccessor                                     Vertices_accessor;
      typedef typename VerticesAccessor::Vertices_container        Vertices_container;
      typedef  DistanceFunctor                                     Distance_functor;
      typedef typename VerticesAccessor::Vertex_rep                Vertex_rep;
      typedef typename Distance_functor::FT                                FT_flow_cost;

      typedef typename VerticesAccessor::FT                        FT_mass;
      typedef typename VerticesAccessor::Index_type                Index_type;
      typedef typename VerticesAccessor::Vertex_value              Vertex_value;
      typedef typename VerticesAccessor::Vertices_iterator         Vertices_iterator;
   
      typedef std::map<Vertex_rep, FT_mass>                        Vertex_to_corrected_mass_map;
      
      static std::pair<double,double>
      dump_LP_into_MPS_file(Vertices_container& source, Vertices_container& demand,
			    Distance_functor dist,
			    const std::string& ofname, std::ostream& out_stats, unsigned verbose);
    };

    //i===============================================================================
    // NB: the source and demand nodes are identified by their indices
    template<class VerticesAccessor, class DistanceFunctor>
    std::pair<double,double> T_EMD_LP_MPS_format_writer<VerticesAccessor,DistanceFunctor>::
    dump_LP_into_MPS_file(Vertices_container& source, Vertices_container& demand, 
			  Distance_functor dist,
			  const std::string& ofname, std::ostream& out_stats, unsigned verbose)
    {
      Vertex_to_corrected_mass_map v2mass;
      Vertices_iterator   sib, sie, dib, die; // iterator on the vertices of the source and demand
      double cumulative_mass_source = 0;
      double cumulative_mass_demand = 0;

      sib =  Vertices_accessor::vertices_begin(source); sie = Vertices_accessor::vertices_end(source);
      unsigned int num_sources = std::distance(sib, sie);
      
      for( ; sib != sie; sib++)
	cumulative_mass_source += Vertices_accessor::get_mass(source, *sib);
  
      dib =  Vertices_accessor::vertices_begin(demand); die = Vertices_accessor::vertices_end(demand);
      unsigned int num_demands = std::distance(dib, die);
      
      for( ; dib != die; dib++)
	cumulative_mass_demand+= Vertices_accessor::get_mass(demand, *dib);

      if(verbose % 2 == 1) 
	out_stats << boost::str(boost::format("STEP writing LP file: num sources and demand vertices are %d %d\n") % num_sources % num_demands);

      //This epsilon correction is not anymore used since source can be
      //lower than demand However, do we keep the epsilon correction in
      //cases of precision errors ? (e.g, demand should be equal to
      //source, but errors give source < demand)

      double epsilon = 0;
      if(cumulative_mass_source < cumulative_mass_demand)
	epsilon = 2*(cumulative_mass_demand - cumulative_mass_source) / Vertices_accessor::get_number_of_vertices(source);
      
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++)
	v2mass[*sib] =  Vertices_accessor::get_mass(source, *sib) + epsilon;
	
      if(verbose % 2 == 1)
	{
	  out_stats << std::setprecision(20);
	  out_stats << "cumulative mass source: " << cumulative_mass_source << std::endl;
	  out_stats << "cumulative mass demand: " << cumulative_mass_demand<< std::endl;
	}

      //compute the volume of sources and demands: if sources is greater
      //or equal to demands, use simplest version; otherwise use general
      //LP.
      bool is_source_geq_demand = !(cumulative_mass_source < cumulative_mass_demand);
      // if(reference_flow > 0) {
      //   is_source_geq_demand = false;
      // }
      FT_flow_cost lower_bound_parameter = std::min(cumulative_mass_source, cumulative_mass_demand);
      // FT_flow_cost upper_bound_parameter = reference_flow + 1.0;

      if(verbose % 2 == 1)
	out_stats << "STEP: dumping the mps file for the LP i.e. " << ofname << "\n\n";
  
      Vertex_rep v_s, v_d; // source and demand
      std::ofstream out(ofname.c_str());

      out << "NAME TESTPROB" << "\n";

      // MPS section: objective and types for constraints
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "ROWS" << "\n";
      out << " N COST" << "\n";
  
      // source nodes: inequality for each vertex
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for(; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
	  std::string def_bound_production_constraints = boost::str(boost::format(" L LIM%d") % i);
	  out << def_bound_production_constraints << "\n";
	}
  
      dib =  Vertices_accessor::vertices_begin(demand),
	die = Vertices_accessor::vertices_end(demand);
      for( ; dib != die; dib++)
	{
	  v_d = *dib;
	  int j = Vertices_accessor::get_index(demand, v_d);
	  if(is_source_geq_demand)
	    {
	      // demand nodes: equality for each vertex
	      std::string def_bound_demand_constraints = boost::str(boost::format(" E EQN%d") % j);
	      out << def_bound_demand_constraints << "\n";
	    }
	  else
	    {
	      // demand nodes: inequality for each vertex
	      std::string def_bound_demand_constraints = boost::str(boost::format(" L LIMB%d") % j);
	      out << def_bound_demand_constraints << "\n";
	    }
	}

      if(!is_source_geq_demand)
	{
	  std::string def_global_lower_bound = boost::str(boost::format(" G LIMC1"));
	  out << def_global_lower_bound << "\n";
	  // std::string def_global_upper_bound = boost::str(boost::format(" L LIMD1"));
	  // out << def_global_upper_bound << "\n";
	}

      // MPS section: linear terms (objective, constraints)
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "COLUMNS" << "\n";

      // flow: compute the unit cost for each edge of the bipartite graph;  plug these values
      //  in the functional and the constraints
      sib = Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
  
      for(; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);

	  dib =  Vertices_accessor::vertices_begin(demand),
	    die = Vertices_accessor::vertices_end(demand);
	  for(; dib != die; dib++)
	    {
	      v_d = *dib;
	      int j = Vertices_accessor::get_index(demand, v_d);

	      FT_flow_cost c = dist(Vertices_accessor::get_value(source, *sib),
				    Vertices_accessor::get_value(demand, *dib));
      
	      // functional
	      std::string var_cost = boost::str(boost::format(" source_%d_demand_%d COST %.20f") % i % j % c);
	      out << var_cost << "\n";
      
	      // constraint on this variable wrt source node
	      std::string var_production = boost::str(boost::format(" source_%d_demand_%d LIM%d 1") % i % j % i);
	      out << var_production << "\n";
	  
	      if(is_source_geq_demand)
		{
		  // constraint on this variable wrt demand node
		  std::string var_demand = boost::str(boost::format(" source_%d_demand_%d EQN%d 1") % i % j % j);
		  out << var_demand << "\n";
		}
	      else
		{
		  std::string var_demand = boost::str(boost::format(" source_%d_demand_%d LIMB%d 1") % i % j % j);
		  out << var_demand << "\n";
		  std::string var_general_lower_bound = boost::str(boost::format(" source_%d_demand_%d LIMC1 1") % i % j);
		  out << var_general_lower_bound << "\n";
		  // std::string var_general_upper_bound = boost::str(boost::format(" source_%d_demand_%d LIMD1 1") % i % j);
		  // out << var_general_upper_bound << "\n";
		}
	    }
	}
  
      // MPS section: right hand side b (Ax \leq b) and c0 (=0 here)
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=

      out << "RHS" << "\n";
  
      // source nodes: update mass in the constraints
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++)
	{
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
	  double sou = v2mass[v_s];
	  std::string bound_production_constraints = boost::str(boost::format(" RHS1 LIM%d %.20f") % i % sou);
	  out << bound_production_constraints << "\n";
	}

      // demand nodes: : update mass in the constraints
      dib =  Vertices_accessor::vertices_begin(demand),
	die = Vertices_accessor::vertices_end(demand);
      for(; dib != die; dib++)
	{
	  v_d = *dib;
	  int j = Vertices_accessor::get_index(demand, v_d);
	  double dem = Vertices_accessor::get_mass(demand, v_d);
	  if(is_source_geq_demand)
	    {
	      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 EQN%d %.20f") % j % dem);
	      out << bound_demand_constraints << "\n";
	    }
	  else
	    {
	      std::string bound_demand_constraints = boost::str(boost::format(" RHS1 LIMB%d %.20f") % j % dem);
	      out << bound_demand_constraints << "\n";
	      std::string lower_bound = boost::str(boost::format(" RHS1 LIMC1 %.20f") % lower_bound_parameter);
	      out << lower_bound << "\n";
	      // std::string upper_bound = boost::str(boost::format(" RHS1 LIMD1 %.20f") % upper_bound_parameter);
	      // out << upper_bound << "\n";
	    }
	}
  
      // MPS section: upper and lower bounds
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out << "BOUNDS" << "\n";
  
      // bipartite graph: the flow must be positive
      sib =  Vertices_accessor::vertices_begin(source),
	sie = Vertices_accessor::vertices_end(source);
      for(; sib != sie; sib++)
	{ 
	  v_s = *sib;
	  int i = Vertices_accessor::get_index(source, v_s);
      
	  dib =  Vertices_accessor::vertices_begin(demand),
	    die = Vertices_accessor::vertices_end(demand);
	  for(; dib != die; dib++)
	    {
	      v_d = *dib;
	      int j = Vertices_accessor::get_index(demand, v_d);
	      std::string var_lower_bounds = boost::str(boost::format(" LO BND1 source_%d_demand_%d 0") % i % j);
	      out << var_lower_bounds << "\n";
	    }
	}
  
      out << "ENDATA" << "\n";
      out.close();
      
      return std::make_pair(cumulative_mass_source, cumulative_mass_demand);
    }




  }//end namespace CADS

}//end namespace SBL


#endif

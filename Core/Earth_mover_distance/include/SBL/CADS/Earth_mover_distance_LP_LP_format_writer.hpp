#ifndef  _SBL_CADS_EMD_LP_LP_FORMAT_WRITER_HPP_
#define  _SBL_CADS_EMD_LP_LP_FORMAT_WRITER_HPP_

/*
http://en.wikipedia.org/wiki/MPS_%28format%29  : MPS file format for LP
http://www-eio.upc.edu/lceio/manuals/cplex-11/html/reffileformatscplex/reffileformatscplex5.html#162381
https://www.ibm.com/support/knowledgecenter/SSSA5P_12.9.0/ilog.odms.cplex.help/CPLEX/FileFormats/topics/LP.html

Maximize
 obj: x1 + 2 x2 + 3 x3 + x4
Subject To
 c1: - x1 + x2 + x3 + 10 x4 <= 20
 c2: x1 - 3 x2 + x3 <= 30
 c3: x2 - 3.5 x4 = 0
Bounds
 0 <= x1 <= 40
 2 <= x4 <= 3
General
 x4
End
*/

namespace SBL
{
  namespace CADS
  {  
   
   template<class VerticesAccessor, class DistanceFunctor> class T_EMD_LP_MPS_writer;
      /**
       \sbl_add_package_internal_class{Earth_mover_distance,

       \class T_EMD_LP_LP_format_writer

       \brief Writing a LP problem using the LP format.

       \details 

       \tparam VerticesAccessor Base data structure defining the types
       and accessors\, see Earth_mover_distance.hpp.
       }
    */
    template<class VerticesAccessor, class DistanceFunctor>
    class T_EMD_LP_LP_format_writer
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
      dump_LP_into_LP_file(Vertices_container& source, Vertices_container& demand,
			    Distance_functor dist,
			    const std::string& ofname, std::ostream& out_stats, unsigned verbose);
    };


    //i===============================================================================
    // NB: the source and demand nodes are identified by their indices
    template<class VerticesAccessor, class DistanceFunctor>
    std::pair<double,double> T_EMD_LP_LP_format_writer<VerticesAccessor,DistanceFunctor>::
    dump_LP_into_LP_file(Vertices_container& source, Vertices_container& demand, 
			  Distance_functor dist,
			  const std::string& ofname, std::ostream& out_stats, unsigned verbose)
    {
      std::ofstream out(ofname.c_str());

      Vertex_to_corrected_mass_map v2mass;
      Vertex_rep vs, vd;
      Vertices_iterator   sib, sie, dib, die; // iterator on the vertices of the source and demand
      double cumulative_mass_source = 0;
      double cumulative_mass_demand = 0;
      double sum_flows_value; // min of the previous
      
      std::map<unsigned, std::string> terms_for_source; // all terms/variables for a source vertex
      std::map<unsigned, std::string> terms_for_demand; // all terms/variables for a demand vertex
      
      // determine the total flow expected and ascribe variables f_ij to sources and demands
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      sib =  Vertices_accessor::vertices_begin(source); sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++){
	vs = *sib; unsigned vsi = Vertices_accessor::get_index(source, vs);
	cumulative_mass_source += Vertices_accessor::get_mass(source, vs);
	terms_for_source[vsi] = ""; // prepare the map for that source vertex
      } 
      
      dib =  Vertices_accessor::vertices_begin(demand);   die = Vertices_accessor::vertices_end(demand);
      for( ; dib != die; dib++){
	vd = *dib; unsigned vdi = Vertices_accessor::get_index(demand, vd);
	cumulative_mass_demand+= Vertices_accessor::get_mass(demand, vd);
	terms_for_demand[vdi] = ""; // prepare the map for that demand vertex
      }
      std::cerr << cumulative_mass_source << " " << cumulative_mass_demand << "\n";
      sum_flows_value = std::min(cumulative_mass_source, cumulative_mass_demand);
      
      // Functional and constraint on sum of all flows
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      std::string functional;
      std::string sum_flows_fij;

      // todo n -> ni and nj
      sib =  Vertices_accessor::vertices_begin(source); sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++){
	vs = *sib; unsigned vsi = Vertices_accessor::get_index(source, vs);

	dib =  Vertices_accessor::vertices_begin(demand); die = Vertices_accessor::vertices_end(demand);
	for( ; dib != die; dib++){
	  vd = *dib; unsigned vdi = Vertices_accessor::get_index(demand, vd);
	  
	  // unit cost for that pair, using the distance functor
	  FT_flow_cost cij = dist(Vertices_accessor::get_value(source, vs),
				  Vertices_accessor::get_value(demand, vd));
	  
	  // an individual term
	  std::string fij = boost::str(boost::format("s_%s_d_%s") % vsi % vdi);
	  std::string term_ij = boost::str(boost::format("%.5f %s") % cij % fij);
	  functional    += ( (functional.length()==0) ? "" : " + ") + term_ij;
	  sum_flows_fij += ( (sum_flows_fij.length()==0) ? "" : " + ") + fij;
	  
	  // todo : +
	  terms_for_source[vsi] = (terms_for_source[vsi].length() ==0) ? fij : terms_for_source[vsi] + " + " + fij;
	  terms_for_demand[vdi] = (terms_for_demand[vdi].length() ==0) ? fij : terms_for_demand[vdi] + " + " + fij;
	    //boost::str(boost::format("%s + %s") % terms_for_demand[vdi] % fij);
	}// end for demands
      }// end for sources

      // the sum of flows must equal the min over sources and targets
      functional = boost::str(boost::format("Minimize\n obj: %s") % functional);
      sum_flows_fij += boost::str(boost::format(" = %.5f") % sum_flows_value);
      
      out << "\\ Functional optimized\n";
      out << functional << "\n\n";

      out << "\\ Constraint on the total flow\n";
      out << sum_flows_fij << "\n\n";
      
      // Bounds on sources
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      sib =  Vertices_accessor::vertices_begin(source); sie = Vertices_accessor::vertices_end(source);
      for( ; sib != sie; sib++){
	vs = *sib; unsigned vsi = Vertices_accessor::get_index(source, vs);
	double max_for_source = Vertices_accessor::get_mass(source, vs);
	std::string ctr_source = boost::str(boost::format("%s <= %.5f\n") % terms_for_source[vsi] % max_for_source);
	out << "\\ Constraint for source of index " << vsi << "\n";
      }
      
      // Bounds on targets
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      dib =  Vertices_accessor::vertices_begin(demand); die = Vertices_accessor::vertices_end(demand);
      for( ; dib != die; dib++){
	  vd = *dib;  unsigned vdi = Vertices_accessor::get_index(demand, vd);
	  double max_for_demand = Vertices_accessor::get_mass(demand, vd);
	  std::string ctr_demand = boost::str(boost::format("%s <= %.5f\n") % terms_for_demand[vdi] % max_for_demand);
	  out << "\\ Constraint for target of index " << vdi << "\n";
	  out << ctr_demand;
      }

      // Positivity of variables
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      assert(0);

      // The end
      //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
      out.close();
      return std::make_pair(cumulative_mass_source, cumulative_mass_demand);

    }// end function dump_LP_into_LP_file

  }//end namespace CADS

}//end namespace SBL


#endif

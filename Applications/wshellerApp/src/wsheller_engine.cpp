#ifndef  _WSHELLER_CPP_
#define  _WSHELLER_CPP_

#include <ostream>
#include <iostream>
#include <fstream>
#include <algorithm>

#include <sys/types.h>
#include <dirent.h>
#include <errno.h>
#include <vector>
#include <string>

//#include <boost/regex.hpp>

#include "Computing_Betti.h"

//i===============================================================================
// Geometric DS
//i===============================================================================
#include <CGAL/Cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Triangulation_vertex_base_with_info_3.h>

#include <CGAL/Regular_triangulation_3.h>
#include <CGAL/Regular_triangulation_euclidean_traits_3.h>

#include <CGAL/Fixed_alpha_shape_3.h>
#include <CGAL/Fixed_alpha_shape_vertex_base_3.h>
#include <CGAL/Fixed_alpha_shape_cell_base_3.h>
#include <CGAL/squared_distance_3.h>

using namespace boost;

typedef CGAL::Exact_predicates_inexact_constructions_kernel    K;
typedef CGAL::Regular_triangulation_euclidean_traits_3<K>      DTB_geom_traits;

//Fixed alpha-shape
typedef CGAL::Fixed_alpha_shape_vertex_base_3<DTB_geom_traits>     Vb;
typedef CGAL::Fixed_alpha_shape_cell_base_3<DTB_geom_traits>       Fb;

//tag on the vertex in the alpha shape
class Tag{

public:

  bool is_water;
  unsigned index;//atomid
  int SO ;

  Tag(bool b,unsigned i, int shell_order):is_water(b),index(i),SO(shell_order){}
  Tag(){}
  
  //int get_SO() const {return SO;}
};

typedef CGAL::Triangulation_vertex_base_with_info_3<Tag, DTB_geom_traits, Vb>  Vb_with_info;

//T3
typedef CGAL::Triangulation_data_structure_3<Vb_with_info,Fb>      Tds;
typedef CGAL::Regular_triangulation_3<DTB_geom_traits, Tds>        DTB_Rt;

typedef CGAL::Fixed_alpha_shape_3<DTB_Rt>     DTB_alpha_shape;
typedef DTB_alpha_shape::Finite_vertices_iterator       Vertex_iterator;  
typedef DTB_alpha_shape::Finite_facets_iterator                  Face_iterator;
typedef DTB_alpha_shape::Finite_edges_iterator                  Edge_iterator;


typedef DTB_geom_traits::Bare_point                               DTB_Point;
typedef DTB_geom_traits::Bare_point                               Point_3;
typedef DTB_geom_traits::Weighted_point                           DTB_Weighted_point;

typedef std::vector<Point_3>                           Points_3;

// DT types
typedef DTB_Rt::Vertex                                   DTB_Vertex;
typedef DTB_Rt::Edge                                     DTB_Edge;
typedef DTB_Rt::Facet                                    DTB_Facet;
typedef DTB_Rt::Cell                                     DTB_Cell;
typedef DTB_Rt::Vertex_handle                            DTB_Vertex_handle;
typedef DTB_Rt::Cell_handle                              DTB_Cell_handle;


//i===============================================================================
// ESBTL to parse the PDB files
//i===============================================================================

#include <ESBTL/default.h>
#include <ESBTL/atom_classifier.h>
#include <ESBTL/weighted_atom_iterator.h>
#include <ESBTL/weighted_atom_iterator.h>
#include <ESBTL/PDB.h>

//#include <Esbtl_my_mandatory_fields.h>

/** Default class to specify to ESBTL::PDB::Line_format which PDB fields of a coordinate line are mandatory.*/
struct My_mandatory_fields{
  static const bool record_name=true;
  static const bool atom_serial_number=true;
  static const bool atom_name=true;
  static const bool alternate_location=false;
  static const bool residue_name=true;
  static const bool chain_identifier=false;
  static const bool residue_sequence_number=true;
  static const bool insertion_code=false;
  static const bool x=true;
  static const bool y=true;
  static const bool z=true;
  static const bool occupancy=true;
  static const bool temperature_factor=true;
  static const bool element=false;//new tag for this application
  static const bool charge_str=false;
  static const bool model_number=true;
};

// line format
// typedef ESBTL::PDB::Line_format<> My_line_format;//default
typedef ESBTL::PDB::Line_format<My_mandatory_fields>                      My_line_format;

// system?
typedef ESBTL::Default_system                                             My_system;
typedef My_system::Atom                                                   PDB_atom;

// builder
typedef ESBTL::All_atom_system_builder<My_system>                         My_builder;

// line reader
typedef ESBTL::PDB_line_selector                                          My_line_selector;
typedef ESBTL::Line_reader<My_line_format, My_line_selector, My_builder>  My_line_reader;

// options for occupancy policy
//OLD typedef ESBTL::Accept_none_occupancy_policy<ESBTL::PDB::Line_format<> > Accept_none_occupancy_policy;
typedef ESBTL::No_occupancy_policy<My_line_format>                             No_occupancy_policy;
typedef ESBTL::Accept_all_occupancy_policy<My_line_format>                     Accept_all_occupancy_policy;
typedef ESBTL::Accept_none_occupancy_policy<My_line_format>                    Accept_none_occupancy_policy;
typedef ESBTL::Max_occupancy_policy<My_line_format>                            Max_occupancy_policy;
typedef ESBTL::Min_occupancy_policy<My_line_format>                            Min_occupancy_policy;
typedef ESBTL::Atom_list_occupancy_policy<My_line_format>                      Atom_list_occupancy_policy;


// ESBTL
//typedef ESBTL::Generic_classifier<ESBTL::Name_and_radius_of_atom<double,PDB_atom> >   Atom_classifier;//Intervor
//OLD typedef ESBTL::Generic_classifier<ESBTL::Radius_of_atom<double,ESBTL::Default_system::Atom> >  T_Atom_classifier;
//typedef ESBTL::Generic_classifier<ESBTL::Radius_of_atom<double,ESBTL::Default_system::Atom> >  Atom_classifier;
typedef ESBTL::Generic_classifier<ESBTL::Radius_of_atom<double, PDB_atom> >  Atom_classifier;


//i===============================================================================
// Shelling machinery
//i===============================================================================

// The shelling uses a priority queue containing vertices of the DT or alpha-shape.
// Semantics:  a vertex in the Q has a SO, but its neighbors have not been visited.

class SO_comparator
{
 public:
  bool operator()(const DTB_Vertex_handle v, const DTB_Vertex_handle w)
  {return v->info().SO < w->info().SO;  }
};
typedef std::multiset<DTB_Vertex_handle, SO_comparator> SO_queue_type;
typedef std::map<int,PDB_atom>       Atomid_to_ESBTL_atom;
typedef Atomid_to_ESBTL_atom::iterator                  Atomid_to_ESBTL_atom_iterator;

// Sketch of Algorithm
//ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
/*
1. load the whole strucutre, with the W molecules
2. compute the 0-shape
3. initialize the queue
4. shell
*/

//enum to select the occupancy policy
enum Occ_pol {OP_FORBIDDEN,OP_ALL,OP_NONE,OP_MAX,OP_MIN,OP_LIST}; 

class Water_shells_selector{
public:
  //Atom_classifier    atom_classifier;      
  std::vector<ESBTL::Default_system> systems;// built by ESBTL  
  Atomid_to_ESBTL_atom atomid_to_esbtl_atom; // to record the fields of ATOM/HETATM entries

  static unsigned max_SO;// max SO : set by the command line analyzer
  DTB_alpha_shape* dtb_as;   // the 0-shape of the system
  SO_queue_type qa;          // priority queue
  
  // True : by default we walk along the a-shape; can be overridden to walk along edges of Delaun
  static double wradius;
  static bool SO_policy_AS;
  static Occ_pol occupancy_mode;
  static char alternate_selected;
  
  std::list<int> protein_indices;    

  //Constructor
  Water_shells_selector() {}
  
  //Destructor
  ~Water_shells_selector() {
    if(dtb_as != NULL) {delete dtb_as; dtb_as=NULL;}
  }

  // Loading the data
  void create_weighted_alpha_shape_from_pdb(std::string& input_file_name);
  // Initialize the shelling : tag all protein atoms  with SO=0,insert into the priority queue
  void init_queue();
  void shell();
  
  // Main function
  void select_water_shells(std::string& input_file_name,std::string& pdb_ofname);

  // Analysis
  void compute_betti_numbers_per_shell(unsigned shell);
  void compute_distances();

  // Reporting
  void write_index_file();
  void write_pdb_file(std::string& pdb_ofname);

  void create_vmd_entry_per_shell(unsigned order,std::ofstream& vmd_file);
  void write_vmd_faces_and_edges(unsigned order,std::ofstream& vmd_file);
  void write_vmd_file(std::string& pdb_ofname);

};

double   Water_shells_selector::wradius = 1.4;
bool     Water_shells_selector::SO_policy_AS=true;
unsigned Water_shells_selector::max_SO = 0;
char 	 Water_shells_selector::alternate_selected = ' ';
Occ_pol  Water_shells_selector::occupancy_mode = OP_FORBIDDEN;

// initialize the shelling : iterate over all vertices of the 0-shape, and
// tag all protein atoms  with SO=0,insert into the priority queue
void Water_shells_selector::init_queue()
{
  assert( dtb_as != NULL );
  Vertex_iterator ita= dtb_as->finite_vertices_begin(), ite=dtb_as->finite_vertices_end();
  for (;ita!=ite;ita++){ 
    if (!(ita->info().is_water)){
    qa.insert(ita);
    ita->info().SO=0;
    }
  }
  std::cout << boost::format("+-+Queue size upon initialization: %1%\n") % qa.size();
} 

void Water_shells_selector::shell()
{
  int tot =0;
  DTB_Vertex_handle v, w;
  assert(Water_shells_selector::max_SO > 0);
  
  //iterate forward up to distance k from A
  while(qa.size()>0){
    //item with least dso
    SO_queue_type::iterator it = qa.begin();//vertex with smallest key
    v = *it; qa.erase(it); tot++;
    
    // max SO allowed reached
    if (v->info().SO > Water_shells_selector::max_SO) 
      break;

    
   // check neighbors w of v, and set their distance to that of v + 1
  std::list<DTB_Edge> incidents_edges;
    dtb_as->incident_edges(v, back_inserter(incidents_edges));
    std::list<DTB_Edge>::iterator ib=incidents_edges.begin();
    std::list<DTB_Edge>::iterator ie=incidents_edges.end();
    for(;ib != ie; ib++){
     DTB_Edge e = *ib;
     
     // grab the second vertex
     w = (e.first)->vertex(e.second);
     if (w==v)  w = (e.first)->vertex(e.third);

      // an edge of the a-shape is either exterior/singular/regular/interior
      if (SO_policy_AS)
	if (dtb_as->classify(e) ==DTB_alpha_shape::EXTERIOR) continue;

      if(w->info().SO!=-1) continue;// set, thus already in PQ
	 
      w->info().SO=v->info().SO+1;// set the SO
      qa.insert(w);              // insert into PQ 
    }//w
  }//qa
  std::cout << boost::format("+-+Number of atoms shelled: %1%\n") % tot;
}

    // former implementation with incident_vertices
//     std::list<DTB_Vertex_handle> incidents;
//     dtb_as->incident_vertices(v, back_inserter(incidents));
//     std::list<DTB_Vertex_handle>::iterator ib=incidents.begin();
//     std::list<DTB_Vertex_handle>::iterator ie=incidents.end();
//     for(;ib != ie; ib++){
//       w = *ib;

void  Water_shells_selector::
create_weighted_alpha_shape_from_pdb(std::string& input_file_name){
  int tot=0;
   DTB_Rt dtb;
   
   My_line_selector sel;
   My_builder builder(this->systems,sel.max_nb_systems());
   

   Atom_classifier atom_classifier;
   My_line_reader line_reader(sel, builder);
   
   bool reading_ok=false;
   switch (occupancy_mode){
   case OP_FORBIDDEN: 
     reading_ok = line_reader.read(input_file_name,No_occupancy_policy(),Water_shells_selector::alternate_selected);
     break;
   case OP_ALL:
     reading_ok = line_reader.read(input_file_name,Accept_all_occupancy_policy(),Water_shells_selector::alternate_selected);
     break;      
   case OP_NONE:
     reading_ok = line_reader.read(input_file_name,Accept_none_occupancy_policy(),Water_shells_selector::alternate_selected);
     break;
   case OP_MAX:
     reading_ok = line_reader.read(input_file_name,Max_occupancy_policy(),Water_shells_selector::alternate_selected);
     break;
   case OP_MIN:
     reading_ok = line_reader.read(input_file_name,Min_occupancy_policy(),Water_shells_selector::alternate_selected);
     break;
   case OP_LIST:
     assert(0);//xfc:plug the list, see AppliManager_intervor.cpp
     //reading_ok = line_reader.read(input_file_name,Atom_list_occupancy_policy(occupancy_selection.begin(),occupancy_selection.end()),Water_shells_selector::alternate_selected);
     break;
   }
  
   if (! reading_ok){
     std::cout << "Problem while reading file" <<std::endl;
     exit(EXIT_FAILURE);
   }

   if ( systems.empty() || systems[0].has_no_model() ){
     std::cout << "No atoms found" << std::endl;
     exit(EXIT_FAILURE);
   }

   const ESBTL::Default_system::Model& model=* systems[0].models_begin();
   for (ESBTL::Default_system::Model::Atoms_const_iterator 
	  it_atm=model.atoms_begin();it_atm!=model.atoms_end();++it_atm){
     
     //PDB_atom at = *it_atm;
     //std::string h = ESBTL::get_element(at);//useless since we may not have this field: 
     //see My_mandatory_fields above
     Atom_classifier::Properties prop = atom_classifier.get_properties(*it_atm);
     
     // record the atom, whatever its type
     atomid_to_esbtl_atom.insert(std::make_pair(it_atm->atom_serial_number(),*it_atm));

     // mark/record all protein atoms, heavy or H : all be be used to dump the final PDB
     if(it_atm->residue_name()!= "HOH" && it_atm->residue_name()!= "SOL")
       protein_indices.push_back(it_atm->atom_serial_number());
      
     // to infer contacts, we use group radii, and do not insert any hydrogen atoms in DTB
     if (it_atm->atom_name()== "HW1" || it_atm->atom_name()== "HW2") continue;//H from W molecules
     if (it_atm->atom_name().at(0)=='H') continue;

     // remove hydrogens with element in complete pdb s!!! :  if (it_atm->atom_name()=="H") continue;
     //   if (it_atm->atom_name()=="H" || it_atm->atom_name()=="HB1"|| 
     // it_atm->atom_name()=="HB2"||it_atm->atom_name()=="HB3"||
     //  it_atm->atom_name()=="HA"||it_atm->atom_name()=="1HH3"|| it_atm->atom_name()=="2HH3" || it_atm->atom_name()=="3HH3" ) continue;                                     //H from protein


     double ri_rw = prop.value()+1.4;
     DTB_Weighted_point wp(DTB_Point(it_atm->x(),it_atm->y(),it_atm->z()), ri_rw*ri_rw);
     DTB_Vertex_handle vh = dtb.insert(wp);
     if (vh == NULL)
       std::cout << boost::format("Warning: atom #%d is hidden\n") % it_atm->atom_serial_number();
      
     if (it_atm->atom_name()== "OW")  vh->info() = Tag(true, it_atm->atom_serial_number(), -1); 
     else 	                       {vh->info() = Tag(false, it_atm->atom_serial_number(), -1);tot++;}
   }

   // check that we have all atoms in the triangulation
   std::cout << "+-+Number of simplices from the Delaunay triangulation of atoms (SAS model)\n";
   std::cout << boost::format("[Verticesces -> Tetraedra]: %1% %2% %3% %4%\n\n")
     % dtb.number_of_vertices()         % dtb.number_of_finite_edges ()
     % dtb.number_of_finite_facets ()   % dtb.number_of_finite_cells ();

   std::cout << boost::format("+-+Number of protein atoms: %1%\n") % protein_indices.size();
   // create the a-shape
   dtb_as = new DTB_alpha_shape(dtb, 0);
 }
 
//xfc-todo: remove order
void Water_shells_selector::write_index_file()
{
  std::ofstream outfile("index_file.txt",std::ios::out);
  if (dtb_as==NULL) std::cout<<"null"<<std::endl;
  std::cout<<"number_of vertices : "<<dtb_as->number_of_vertices()<<std::endl;
  Vertex_iterator ita=dtb_as->finite_vertices_begin(), ite=dtb_as->finite_vertices_end();
  for (;ita!=ite;ita++){
    std::cout<<"Shelling order"<< ita->info().SO<<std::endl;
    if(ita->info().SO == 0) outfile<<ita->info().index<<" ";
    else if (ita->info().SO <= Water_shells_selector::max_SO && ita->info().SO!=-1 ) 
      outfile<<ita->info().index<<" "<<ita->info().index+1<<" "<<ita->info().index+2<<" ";
      }
  outfile.close();
}

//xfc-todo: remove order
// we dump into the final PDB:
// -- all protein atoms ie heavy and hydrogens
// -- all atoms of W molecules whose Oxygen has SO less than the prescription
void Water_shells_selector::write_pdb_file(std::string& pdb_ofname)
{
  std::ofstream outfile(pdb_ofname.c_str(),std::ios::out);
  //iterate over the protein ids stored in the list

  std::list<int>::iterator it = protein_indices.begin(), ite = protein_indices.end();
  for (;it!=ite;it++){
    Atomid_to_ESBTL_atom::iterator itp =  atomid_to_esbtl_atom.find(*it );
    PDB_atom atom = (*itp).second;
    outfile <<ESBTL::PDB::get_atom_pdb_format(atom) <<"\n";
    
  }
  //iterate over the as to recover water molecules
    
  assert (dtb_as!=NULL);
  Vertex_iterator ita= dtb_as->finite_vertices_begin(), itae=dtb_as->finite_vertices_end();
  //int ddd=0;
  for (;ita!=itae;ita++){

    // make sure the atom has been shelled, and that the SO is less than the prescription
    if (ita->info().SO <= Water_shells_selector::max_SO && ita->info().SO!=-1 && ita->info().SO!=0){
      //std::cout<<"Shelling order"<< ita->info().SO<<std::endl;
      //std::cout<<"SIZE of map"<<atomid_to_esbtl_atom.size()<<std::endl;
      //std::cout<<"NUMBER of vertices"<<dtb_as->number_of_vertices()<<std::endl;
      
      int id = ita->info().index;
 
      Atomid_to_ESBTL_atom::iterator ito =  atomid_to_esbtl_atom.find( id );
      Atomid_to_ESBTL_atom::iterator ith1 =  atomid_to_esbtl_atom.find( id+1 );
      Atomid_to_ESBTL_atom::iterator ith2 =  atomid_to_esbtl_atom.find( id+2 );


      assert( ito != atomid_to_esbtl_atom.end());

      // get the atom and write it	
      PDB_atom atom1 = (*ito).second;
      PDB_atom atom2 = (*ith1).second;
      PDB_atom atom3 = (*ith2).second;

      outfile <<ESBTL::PDB::get_atom_pdb_format(atom1) <<"\n"<<ESBTL::PDB::get_atom_pdb_format(atom2)<<"\n"<<ESBTL::PDB::get_atom_pdb_format(atom3)<<"\n";
    }//if
  }//for
  outfile.close();
}


void Water_shells_selector::
select_water_shells(std::string& input_file_name,std::string& pdb_ofname)
{
  create_weighted_alpha_shape_from_pdb(input_file_name);
  init_queue();
  shell();
  //write_index_file(order);
  write_pdb_file(pdb_ofname);

  std::cout << boost::format("\n+++Computation of Betti numbers (beta_0, beta_1, beta_2) and Euler characteristic per shell\n");
  for (unsigned i =0;i<=max_SO;i++) compute_betti_numbers_per_shell(i);
  compute_distances();
  write_vmd_file(pdb_ofname);
}


// For each shell, collect the weighted points of the W molecules
// with a prescribed SO, and  pass them to the compute_betti_numbers() function
void Water_shells_selector::compute_betti_numbers_per_shell(unsigned shell)
{
  if (shell==0) std::cout << boost::format("[Protein    ];");
  else          std::cout << boost::format("[W shell %3d];") % shell;
  
  // weighted points of all balls of the shell processed
  std::list<DTB_Weighted_point> wps;
  Vertex_iterator vit= dtb_as->finite_vertices_begin(), vie=dtb_as->finite_vertices_end();
  for(;vit!=vie;vit++){
    DTB_Vertex_handle v = vit;
    if( v->info().SO!=shell) continue;
    wps.push_back(v->point());
  }
  
  // Betti numbers
  CGAL::cpp0x::tuple<int,int,int> ttt = compute_betti_numbers(wps.begin(), wps.end());
  unsigned b0 = CGAL::cpp0x::get<0>(ttt);
  unsigned b1 = CGAL::cpp0x::get<1>(ttt);
  unsigned b2 = CGAL::cpp0x::get<2>(ttt);
  int chi = b0-b1+b2; 
  std::cout <<  boost::format("%d %d %d; %d\n") %  b0 % b1 % b2 % chi;
}

void Water_shells_selector::create_vmd_entry_per_shell(unsigned order,std::ofstream& vmd_file){
  vmd_file<<"mol new"<<"\n";
  vmd_file<< "mol delrep 0 top"<<"\n";
  boost::format cmd_group("mol rename top {Atoms in shell %s} ");
  cmd_group % order;
  vmd_file<<cmd_group.str()<<"\n";
  boost::format cmd_molinfo("set shell_%s [molinfo top] ");
  cmd_molinfo % order;
  vmd_file<<cmd_molinfo.str()<<"\n";
  boost::format cmd_molid("set molid(%s) $shell_%s ");
  cmd_molid % order %order;
  vmd_file<<cmd_molid<<"\n\n";
}

void Water_shells_selector::write_vmd_faces_and_edges(unsigned order,std::ofstream& vmd_file){
  std::vector<DTB_Weighted_point> points;
  Vertex_iterator vit= dtb_as->finite_vertices_begin(), vie=dtb_as->finite_vertices_end();
  for(;vit!=vie;vit++){
    DTB_Vertex_handle v = vit;
    if( v->info().SO!=order) continue;
    points.push_back(v->point());
    }
  vmd_file<<" graphics $shell_"<<order<<" color "<<order<<"\n";

  // Edges in the 0-shape
  DTB_alpha_shape as_shell(points.begin(),points.end() ,0);
  Edge_iterator eit =as_shell.finite_edges_begin(),eie=as_shell.finite_edges_end();
  for (;eit!=eie;eit++){
    if(as_shell.classify(*eit)==DTB_alpha_shape::EXTERIOR) continue;
    Point_3  p_w_0 = (*eit).first->vertex(eit->second)->point().point();
    Point_3  p_w_1 = (*eit).first->vertex(eit->third)->point().point();

    vmd_file<<"graphics $shell_"<<order<<" cylinder { "<<p_w_0<<" } { "<<p_w_1<<"}"<<" radius 0.04"<<"\n";
  }
  vmd_file<<" graphics $shell_"<<order<<" color "<<order+3<<"\n";

  // Triangles in the 0-shape
  Face_iterator fit =as_shell.finite_facets_begin(),fie=as_shell.finite_facets_end();
  for (;fit!=fie;fit++){
    if(as_shell.classify(*fit)==DTB_alpha_shape::EXTERIOR) continue;

    Point_3  p_w_0 = (*fit).first->vertex(((*fit).second+1)%4)->point().point();
    Point_3  p_w_1 = (*fit).first->vertex(((*fit).second+2)%4)->point().point();
    Point_3  p_w_2 = (*fit).first->vertex(((*fit).second+3)%4)->point().point();

    vmd_file<<"graphics $shell_"<<order<<" triangle { "<<p_w_0<<" } { "<<p_w_1<<" } {"<<p_w_2<<"}"<<"\n";
  }
}

// Note that pdb_ofname is passed by the calling application (see wsheller.cpp)
void Water_shells_selector::write_vmd_file(std::string& pdb_ofname){
  // prepare the vmd_ofname
  std::string str = pdb_ofname;
  size_t pdb_pos = pdb_ofname.find(".pdb");
  assert(pdb_pos != string::npos);//make sure suffix is pdb
  str.replace(pdb_pos,pdb_pos+4,"");
  boost::format vmd_fm("%s.vmd"); vmd_fm % str;
  std::ofstream vmd_file(vmd_fm.str().c_str(),std::ios::out);
  
  // PDB file included in the vmd file should be local
  std::string pdb_model_fname = pdb_ofname;
  if (pdb_model_fname.find( '/' ) != string::npos)
    pdb_model_fname = pdb_ofname.substr( pdb_ofname.find_last_of( '/' ) +1 );
  else pdb_model_fname = pdb_ofname;
  
  vmd_file<<"mol new "<< pdb_model_fname <<" type pdb first 0 last -1 step 1 filebonds 1 autobonds 1 waitfor all\n"
	  << "mol delrep 0 top\n"
	  << "mol rename top {All atoms in pdb}\n"
	  << "mol color Name\n"
	  << "mol selection {all}\n"
	  << "mol addrep top\n"
	  << "set all_atoms [molinfo top]\n"
	  << "set molid(" << max_SO+1<< ") $all_atoms\n\n";

  // One VMD molecule per shell: first molecule is the outer shell (largest SO)
  for (unsigned i=0;i<=max_SO;++i) create_vmd_entry_per_shell(max_SO-i,vmd_file);
  
  for (unsigned i=0;i<=max_SO;++i) write_vmd_faces_and_edges(i,vmd_file);
  for (unsigned i=0;i<=max_SO;++i) vmd_file<<"mol on $shell_"<<i<<"\n";
  vmd_file<<"mol on $all_atoms"<<"\n";
  vmd_file<<"display resetview"<<"\n";
  vmd_file.close();
}


// 
// 
void Water_shells_selector::compute_distances()
{      
  std::vector<double> distances,min_dists;

  std::list<DTB_Edge> incident_edges;
  Vertex_iterator ita= dtb_as->finite_vertices_begin(), itae=dtb_as->finite_vertices_end();
  for (;ita!=itae;ita++){
    DTB_Vertex_handle w = ita;
    if (w->info().SO != 1 ) continue;

    Point_3  p_w = w->point().point();
    
    distances.clear();  incident_edges.clear();
    dtb_as->incident_edges(w, back_inserter(incident_edges));
    std::list<DTB_Edge>::iterator ib=incident_edges.begin(),ie=incident_edges.end();
    for (;ib!=ie;ib++){
      DTB_Edge e = *ib;
     
     // grab the second vertex
      DTB_Vertex_handle  v = (e.first)->vertex(e.second);
      if (w==v)  v = (e.first)->vertex(e.third);
      if( v->info().SO!=0) continue;
      if (SO_policy_AS)
	if (dtb_as->classify(e) ==DTB_alpha_shape::EXTERIOR) continue;
      
      Point_3  p_v = v->point().point();
      double d2 = CGAL::squared_distance(p_w, p_v);
      distances.push_back(d2);
    }
    min_dists.push_back( *min_element(distances.begin(), distances.end()) );
   

  }
  double min_min_dist=*min_element(min_dists.begin(),min_dists.end());
  double max_min_dist=*max_element(min_dists.begin(),min_dists.end());
  int size = min_dists.size() ;
  double median_dist;
  if (size % 2 == 0){ 
      nth_element(min_dists.begin(),min_dists.begin()+size/2,min_dists.end());
      nth_element(min_dists.begin(),min_dists.begin()+size/2+1,min_dists.end());
      median_dist = (sqrt(min_dists[(size/2)-1])+sqrt(min_dists[size/2]))/2;}
  else{ 
      nth_element(min_dists.begin(),min_dists.begin()+(size+1)/2,min_dists.end());
      median_dist = sqrt(min_dists[(size-1)/2]);}

  std::cout << "\n+-+Geometry of the first layer\n";
  std::cout << boost::format("For W molecules of the 1st shell, let d_i be the shortest distance to a  protein atom:\n\
min median max of the d_i distances are %.2f %.2f %.2f\n") % std::sqrt(min_min_dist) % median_dist % std::sqrt( max_min_dist);
}

#endif

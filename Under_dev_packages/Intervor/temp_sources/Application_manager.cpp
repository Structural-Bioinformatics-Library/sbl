#include "Application_manager.hpp"

#define VERSION "0.1047-3.6-Ic-107"

#include <boost/program_options.hpp>
#include <boost/archive/xml_oarchive.hpp>
#include "Utils/VMD_file_writer.hpp"
namespace boost_po = boost::program_options;

void Application_manager::parse_command_line(int argc, char *argv[])
{
  try{
    boost_po::options_description desc("Allowed options");
    desc.add_options()
      //main switch
      //------------
      //-o disables

      //std AB AW-BW interface
      //----------------------
      ("help,h", "Produces this help message")
      ("filename,f", boost_po::value<std::string>(), "Input PDB file: .pdb or .ent are the allowed suffixes.")
      ("radius,r",boost_po::value<double>(&this->m_water_radius)->default_value(1.4),"Radius of water probe.")
      ("alpha,a",boost_po::value<double>(&this->m_alpha)->default_value(0.0),"Alpha shape value. (Advanced.)")
     
      //options related to values in the PDB file
      //------------------------------------------
      ("B-factor-limit,B",boost_po::value<float>(&this->m_water_Bfactorlim)->default_value(80),"Filtering on temperature factors; default max value is 80.")
      ("alternate,A",boost_po::value<char>(),"Alternate coordinates: alternative  to be used.")
      ("model,N",boost_po::value<unsigned>()->default_value(1),"Model of coordinates, as in NMR data: alternative to be used.")
      
      //specifying the partners
      //-----------------------
      ("usew,w",boost_po::value<bool>(&this->m_load_water)->default_value(true),"Loading water molecules: 1:do 0:do not.")

 
      ("xatms,X",boost_po::value<bool>(&this->m_X_status_02)->default_value(false),"Loading atoms of type X : 1:do 0:do not.")
      ("chains,C",boost_po::value<std::vector<std::string> >(),"Specifying a partner as a collection of chains: regexp  [A-Z]+")

      //dynamic setting: loading a MD trajectory
      //----------------------------------------
      ("xtc-filename,t",boost_po::value<std::string>(),"Loading an xtc file to run a sequence of interface calculations with options -s and -e.")
      ("start,s",boost_po::value<unsigned>(&this->m_md_frame_startid)->default_value(1),"With option -t: starting MD frame. Default is 1.")
      ("end,e",boost_po::value<unsigned>(&this->m_md_frame_endid)->default_value(std::numeric_limits<int>::max()),"With option -t: ending MD frame. Default is infinity.")
  
      //verbose, level of informatin dumped etc
      //---------------------------------------
      // ("chains,C",boost_po::value<std::vector<std::string> >(),"collection of letters A-Z")
      ("directory,D",boost_po::value<std::string>(),"Output directory for all outpout files.")
      ("log,L","Dump general information into the log file.")

      ("be_verbose,V","Verbose output.")
      ("verb,v",boost_po::value<unsigned>( &this->m_verbosity_level)->default_value(1),"level {verbose+file opening} for files FC: THIS DESERVES COMMENTS. see also -V")
      
      //specifying how to handle atoms with no altloc and occupancy != 1
      ("occupancy_policy,p", boost_po::value<std::string>(), "Selecting policy to select atoms with occupancy not equal to 1.\nAllowed values are:\n -p forbidden (default)\n -p all\n -p none\n -p max\n -p min\n -p \"list_of_atoms_serial_numbers\"")
      ("opt,o",boost_po::value<int>(&this->m_opt)->default_value(1),"0:pairs in contact; 1:three interfs 2:shelling order 3:parse MD")
      ; //--- wow ... semicolon for add_options()!!!


      
      //xfc-september09: disabled for now
      //================================================================================


      //bands and slabs
      //      ("kshells,k",boost_po::value<unsigned int>(&Distance_list::k)->default_value(2),"kshells; default is -1 ie none")
    
      //("expr,E"  ,boost_po::value<std::vector<std::string> >(),"Ask Frederic Cazals")      
      //("resnum,R",boost_po::value<int>(),"residue number")
    
    //xfc-october09: redundant with previous option: disable
    //("no_water,W","do not load water")
    //================================================================================

    boost_po::variables_map vm;        
    //~ boost_po::store(boost_po::parse_command_line(argc, argv, desc), vm);
    //~ boost_po::notify(vm); 
    
    
    boost_po::command_line_parser parser(argc,argv);
    parser.allow_unregistered().options(desc);
    boost_po::parsed_options parsed=parser.run();
    boost_po::store(parsed, vm);
    boost_po::notify(vm); // recognized options
    std::vector<std::string> unknown_options=boost_po::collect_unrecognized(parsed.options, boost_po::include_positional);
    if (! unknown_options.empty() ){
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
    //~ std::vector<std::string> unrecognizedOptions =
    //~ po::collect_unrecognized(parsed.options, po::include_positional); 
    
    
    if (vm.count("help")) {
      std::cout << "Given a macro-molecular complex featuring two partners and possibly\n";
      std::cout << "water molecules, an interface between these partners is defined\n";
      std::cout << "as a collection of Voronoi faces separating them; equivalently, each\n";
      std::cout << "facet identifies two interface atoms. Intervor computes such an interface, allowing to:\n";
      std::cout << "-detect interface atoms and water molecules squeezed in-between the partners;\n";
      std::cout << "-describe the interface in terms of patches, surface area, curvature, atomic composition;\n";
      std::cout << "-qualify interface atoms and Voronoi tiles as a function of their depth at the interface.\n\n";
      std::cout << "Copyright INRIA / Algorithms - Biology - Structure, 2009.\n";
      std::cout << "Version "<< VERSION <<"\n\n";
      std::cout << desc << "\n";
      exit(EXIT_SUCCESS);
    }
    if (vm.count("filename")) 
      this->m_input_filename = vm["filename"].as<std::string>(); 
    else{
      std::cerr << "Please provide an input filename: see intervor.exe --help" << std::endl;
      exit(EXIT_FAILURE);
    }
      
    if (vm.count("xtc-filename")) 
      {
	this->m_xtc_filename = vm["xtc-filename"].as<std::string>();
	this->m_opt = 3;
	if(this->m_md_frame_startid > this->m_md_frame_endid)
	  {
	    std::cerr << "Frame start id must be greater or equal to frame end id" <<std::endl;
	    exit (EXIT_FAILURE);
	  }
    }
    
    if (vm.count("directory"))
      this->m_directory = vm["directory"].as<std::string>();
    
    if (vm.count("chains"))
      this->m_partners_chains = vm["chains"].as<std::vector<std::string> >();
    
    if (this->m_partners_chains.size() != 2)
      {
	std::cerr << "Please specity two partners." <<std::endl;
	exit(EXIT_FAILURE);
      }
    
    //if (vm.count("no_water")) {load_water=0;}
    if (vm.count("log")) 
      this->m_log_file = new std::ofstream("intervor.log");
    
    //Open log files here!
    (*this->m_log_file) << "Version "<< VERSION << std::endl;
    
    (*this->m_log_file) << "Running: ";
    for(unsigned i = 0; i < argc; i++)
      (*this->m_log_file) << " " << argv[i];
    (*this->m_log_file) << std::endl << std::endl;    
    
    if (vm.count("alternate")) 
      {
	this->m_alternate_selected = vm["alternate"].as<char>();
	(*this->m_log_file) << "Keep atoms with alternate location " << this->m_alternate_selected << std::endl;
      }
    else
      (*this->m_log_file) << "Keep atoms with the default alternate location id" << std::endl;
    
    if (vm.count("model")) 
      {
	this->m_model_selected = vm["model"].as<unsigned>();
	if (this->m_model_selected < 1)
	  (*this->m_log_file) << "Warning: Model number not conform to the wwpdb remediation." 
			      << std::endl;
      }

    if (vm.count("occupancy_policy")) 
      {
	std::string str=vm["occupancy_policy"].as<std::string>();
	if      (str == "forbidden")
	  this->m_occupancy_mode =OP_FORBIDDEN;
	else if (str == "all") 
	  this->m_occupancy_mode = OP_ALL;
	else if (str == "none") 
	  this->m_occupancy_mode = OP_NONE;
	else if (str == "max") 
	  this->m_occupancy_mode = OP_MAX;
	else if (str == "min") 
	  this->m_occupancy_mode = OP_MIN;
	else{
	  this->m_occupancy_mode = OP_LIST;
	  std::cerr << str << std::endl << "Fatal error: Unrecognized occupancy policy" << std::endl;
	  exit(EXIT_FAILURE);        
	}//end if
      }//end occupancy

  }
  catch(std::exception& e) 
    {
      std::cerr << "Program options error: " << e.what() << std::endl;
      std::exit(1);
    }
}



//-------------------------------------------------------------------
//-- Functions of general interest
//-------------------------------------------------------------------

unsigned Application_manager::load_file_pdb(void)
{
  std::cout << "+++Application_manager::load_file_pdb"<< std::endl;
  AB_label_traits<>::Select_by_primitive_label::add_system_index(1, AB_label_traits<>::A_TYPE);
  AB_label_traits<>::Select_by_primitive_label::add_system_index(2, AB_label_traits<>::B_TYPE);
  Water_label_traits<>::Select_by_primitive_label::add_system_index(3, Water_label_traits<>::W_TYPE);
  ABW_line_selector sel(AB_label_traits<>::Select_by_primitive_label(this->m_partners_chains[0]),
			AB_label_traits<>::Select_by_primitive_label(this->m_partners_chains[1]),
			Water_label_traits<>::Select_by_primitive_label());
  All_atom_system_builder builder(this->m_molecular_systems,
				  ABW_line_selector::max_nb_systems());//+1 for extra atoms
 
  bool reading_ok=false;
  switch (this->m_occupancy_mode)
    {
    case OP_FORBIDDEN: 
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
						     No_occupancy_policy(),
						     this->m_alternate_selected);
      break;
    case OP_ALL:
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
							   Accept_all_occupancy_policy(),
							   this->m_alternate_selected);
      break;      
    case OP_NONE:
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
							   Accept_none_occupancy_policy(),
							   this->m_alternate_selected);
      break;
    case OP_MAX:
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
							   Max_occupancy_policy(),
							   this->m_alternate_selected);
      break;
    case OP_MIN:
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
							   Min_occupancy_policy(),
							   this->m_alternate_selected);
      break;
    case OP_LIST:
      reading_ok = ABW_line_reader(sel,builder).read(this->m_input_filename,
							   Atom_list_occupancy_policy
							   (this->m_occupancy_selection.begin(),
							    this->m_occupancy_selection.end()),
							   this->m_alternate_selected);
      break;
    }
  
  if (!reading_ok){
    std::cerr << "Problem while reading file" <<std::endl;
    exit(EXIT_FAILURE);
  }
  
  std::cout << "---Application_manager::load_file_pdb"<< std::endl;
  //todo, selector return the number of hetatm seen
  return 0;
}

void Application_manager::load_file(void)
{
  //load PDB file
  if ( this->m_input_filename.find(".pdb") != std::string::npos || 
       this->m_input_filename.find(".PDB") != std::string::npos || 
       this->m_input_filename.find(".ent") != std::string::npos || 
       this->m_input_filename.find(".ENT") != std::string::npos)
    {
    this->load_file_pdb();
  }
  else
    {
    std::cerr << "Intervor cannot read non-pdb files" << std::endl;
    exit(EXIT_FAILURE);
  }
}

void Application_manager::write_vmd_file(const Molecular_interface_explorer& MIE, 
					 const Bicolor_interface& bi, const Mediated_interface& mi, const Tricolor_interface& ti)const
{
  std::cout << "+++Application_manager::write_vmd_file"<< std::endl;

  std::ofstream out("intervor.vmd");
  Utils::VMD_file_writer writer(out);
  
  //  write the atoms with color code following the partners

  writer.add_molecule_type("Partner A", "0", false, false);
  writer.write_weighted_vertex_handles
    (ti.interface_vertices_begin(AB_label_traits<>::A_TYPE),
     ti.interface_vertices_end(AB_label_traits<>::A_TYPE));

  writer.add_molecule_type("Partner B", "1", false, false);
  writer.write_weighted_vertex_handles
    (ti.interface_vertices_begin(AB_label_traits<>::B_TYPE),
     ti.interface_vertices_end(AB_label_traits<>::B_TYPE));

  writer.add_molecule_type("Interface Water", "2", false, false);
  writer.write_weighted_vertex_handles
    (ti.interface_vertices_begin(Water_label_traits<>::W_TYPE),
     ti.interface_vertices_end(Water_label_traits<>::W_TYPE));
     
  //TODO: some Voronoi faces and / or Voronoi edges are not shown, why ?
  writer.add_molecule_type("Bicolor Interface", "7", false, false);
  writer.write_Voronoi_faces(bi.interface_edges_begin(), bi.interface_edges_end(), MIE.get_alpha_complex());
  writer.add_molecule_type("Mediated Interface", "6", false, false);
  writer.write_Voronoi_faces(mi.interface_edges_begin(), mi.interface_edges_end(), MIE.get_alpha_complex());
     
  writer.set_cylinder_radius(.1);
  writer.add_molecule_type("Bicolor Interface Border", "16", false, false);
  for(Bicolor_interface::Connected_component_iterator it = bi.connected_components_begin(); it != bi.connected_components_end(); it++)
    writer.write_Voronoi_edges((*it).border_facets_begin(), (*it).border_facets_end(), MIE.get_alpha_complex());
     
  writer.add_molecule_type("Mediated Interface Border", "16", false, false);
  for(Mediated_interface::Connected_component_iterator it = mi.connected_components_begin(); it != mi.connected_components_end(); it++)
    writer.write_Voronoi_edges((*it).border_facets_begin(), (*it).border_facets_end(), MIE.get_alpha_complex());
	
  out.close();

  std::cout << "---Application_manager::write_vmd_file"<< std::endl;
}

void Application_manager::three_interfs(void)
{    
}

void Application_manager::report_pairs_in_contact(void)
{
}


void Application_manager::compute_shelling_order(void)
{
}

//-------------------------------------------------------------------
//-- Main switch
//-------------------------------------------------------------------
void Application_manager::run_application(void)
{
  std::cout << "+++Application_manager::run_application"<< std::endl;
  this->load_file();

  std::cout << "+-+Application_manager::run_application: building the explorer"<< std::endl;
  Molecular_interface_explorer MIE(this->m_molecular_systems.begin(), 
				   this->m_molecular_systems.end(),
				   this->m_model_selected,
				   this->m_water_radius);
  std::cout << "+-+Application_manager::run_application: explorer finished"<< std::endl;


  std::cout << "+-+Application_manager::run_application: accessing interfaces"<< std::endl;
  Bicolor_interface bi = MIE.get_bicolor_interface(AB_label_traits<>::A_TYPE, AB_label_traits<>::B_TYPE);
  Mediated_interface mi = MIE.get_mediated_interface(AB_label_traits<>::A_TYPE, AB_label_traits<>::B_TYPE, Water_label_traits<>::W_TYPE);
  Tricolor_interface ti = MIE.get_tricolor_interface(AB_label_traits<>::A_TYPE, AB_label_traits<>::B_TYPE, Water_label_traits<>::W_TYPE);
  std::cout << "+-+Application_manager::run_application: interfaces accessed"<< std::endl;

  std::cout << "+-+Application_manager::run_application: write xml files"<< std::endl;
  std::ofstream out_b("intervor_bicolor.xml");
  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out_b);
  *xml << boost::serialization::make_nvp("Bicolor_interface", bi);
  delete xml;
  out_b.close();
  
  std::ofstream out_m("intervor_mediated.xml");
  xml = new boost::archive::xml_oarchive(out_m);
  *xml << boost::serialization::make_nvp("Mediated_interface", mi);
  delete xml;
  out_m.close();
  
  std::ofstream out_t("intervor_tricolor.xml");
  xml = new boost::archive::xml_oarchive(out_t);
  *xml << boost::serialization::make_nvp("Tricolor_interface", ti);
  delete xml;
  out_t.close();
  std::cout << "+-+Application_manager::run_application: xml files written"<< std::endl;
  
  this->write_vmd_file(MIE, bi, mi, ti);

  switch(this->m_opt)
    {
    case 0: this->report_pairs_in_contact(); break;
    case 1: this->three_interfs(); break;//classical stuff: paper with Janin
    case 2: this->compute_shelling_order(); break;
    }
  std::cout << "---Application_manager::run_application"<< std::endl;
}


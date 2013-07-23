#ifndef _INTERVOR_APPLICATION_MANAGER_HPP_
#define _INTERVOR_APPLICATION_MANAGER_HPP_

#ifndef _INTERVOR_INSTANTIATIONS_HPP_
#include "Instantiations.hpp"
#endif

//! \file Application_manager.hpp
//!
//! \brief Simple predicates and constructions for the CGAL triangulation.
//!
//! \details Component defining predicates and constructions on the
//! Triangulation concept from the CGAL library. Dependency level: 0

// 1.default params: we expand the atoms by a water probe and compute the
// alpha complex for alpha=0.

// call:  ./intervor.exe -f pdb/pdb1acb.pdb -r 1.4
//        ./intervor.exe -f pdb/pdb1acb.pdb

// 2.notice that this is different from
//  ./intervor.exe -f pdb/pdb1acb.pdb -r 0. -a 3
// wehere we do not expand the spheres, but seek ortho spheres of radius 3


//================================================================================
// Main class
//================================================================================

//! \addPackageComponent{Intervor}
//! \class Application_manager
class Application_manager
{

  //! \name Attributes
  //! @{

private:

  //! \brief
  std::string              m_directory;

  std::string              m_input_filename;

  std::string              m_xtc_filename;

  unsigned                 m_verbosity_level;

  std::ostream*            m_log_file;
  
  double                   m_alpha;

  double                   m_water_radius;

  double                   m_dist_threshold_4_Bfactor_filtering;

  int                      m_opt;

  char                     m_alternate_selected;

  unsigned                 m_model_selected;

  std::vector<std::string> m_partners_chains;

  //! \brief Indicate what to do with untagged elements
  bool                     m_X_status_02;

  //! \brief Indicate whether we should load the water
  bool                     m_load_water;

  //! \brief Indicate a Bfactor temp. limit
  float                    m_water_Bfactorlim;

  unsigned                 m_md_frame_startid;
    
  unsigned                 m_md_frame_endid;
  
  Molecular_system_vector  m_molecular_systems;

  Occ_pol                  m_occupancy_mode;

  Occ_selection_vector     m_occupancy_selection;

  //! @}
  //! \name Constructors
  //! @{
    
public:

  Application_manager(void)
    :m_log_file(&std::cout),
     m_verbosity_level(1),
     m_alpha(0.0),
     m_water_radius(1.4),
     m_dist_threshold_4_Bfactor_filtering(10),
     m_opt(1),
     m_alternate_selected(' '),
     m_X_status_02(false),
     m_load_water(true),
     m_water_Bfactorlim(80),
     m_md_frame_startid(1), 
     m_md_frame_endid(std::numeric_limits<unsigned>::max()), 
     m_occupancy_mode(OP_FORBIDDEN)
  {
  }

public:

  ~Application_manager(void)
  {
    if(m_log_file != &std::cout) delete m_log_file;
  }

  //! @}
  //! \name Methods
  //! @{
    
public:

  void parse_command_line(int argc, char *argv[]);
  
  unsigned load_file_pdb(void);
  
  void load_file(void);
  
  void write_vmd_file(const Molecular_interface_explorer& MIE,
		      const Bicolor_interface& bi, const Mediated_interface& mi, const Tricolor_interface& ti)const;
  
  void report_pairs_in_contact(void);
  
  void three_interfs(void);
  
  void compute_shelling_order(void);
    
  void run_application(void);  
  
};

#endif

#ifndef _SBL_IO_CHAIN_SELECTION_MOLECULAR_VIEW_HPP_
#define _SBL_IO_CHAIN_SELECTION_MOLECULAR_VIEW_HPP_

#ifndef _SBL_IO_CHAIN_SELECTION_HPP_
#include <SBL/IO/Chain_selection.hpp>
#endif

#ifndef _SBL_IO_MOLECULAR_VIEW_HPP_
#include <SBL/IO/Molecular_view.hpp>
#endif

namespace SBL
{
  namespace IO
  {
    // Forward declarations
    template <class Dummy> class T_VMD_viewer;
    template <class Dummy> class T_PyMOL_viewer;
    template <class Dummy> class T_ChimeraX_viewer;
    
    //! \brief VMD specialization for Chain_selection
    template <class Dummy>
    struct Molecular_view<T_VMD_viewer<Dummy>, Chain_selection>
    {
      inline Molecular_view(T_VMD_viewer<Dummy>& viewer, const Chain_selection& selection)
      {
        // Use VMD's native selection syntax - build complete command with newline
        std::string vmd_command = "mol modselect 0 top \"chain " + selection.get_chain_id() + "\"\n";
        viewer << vmd_command;
      }
    };
    
    //! \brief PyMOL specialization for Chain_selection  
    template <class Dummy>
    struct Molecular_view<T_PyMOL_viewer<Dummy>, Chain_selection>
    {
      inline Molecular_view(T_PyMOL_viewer<Dummy>& viewer, const Chain_selection& selection)
      {
        // Use PyMOL's native selection syntax - build complete command with newline
        std::string pymol_command = "cmd.select(\"chain_" + selection.get_chain_id() + 
                                   "\", \"chain " + selection.get_chain_id() + "\")\n";
        viewer << pymol_command;
      }
    };
    
    //! \brief ChimeraX specialization for Chain_selection: names the selection chain_<id>
    template <class Dummy>
    struct Molecular_view<T_ChimeraX_viewer<Dummy>, Chain_selection>
    {
      inline Molecular_view(T_ChimeraX_viewer<Dummy>& viewer, const Chain_selection& selection)
      {
        viewer << "_sbl_run(session, 'name chain_" << selection.get_chain_id() << " /" << selection.get_chain_id() << "', log=False)\n";
      }
    };

  } // namespace IO
} // namespace SBL

#endif
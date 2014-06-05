#ifndef _SBL_MODULES_FILE_LOADER_MODULE_HPP_
#define _SBL_MODULES_FILE_LOADER_MODULE_HPP_

/** \file File_loader_module.hpp
   \brief Application's module for loading input files.
   \author Tom Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :

   \li ESBTL
*/

#ifndef _SBL_MODULES_APPLICATION_MODULE_BASE_HPP_
#include <SBL/Modules/Application_module_base.hpp>
#endif

namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class FileLoaderModuleTraits>
    class T_File_loader_module;

    /**
       \addPackageComponent{FileLoader, T_File_loader_module,
       Application's module for loading input files.,

       Loads the data (3D balls or particles) from the input file.
  
       Loading a text file does not call for any comment. On the other
       hand, loading a PDB file is accomplished by the <a
       HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see
       also \cite lcb-estbl-10 . Note that this library allows
       defining highly parameterized PDB parsers, more or less
       stringent on the PDB format.  In particular, it is possible to
       load all the atoms into C++ container(s), with selection
       mechanisms. This step is taken care of by the class
       SBL::Models::T_PDB_file_loader.

       \tparam FileLoaderModuleTraits Traits class defining types for loading a file.
       }
    */
    template <class FileLoaderModuleTraits>
    class T_File_loader_module : public SBL::Modules::Application_module_base
    {

      //Types

    public:
  
      typedef T_File_loader_module<FileLoaderModuleTraits>              Self;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      typedef typename FileLoaderModuleTraits::File_loader                     File_loader;

      typedef typename FileLoaderModuleTraits::Input_data_builder              Input_data_builder;

      typedef typename Input_data_builder::result_type                         Input_data;

      //! \name Attributes
      //! @{

    private:

      //! The file loader it self.
      File_loader                                 m_file_loader;

      //! Input data to build from input files.
      Input_data                                  m_input_data;

      //! @}
      //! \name Constructors
      //! @{
    
    public:

      //! Default Constructor
      inline T_File_loader_module(void);

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the file loader.
      inline const File_loader& get_file_loader(void)const;

      //! Access to the file loader.
      inline File_loader& get_file_loader(void);

      //! Const access to the input data.
      inline const Input_data& get_input_data(void)const;

      //! Access to the input data.
      inline Input_data& get_input_data(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Const access to the options' description of the module.
      inline const boost::program_options::options_description* get_options(void)const;

      //! Access to the options' description of the module.
      inline boost::program_options::options_description* get_options(void);

      inline std::string get_output_prefix(void)const;

      //! Check that the input options' values are coherent.
      inline bool check_options(std::string& message)const;

      //! Report high-level statistics on the module.
      inline void statistics(std::ostream& out);

      //! Load the files and construct the input data.
      inline void run(void);

      // //! Load the files and construct the input data.
      // template <class InputIterator>
      // inline void run(InputIterator begin, InputIterator end);

      //! @}
      
    };//end class T_File_loader_module

    //Implementation

    template <class FileLoaderModuleTraits>
    T_File_loader_module<FileLoaderModuleTraits>::
    T_File_loader_module(void)
      : m_file_loader()
    {

    }

    template <class FileLoaderModuleTraits>
    const typename T_File_loader_module<FileLoaderModuleTraits>::File_loader&
    T_File_loader_module<FileLoaderModuleTraits>::
    get_file_loader(void)const
    {
      return this->m_file_loader;
    }

    template <class FileLoaderModuleTraits>
    typename T_File_loader_module<FileLoaderModuleTraits>::File_loader&
    T_File_loader_module<FileLoaderModuleTraits>::
    get_file_loader(void)
    {
      return this->m_file_loader;
    }

    template <class FileLoaderModuleTraits>
    const typename T_File_loader_module<FileLoaderModuleTraits>::Input_data&
    T_File_loader_module<FileLoaderModuleTraits>::
    get_input_data(void)const
    {
      return this->m_input_data;
    }

    template <class FileLoaderModuleTraits>
    typename T_File_loader_module<FileLoaderModuleTraits>::Input_data&
    T_File_loader_module<FileLoaderModuleTraits>::
    get_input_data(void)
    {
      return this->m_input_data;
    }

    template <class FileLoaderModuleTraits>
    const boost::program_options::options_description*
    T_File_loader_module<FileLoaderModuleTraits>::
    get_options(void)const
    {
      return &this->m_file_loader.get_options_description();
    }

    template <class FileLoaderModuleTraits>
    boost::program_options::options_description*
    T_File_loader_module<FileLoaderModuleTraits>::
    get_options(void)
    {
      return &this->m_file_loader.get_options_description();
    }

    template <class FileLoaderModuleTraits>
    std::string
    T_File_loader_module<FileLoaderModuleTraits>::
    get_output_prefix(void)const
    {
      return this->m_file_loader.get_output_prefix();
    }

    template <class FileLoaderModuleTraits>
    bool
    T_File_loader_module<FileLoaderModuleTraits>::
    check_options(std::string& message)const
    {
      return this->m_file_loader.is_valid_options(message);
    }

    template <class FileLoaderModuleTraits>
    void
    T_File_loader_module<FileLoaderModuleTraits>::
    statistics(std::ostream& out)
    {
      out << "Statistics on the loaded file(s)..." << std::endl;
      this->m_file_loader.statistics(out);
    }

    template <class FileLoaderModuleTraits>
    void
    T_File_loader_module<FileLoaderModuleTraits>::
    run(void)
    {
      this->m_file_loader.build();
      Input_data_builder()(this->m_file_loader, this->m_input_data);
    }

    // template <class FileLoaderModuleTraits>
    // template <class InputIterator>
    // void
    // T_File_loader_module<FileLoaderModuleTraits>::
    // run(InputIterator begin, InputIterator end)
    // {
    //   this->m_file_loader.build(begin, end);
    //   Input_data_builder()(this->m_file_loader, this->m_input_data);
    // }

  }//end namespace Modules

}//end namespace SBL

#endif

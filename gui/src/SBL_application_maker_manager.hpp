#ifndef _SBL_APPLICATION_MAKER_MANAGER_HPP_
#define _SBL_APPLICATION_MAKER_MANAGER_HPP_

#include <QWidget>
#include <QString>
#include <QTextEdit>
#include <fstream>
#include <iostream>
#include <sstream>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>

class SBL_application_maker_manager : public QWidget
{
  Q_OBJECT


  //Attribute

private:

  std::string m_current_file_name;

  QTextEdit*  m_module_editor;

  //Constructor / Destructor

public:

  inline SBL_application_maker_manager(QWidget* parent)
    : QWidget(parent),
      m_module_editor(NULL)
  {
  }

public:

  inline void set_module_editor(QTextEdit* editor)
  {
    this->m_module_editor = editor;
  }
  

signals:

  void module_created(const QString& module_content);
  void loader_created(const QString& loader_content);
  void module_loader_loaded(const QString& loader_content);

public slots:

  void create_new_module(const QString& module_file_name)
  {
    boost::filesystem::path p(module_file_name.toStdString());
    if(boost::filesystem::exists(p))
      {
	std::cerr << "File exists !" << std::endl;
	return;
      }
    
    std::ofstream out_creation(module_file_name.toStdString().c_str());
    out_creation.close();
    assert(boost::filesystem::exists(p) && boost::filesystem::is_regular_file(p));

    this->m_current_file_name =  p.string();

    std::string module_name = p.stem().string();

    std::ostringstream module_content_oss;  
    module_content_oss << "#ifndef _SBL_MODULES_" << boost::to_upper_copy(module_name) << "_HPP_" << std::endl;
    module_content_oss << "#define _SBL_MODULES_" << boost::to_upper_copy(module_name) << "_HPP_" << std::endl;

    module_content_oss << std::endl;

    module_content_oss << "template <class ModuleTraits>" << std::endl;
    module_content_oss << "class T_" << module_name << " : public SBL::Modules::Module_base" << std::endl;
    module_content_oss << "{" << std::endl;

    module_content_oss << std::endl;

    module_content_oss << "  //Types" << std::endl << std::endl;
    module_content_oss << "public:" << std::endl << std::endl;
    module_content_oss << "  typedef T_" << module_name << "<ModuleTraits>  Self;" << std::endl << std::endl;
    module_content_oss << "  typedef SBL::Modules::Module_base Base;" << std::endl << std::endl;

    module_content_oss << "  //Attributes" << std::endl << std::endl;
    module_content_oss << "private:" << std::endl << std::endl;

    module_content_oss << "  //Constructors" << std::endl << std::endl;
    module_content_oss << "public:" << std::endl << std::endl;
    module_content_oss << "  inline T_" << module_name << "(void)" << std::endl;
    module_content_oss << "  : Base()" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  inline T_" << module_name << "(const Self& other)" << std::endl;
    module_content_oss << "  : Base()" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;

    module_content_oss << "  //Mandatory Requirements" << std::endl << std::endl;
    module_content_oss << "public:" << std::endl << std::endl;
    module_content_oss << "  inline void run(bool verbose, std::ostream& out)" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  inline bool is_runnable(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  inline void statistics(std::ostream& out)" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  inline Self* clone(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return new Self(*this);" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  inline std::string get_name(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return \"SBL::Modules::T_" << module_name << "\";" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;

    module_content_oss << "  //Optional Requirements" << std::endl << std::endl;
    module_content_oss << "public:" << std::endl << std::endl;
    module_content_oss << "  virtual inline const boost::program_options::options_description* get_options(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return Base::get_options();" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  virtual inline boost::program_options::options_description* get_options(void)" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return Base::get_options();" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  virtual inline bool check_options(std::string& message)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return Base::check_options(message);" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  virtual inline std::string get_output_prefix(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return Base::get_output_prefix();" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  virtual inline void report(const std::string& prefix)" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    report(prefix);" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;
    module_content_oss << "  virtual inline bool is_logical_module(void)const" << std::endl;
    module_content_oss << "  {" << std::endl;
    module_content_oss << "    return Base::is_logical_module();" << std::endl;
    module_content_oss << "  }" << std::endl << std::endl;

    module_content_oss << "}//end class T_" << module_name << std::endl << std::endl;
    module_content_oss << "#endif" << std::endl;

    std::ofstream out(module_file_name.toStdString().c_str());
    out << module_content_oss.str();
    out.close();
    

    emit(module_created(QString(module_content_oss.str().c_str())));
  }

  void create_new_loader(const QString& loader_file_name)
  {
    boost::filesystem::path p(loader_file_name.toStdString());
    if(boost::filesystem::exists(p))
      {
	std::cerr << "File exists !" << std::endl;
	return;
      }
    
    std::ofstream out_creation(loader_file_name.toStdString().c_str());
    out_creation.close();
    assert(boost::filesystem::exists(p) && boost::filesystem::is_regular_file(p));

    this->m_current_file_name =  p.string();
    
    std::string loader_name = p.stem().string();

    std::ostringstream loader_content_oss;  
    loader_content_oss << "#ifndef _SBL_MODULES_" << boost::to_upper_copy(loader_name) << "_HPP_" << std::endl;
    loader_content_oss << "#define _SBL_MODULES_" << boost::to_upper_copy(loader_name) << "_HPP_" << std::endl;

    loader_content_oss << std::endl;

    loader_content_oss << "template <class ModuleTraits>" << std::endl;
    loader_content_oss << "class T_" << loader_name << " : public SBL::Modules::Loader_base" << std::endl;
    loader_content_oss << "{" << std::endl;

    loader_content_oss << std::endl;

    loader_content_oss << "  //Types" << std::endl << std::endl;
    loader_content_oss << "public:" << std::endl << std::endl;
    loader_content_oss << "  typedef T_" << loader_name << "<ModuleTraits>  Self;" << std::endl << std::endl;
    loader_content_oss << "  typedef SBL::Modules::Loader_base Base;" << std::endl << std::endl;

    loader_content_oss << "  //Attributes" << std::endl << std::endl;
    loader_content_oss << "private:" << std::endl << std::endl;

    loader_content_oss << "  //Constructors" << std::endl << std::endl;
    loader_content_oss << "public:" << std::endl << std::endl;
    loader_content_oss << "  inline T_" << loader_name << "(void)" << std::endl;
    loader_content_oss << "  : Base(\"" << loader_name << "\")" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;
    loader_content_oss << "  inline ~T_" << loader_name << "(void)" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;

    loader_content_oss << "  //Mandatory Requirements" << std::endl << std::endl;
    loader_content_oss << "public:" << std::endl << std::endl;
    loader_content_oss << "  inline void load(bool verbose, std::ostream& out)" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;
    loader_content_oss << "  inline bool check_options(std::string& message)const" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "    return Base::check_options(message);" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;
    loader_content_oss << "  inline std::string get_output_prefix(void)const" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "    return Base::get_output_prefix();" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;
    loader_content_oss << "  inline std::string get_name(void)const" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "    return \"SBL::Modules::T_" << loader_name << "\";" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;

    loader_content_oss << "  //Optional Requirements" << std::endl << std::endl;
    loader_content_oss << "public:" << std::endl << std::endl;
    loader_content_oss << "  virtual inline const boost::program_options::options_description* get_options(void)const" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "    return Base::get_options();" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;
    loader_content_oss << "  virtual inline boost::program_options::options_description* get_options(void)" << std::endl;
    loader_content_oss << "  {" << std::endl;
    loader_content_oss << "    return Base::get_options();" << std::endl;
    loader_content_oss << "  }" << std::endl << std::endl;

    loader_content_oss << "}//end class T_" << loader_name << std::endl << std::endl;
    loader_content_oss << "#endif" << std::endl;

    std::ofstream out(loader_file_name.toStdString().c_str());
    out << loader_content_oss.str();
    out.close();
    

    emit(loader_created(QString(loader_content_oss.str().c_str())));
  }


  void save_current_file(void)
  {
    std::ofstream out(this->m_current_file_name.c_str());
    out << this->m_module_editor->toPlainText().toStdString();
    out.close();
    
  }

  void load_module_loader(const QString& file_name)
  {
    boost::filesystem::path p(file_name.toStdString());
    if(!boost::filesystem::exists(p))
      {
	std::cerr << "File does not exist !" << std::endl;
	return;
      }
    
    this->m_current_file_name =  p.string();

    std::ostringstream content_oss;
    std::ifstream in(this->m_current_file_name.c_str());
    std::copy(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), std::ostreambuf_iterator<char>(content_oss));
    in.close();
    emit(module_loader_loaded(QString(content_oss.str().c_str())));
  }

};//end SBL_Application_maker_manager

#endif

#ifndef _WORKFLOW_BUILDER_MODULES_MANAGER_HPP_
#define _WORKFLOW_BUILDER_MODULES_MANAGER_HPP_

#include <QWidget>
#include <QDockWidget>

#include <QString>
#include <QTextEdit>
#include <QGroupBox>
#include <fstream>
#include <iostream>
#include <sstream>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>

class Workflow_builder_modules_manager : public QDockWidget
{
  Q_OBJECT

  //Types

public:

  struct Module_content
  {
    std::string                         name;
    boost::filesystem::path             path;
    std::list<std::string>              includes;
    std::list<std::string>              traits_types;
    std::map<std::string, std::string>  input_name_to_type;
    std::map<std::string, std::string>  input_name_to_default;
    std::map<std::string, std::string>  output_name_to_type;
    std::map<std::string, std::string>  output_name_to_default;
    std::map<std::string, std::string>  parameters_name_to_type;
    std::map<std::string, std::string>  parameters_name_to_option;
    std::map<std::string, std::string>  parameters_name_to_help;
    std::string                         run_content;
    std::string                         is_runnable_content;
    std::string                         statistics_content;
    std::string                         check_options_content;
    std::string                         get_output_prefix_content;
    std::string                         report_content;
  };

  //Attribute

private:

  std::string                           m_current_module_name;
  std::map<std::string, Module_content> m_name_to_content;

  //Constructor / Destructor

public:

  inline Workflow_builder_modules_manager(QWidget* parent)
    : QDockWidget(parent)
  {
  }
  

signals:

  void name_updated(const QString&);
  void run_content_updated(const QString&);
  void is_runnable_content_updated(const QString&);
  void statistics_content_updated(const QString&);
  void check_options_content_updated(const QString&);
  void get_output_prefix_content_updated(const QString&);
  void report_content_updated(const QString&);

public slots:

  // void add_module_to_list(const QString& file_name)
  // {
  //   boost::filesystem::path p(file_name.toStdString());
  //   if(!boost::filesystem::exists(p) || !boost::filesystem::is_regular_file(p))
  //     {
  // 	std::cerr << "Workflow file does not exist !" << std::endl;
  // 	return;
  //     }
  //   QPushButtonModule* module_button = new QPushButtonModule(this->m_module_files.size(), p.stem().string().c_str());
  //   this->m_modules_list->addWidget(module_button);
  //   QObject::connect(module_button, SIGNAL(clicked(unsigned)), this, SLOT(module_pushed(unsigned)));

  //   this->m_module_files.push_back(file_name.toStdString());
  //   this->m_module_buttons.push_back(module_button);
  // }

  // void module_pushed(unsigned i)
  // {
  //   this->m_graphics_view->setScene(new QGraphicsScene());
  //   this->m_graphics_view->scene()->addEllipse(10, 10, 100, 50)->setFlag(QGraphicsItem::ItemIsMovable, true);
  // }

  void create_new_module(const QString& file_name)
  {
    //Check that the file does not exist
    boost::filesystem::path p(file_name.toStdString());
    if(boost::filesystem::exists(p))
      {
	std::cerr << "File exists !" << std::endl;
	return;
      }
    
    //Create default content
    this->m_name_to_content.insert(std::make_pair(p.stem().string(), Module_content()));
    Module_content& content = this->m_name_to_content.find(p.stem().string())->second;

    content.name = p.stem().string();
    content.path = p;
    content.run_content               = "Base::run(verbose, out);";
    content.is_runnable_content       = "return Base::is_runnable();";
    content.statistics_content        = "Base::statistics(out);";
    content.check_options_content     = "return Base::check_options(message);";
    content.get_output_prefix_content = "return Base::get_output_prefix();";
    content.report_content            = "Base::report(prefix);";


    //Set current module
    this->m_current_module_name = content.name;

    //create the file
    this->save_module();

    //emit the updates
    emit(name_updated(content.name.c_str()));
    emit(run_content_updated(content.run_content.c_str()));
    emit(is_runnable_content_updated(content.is_runnable_content.c_str()));
    emit(statistics_content_updated(content.statistics_content.c_str()));
    emit(check_options_content_updated(content.check_options_content.c_str()));
    emit(get_output_prefix_content_updated(content.get_output_prefix_content.c_str()));
    emit(report_content_updated(content.report_content.c_str()));

  }

  void save_module(void)
  {
    if(this->m_name_to_content.find(this->m_current_module_name) == this->m_name_to_content.end());

    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;
    std::ofstream out(content.path.string().c_str());
    
    //header
    out << "#ifndef _SBL_MODULES_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    out << "#define _SBL_MODULES_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    
    //includes
    out << std::endl;
    out << "#include <SBL/Modules/Module_base.hpp>" << std::endl;
    for(std::list<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      out << "#include <" << *it << ">" << std::endl;
    
    //namespaces
    out << std::endl;
    out << "namespace SBL" << std::endl;
    out << "{" << std::endl;
    out << "  namespace Modules" << std::endl;
    out << "  {" << std::endl;

    //class declaration
    out << std::endl;
    out << "    template <class ModuleTraits>" << std::endl;
    out << "    class T_" << content.name << " : public SBL::Modules::Module_base" << std::endl;
    out << "    {" << std::endl;

    //types declaration
    out << std::endl;
    out << "      //Types" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;
    out << "      typedef T_" << content.name << "<ModuleTraits>  Self;" << std::endl << std::endl;
    out << "      typedef SBL::Modules::Module_base Base;" << std::endl << std::endl;
    for(std::list<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      out << "      typedef typename ModuleTraits::" << *it << "  " << *it << std::endl << std::endl;

    //input
    out << "      //Input" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.input_name_to_type.begin(); it != content.input_name_to_type.end(); it++)
      {
	out << "    private:" << std::endl << std::endl;
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
	out << "    public:" << std::endl << std::endl;
	out << "inline " << (*it).second << "& get_" << (*it).first << "(void) {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
      }

    //output
    out << "      //Output" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_type.begin(); it != content.output_name_to_type.end(); it++)
      {
	out << "    private:" << std::endl << std::endl;
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
	out << "    public:" << std::endl << std::endl;
	out << "inline " << (*it).second << "& get_" << (*it).first << "(void) {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
	out << "inline const " << (*it).second << "& get_" << (*it).first << "(void)const {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
      }

    //parameters
    out << "      //Parameters" << std::endl << std::endl;
    out << "    private:" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      {
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
      }

    //constructors
    out << "      //Constructors" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;
    out << "      inline T_" << content.name << "(void)" << std::endl;
    out << "      : Base()" << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.input_name_to_default.begin(); it != content.input_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_default.begin(); it != content.output_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    out << "      {" << std::endl;
    if(!content.parameters_name_to_type.empty())
      {
	out << "        this->get_options()->add_options()";
	for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
	  out << std::endl << "          (\"" << content.parameters_name_to_option[(*it).first] << "\", boost::program_options::value<" << (*it).second << ">(&this->m_" << (*it).first << "), \"" << content.parameters_name_to_help[(*it).first] << "\")";
	out << ";" << std::endl;
      }
    out << "      }" << std::endl << std::endl;
    out << "      inline T_" << content.name << "(const Self& other)" << std::endl;
    out << "      : Base()" << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.input_name_to_default.begin(); it != content.input_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_default.begin(); it != content.output_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      out << ",\n        m_" << (*it).first << "(other.m_" <<(*it).first << ")";
    out << "      {" << std::endl;
    out << "      }" << std::endl << std::endl;

    //mandatory requirements
    out << "      //Mandatory Requirements" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;

    out << "      inline void run(bool verbose, std::ostream& out)" << std::endl;
    out << "      {" << std::endl;
    out << content.run_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      inline bool is_runnable(void)const" << std::endl;
    out << "      {" << std::endl;
    out << content.is_runnable_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      inline void statistics(std::ostream& out)" << std::endl;
    out << "      {" << std::endl;
    out << content.statistics_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      inline Self* clone(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return new Self(*this);" << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      inline std::string get_name(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return \"SBL::Modules::T_" << content.name << "\";" << std::endl;
    out << "      }" << std::endl << std::endl;

    //optional requirements
    out << "      //Optional Requirements" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;

    out << "      virtual inline const boost::program_options::options_description* get_options(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      virtual inline boost::program_options::options_description* get_options(void)" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      virtual inline bool check_options(std::string& message)const" << std::endl;
    out << "      {" << std::endl;
    out << content.check_options_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      virtual inline std::string get_output_prefix(void)const" << std::endl;
    out << "      {" << std::endl;
    out << content.get_output_prefix_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      virtual inline void report(const std::string& prefix)" << std::endl;
    out << "      {" << std::endl;
    out << content.report_content << std::endl;
    out << "      }" << std::endl << std::endl;

    out << "      virtual inline bool is_logical_module(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::is_logical_module();" << std::endl;
    out << "      }" << std::endl << std::endl;

      
    //end
    out << "    };//end class T_" << content.name << std::endl;
    out << "  }//end namespace Modules" << std::endl;
    out << " }//end namespace SBL" << std::endl << std::endl;
    out << "#endif" << std::endl;


    out.close();
  }

  // void create_new_module(const QString& file_name)
  // {
  //   boost::filesystem::path p(file_name.toStdString());
  //   if(boost::filesystem::exists(p))
  //     {
  // 	std::cerr << "File exists !" << std::endl;
  // 	return;
  //     }
    
  //   std::ofstream out_creation(file_name.toStdString().c_str());
  //   out_creation.close();
  //   assert(boost::filesystem::exists(p) && boost::filesystem::is_regular_file(p));

  //   this->m_current_file_name =  p.string();

  //   std::string module_name = p.stem().string();

  //   std::ostringstream module_content_oss;  
  //   module_content_oss << "#ifndef _SBL_MODULES_" << boost::to_upper_copy(module_name) << "_HPP_" << std::endl;
  //   module_content_oss << "#define _SBL_MODULES_" << boost::to_upper_copy(module_name) << "_HPP_" << std::endl;

  //   module_content_oss << std::endl;

  //   module_content_oss << "template <class ModuleTraits>" << std::endl;
  //   module_content_oss << "class T_" << module_name << " : public SBL::Modules::Module_base" << std::endl;
  //   module_content_oss << "{" << std::endl;

  //   module_content_oss << std::endl;

  //   module_content_oss << "  //Types" << std::endl << std::endl;
  //   module_content_oss << "public:" << std::endl << std::endl;
  //   module_content_oss << "  typedef T_" << module_name << "<ModuleTraits>  Self;" << std::endl << std::endl;
  //   module_content_oss << "  typedef SBL::Modules::Module_base Base;" << std::endl << std::endl;

  //   module_content_oss << "  //Attributes" << std::endl << std::endl;
  //   module_content_oss << "private:" << std::endl << std::endl;

  //   module_content_oss << "  //Constructors" << std::endl << std::endl;
  //   module_content_oss << "public:" << std::endl << std::endl;
  //   module_content_oss << "  inline T_" << module_name << "(void)" << std::endl;
  //   module_content_oss << "  : Base()" << std::endl;
  //   module_content_oss << "  {" << std::endl;
  //   module_content_oss << "  }" << std::endl << std::endl;
  //   module_content_oss << "  inline T_" << module_name << "(const Self& other)" << std::endl;
  //   module_content_oss << "  : Base()" << std::endl;
  //   module_content_oss << "  {" << std::endl;
  //   module_content_oss << "  }" << std::endl << std::endl;


  //   module_content_oss << "};//end class T_" << module_name << std::endl << std::endl;
  //   module_content_oss << "#endif" << std::endl;

  //   std::ofstream out(file_name.toStdString().c_str());
  //   out << module_content_oss.str();
  //   out.close();
    

  //   this->add_module_to_list(file_name);
  //   emit(module_created(QString(module_content_oss.str().c_str())));
  // }

  // void save_current_file(void)
  // {
  //   std::ofstream out(this->m_current_file_name.c_str());
  //   out << this->m_module_editor->toPlainText().toStdString();
  //   out.close();
    
  // }

  // void module_loader(const QString& file_name)
  // {
  //   boost::filesystem::path p(file_name.toStdString());
  //   if(!boost::filesystem::exists(p))
  //     {
  // 	std::cerr << "File does not exist !" << std::endl;
  // 	return;
  //     }
    
  //   this->m_current_file_name =  p.string();

  //   std::ostringstream content_oss;
  //   std::ifstream in(this->m_current_file_name.c_str());
  //   std::copy(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), std::ostreambuf_iterator<char>(content_oss));
  //   in.close();

  //   this->add_module_to_list(file_name);
  //   emit(module_loader_loaded(QString(content_oss.str().c_str())));
  // }

};//end Workflow_builder_modules_manager

#endif

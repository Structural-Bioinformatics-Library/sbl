#ifndef _SBL_APPLICATION_MAKER_MANAGER_HPP_
#define _SBL_APPLICATION_MAKER_MANAGER_HPP_

#include <QWidget>
#include <QString>
#include <QTextEdit>
#include <QGroupBox>
#include <QGraphicsEllipseItem>
#include "QPushButtonModule.hpp"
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

  std::string m_current_module_file_name;

  std::string m_current_workflow_file_name;

  std::string m_current_traits_file_name;

  QTextEdit*  m_workflow_editor;

  QTextEdit*  m_traits_editor;

  QTextEdit*  m_module_editor;

  std::vector<std::string> m_module_files;

  std::vector<QPushButtonModule*> m_module_buttons;

  QVBoxLayout*  m_modules_list;

  QGraphicsView*  m_graphics_view;

  //Constructor / Destructor

public:

  inline SBL_application_maker_manager(QWidget* parent)
    : QWidget(parent),
      m_workflow_editor(NULL),
      m_traits_editor(NULL),
      m_module_editor(NULL),
      m_modules_list(NULL),
      m_graphics_view(NULL)
  {
  }

public:

  inline void set_workflow_editor(QTextEdit* editor)
  {
    this->m_workflow_editor = editor;
  }

  inline void set_traits_editor(QTextEdit* editor)
  {
    this->m_traits_editor = editor;
  }

  inline void set_module_editor(QTextEdit* editor)
  {
    this->m_module_editor = editor;
  }

  inline void set_modules_list(QVBoxLayout* modules_list)
  {
    this->m_modules_list = modules_list;
  }

  inline void set_graphics_view(QGraphicsView* graphics_view)
  {
    this->m_graphics_view = graphics_view;
  }
  

signals:

  void workflow_created(const QString& workflow_content);
  void traits_created(const QString& traits_content);
  void module_created(const QString& module_content);
  void loader_created(const QString& loader_content);
  void workflow_loaded(const QString& workflow_content);
  void traits_loaded(const QString& traits_content);
  void module_loader_loaded(const QString& loader_content);

public slots:

  void add_module_to_list(const QString& file_name)
  {
    boost::filesystem::path p(file_name.toStdString());
    if(!boost::filesystem::exists(p) || !boost::filesystem::is_regular_file(p))
      {
	std::cerr << "Workflow file does not exist !" << std::endl;
	return;
      }
    QPushButtonModule* module_button = new QPushButtonModule(this->m_module_files.size(), p.stem().string().c_str());
    this->m_modules_list->addWidget(module_button);
    QObject::connect(module_button, SIGNAL(clicked(unsigned)), this, SLOT(module_pushed(unsigned)));

    this->m_module_files.push_back(file_name.toStdString());
    this->m_module_buttons.push_back(module_button);
  }

  void module_pushed(unsigned i)
  {
    this->m_graphics_view->setScene(new QGraphicsScene());
    this->m_graphics_view->scene()->addEllipse(10, 10, 100, 50)->setFlag(QGraphicsItem::ItemIsMovable, true);
  }

  void create_new_application(const QString& application_file_prefix)
  {
    boost::filesystem::path pw(application_file_prefix.toStdString() + "_workflow.hpp");
    if(boost::filesystem::exists(pw))
      {
	std::cerr << "Workflow file exists !" << std::endl;
	return;
      }
    boost::filesystem::path pt(application_file_prefix.toStdString() + "_traits.hpp");
    if(boost::filesystem::exists(pt))
      {
	std::cerr << "Traits file exists !" << std::endl;
	return;
      }
    
    std::ofstream out_creation_w((application_file_prefix.toStdString() + "_workflow.hpp").c_str());
    out_creation_w.close();
    assert(boost::filesystem::exists(pw) && boost::filesystem::is_regular_file(pw));
    std::ofstream out_creation_t((application_file_prefix.toStdString() + "_traits.hpp").c_str());
    out_creation_t.close();
    assert(boost::filesystem::exists(pt) && boost::filesystem::is_regular_file(pt));

    this->m_current_workflow_file_name =  pw.string();
    this->m_current_traits_file_name =  pt.string();

    std::ostringstream workflow_content_oss;  
    workflow_content_oss << "#ifndef _" << boost::to_upper_copy(pw.stem().string()) << "_HPP_" << std::endl;
    workflow_content_oss << "#define _" << boost::to_upper_copy(pw.stem().string()) << "_HPP_" << std::endl;

    workflow_content_oss << std::endl;

    workflow_content_oss << "template <class WorkflowTraits>" << std::endl;
    workflow_content_oss << "class T_" << pw.stem().string() << std::endl;
    workflow_content_oss << "{" << std::endl;

    workflow_content_oss << std::endl;

    workflow_content_oss << "  //Types" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;
    workflow_content_oss << "  typedef T_" << pw.stem().string() << "<WorkflowTraits>  Self;" << std::endl << std::endl;

    workflow_content_oss << "  //Modules / Loaders Types" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;

    workflow_content_oss << "  //Other Types" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;
    workflow_content_oss << "  typedef SBL::Workflows::Module_based_workflow Workflow;" << std::endl << std::endl;

    workflow_content_oss << "  //Attributes" << std::endl << std::endl;
    workflow_content_oss << "private:" << std::endl << std::endl;
    workflow_content_oss << "Workflow m_workflow;" << std::endl << std::endl;

    workflow_content_oss << "  //Constructors" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;
    workflow_content_oss << "  inline T_" << pw.stem().string() << "(const std::string& application_name, const std::string& specific_help)" << std::endl;
    workflow_content_oss << "  : m_workflow(application_name)" << std::endl;
    workflow_content_oss << "  {" << std::endl;
    workflow_content_oss << "    this->m_workflow.add_helper(specific_help);" << std::endl;
    workflow_content_oss << "    this->initialize();" << std::endl;
    workflow_content_oss << "  }" << std::endl << std::endl;

    workflow_content_oss << "  //Joints" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;

    workflow_content_oss << "  //Init" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;
    workflow_content_oss << "  inline void initialize(void)" << std::endl;
    workflow_content_oss << "  {" << std::endl;
    workflow_content_oss << "  }" << std::endl << std::endl;

    workflow_content_oss << "  //Start" << std::endl << std::endl;
    workflow_content_oss << "public:" << std::endl << std::endl;
    workflow_content_oss << "  inline void start(int argc, char *argv[])" << std::endl;
    workflow_content_oss << "  {" << std::endl;
    workflow_content_oss << "    this->m_workflow.parse_command_line(argc, argv);" << std::endl;
    workflow_content_oss << "    this->m_workflow.start();" << std::endl;
    workflow_content_oss << "  }" << std::endl << std::endl;

    workflow_content_oss << "};//end class T_" << pw.stem().string() << std::endl << std::endl;
    workflow_content_oss << "#endif" << std::endl;
    
    std::ofstream out_w(pw.string().c_str());
    out_w << workflow_content_oss.str();
    out_w.close();

    std::ostringstream traits_content_oss;  
    traits_content_oss << "#ifndef _" << boost::to_upper_copy(pt.stem().string()) << "_HPP_" << std::endl;
    traits_content_oss << "#define _" << boost::to_upper_copy(pt.stem().string()) << "_HPP_" << std::endl;

    traits_content_oss << std::endl;

    traits_content_oss << "template <class Dummy = void>" << std::endl;
    traits_content_oss << "class T_" << pt.stem().string() << std::endl;
    traits_content_oss << "{" << std::endl;

    traits_content_oss << std::endl;

    traits_content_oss << "public:" << std::endl << std::endl;
    traits_content_oss << "  typedef T_" << pt.stem().string() << "<Dummy>  Self;" << std::endl << std::endl;

    traits_content_oss << "};//end class T_" << pt.stem().string() << std::endl << std::endl;
    traits_content_oss << "#endif" << std::endl;
    
    std::ofstream out_t(pt.string().c_str());
    out_t << traits_content_oss.str();
    out_t.close();
    

    emit(workflow_created(QString(workflow_content_oss.str().c_str())));
    emit(traits_created(QString(traits_content_oss.str().c_str())));
  }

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

    this->m_current_module_file_name =  p.string();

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

    module_content_oss << "};//end class T_" << module_name << std::endl << std::endl;
    module_content_oss << "#endif" << std::endl;

    std::ofstream out(module_file_name.toStdString().c_str());
    out << module_content_oss.str();
    out.close();
    

    this->add_module_to_list(module_file_name);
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

    this->m_current_module_file_name =  p.string();
    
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

    loader_content_oss << "};//end class T_" << loader_name << std::endl << std::endl;
    loader_content_oss << "#endif" << std::endl;

    std::ofstream out(loader_file_name.toStdString().c_str());
    out << loader_content_oss.str();
    out.close();
    

    this->add_module_to_list(loader_file_name);
    emit(loader_created(QString(loader_content_oss.str().c_str())));
  }


  void save_current_application(void)
  {
    std::ofstream out_w(this->m_current_workflow_file_name.c_str());
    out_w << this->m_workflow_editor->toPlainText().toStdString();
    out_w.close();

    std::ofstream out_t(this->m_current_traits_file_name.c_str());
    out_t << this->m_traits_editor->toPlainText().toStdString();
    out_t.close();
  }


  void build_current_application(void)
  {
    //to be done
  }

  void save_current_file(void)
  {
    std::ofstream out(this->m_current_module_file_name.c_str());
    out << this->m_module_editor->toPlainText().toStdString();
    out.close();
    
  }

  void load_application(const QString& application_prefix)
  {
    boost::filesystem::path pw(application_prefix.toStdString() + "_workflow.hpp");
    if(!boost::filesystem::exists(pw))
      {
	std::cerr << "Workflow file does not exist !" << std::endl;
	return;
      }

    boost::filesystem::path pt(application_prefix.toStdString() + "_traits.hpp");
    if(!boost::filesystem::exists(pt))
      {
	std::cerr << "Traits file does not exist !" << std::endl;
	return;
      }
    
    this->m_current_workflow_file_name =  pw.string();

    std::ostringstream content_oss_w;
    std::ifstream in_w(this->m_current_workflow_file_name.c_str());
    std::copy(std::istreambuf_iterator<char>(in_w), std::istreambuf_iterator<char>(), std::ostreambuf_iterator<char>(content_oss_w));
    in_w.close();
    emit(workflow_loaded(QString(content_oss_w.str().c_str())));
    
    this->m_current_traits_file_name =  pt.string();

    std::ostringstream content_oss_t;
    std::ifstream in_t(this->m_current_traits_file_name.c_str());
    std::copy(std::istreambuf_iterator<char>(in_t), std::istreambuf_iterator<char>(), std::ostreambuf_iterator<char>(content_oss_t));
    in_t.close();
    emit(traits_loaded(QString(content_oss_t.str().c_str())));
  }

  void load_module_loader(const QString& file_name)
  {
    boost::filesystem::path p(file_name.toStdString());
    if(!boost::filesystem::exists(p))
      {
	std::cerr << "File does not exist !" << std::endl;
	return;
      }
    
    this->m_current_module_file_name =  p.string();

    std::ostringstream content_oss;
    std::ifstream in(this->m_current_module_file_name.c_str());
    std::copy(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>(), std::ostreambuf_iterator<char>(content_oss));
    in.close();

    this->add_module_to_list(file_name);
    emit(module_loader_loaded(QString(content_oss.str().c_str())));
  }

};//end SBL_Application_maker_manager

#endif

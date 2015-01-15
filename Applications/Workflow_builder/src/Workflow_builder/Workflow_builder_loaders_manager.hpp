#ifndef _WORKFLOW_BUILDER_LOADERS_MANAGER_HPP_
#define _WORKFLOW_BUILDER_LOADERS_MANAGER_HPP_

#include <QWidget>
#include <QDockWidget>

#include <QString>
#include <QTextEdit>
#include <QGroupBox>
#include <fstream>
#include <iostream>
#include <sstream>
#include <set>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/regex.hpp>

class Workflow_builder_loaders_manager : public QDockWidget
{
  Q_OBJECT

  //Types

public:

  struct Loader_content
  {
    std::string                         name;
    boost::filesystem::path             path;
    std::set<std::string>               includes;
    std::set<std::string>               traits_types;
    std::map<std::string, std::string>  output_name_to_type;
    std::map<std::string, std::string>  output_name_to_default;
    std::map<std::string, std::string>  parameters_name_to_type;
    std::map<std::string, std::string>  parameters_name_to_option;
    std::map<std::string, std::string>  parameters_name_to_help;
    std::string                         load_content;
    std::string                         check_options_content;
    std::string                         get_output_prefix_content;
  };

  //Attribute

private:

  std::string                           m_current_include_name;
  std::string                           m_current_traits_type;
  std::string                           m_current_output_name;
  std::string                           m_current_output_type;
  std::string                           m_current_output_default;
  std::string                           m_current_parameter_name;
  std::string                           m_current_parameter_type;
  std::string                           m_current_parameter_option;
  std::string                           m_current_parameter_help;
  std::string                           m_current_loader_name;
  std::map<std::string, Loader_content> m_name_to_content;
  
  QListWidget*                          m_listWidget_Loaders_list;
  QListWidget*                          m_listWidget_Loaders_editor_includes_list;
  QListWidget*                          m_listWidget_Loaders_editor_output_list;
  QListWidget*                          m_listWidget_Loaders_editor_parameters_list;
  QListWidget*                          m_listWidget_Loaders_editor_types_list;

  //Constructor / Destructor

public:

  inline Workflow_builder_loaders_manager(QWidget* parent)
    : QDockWidget(parent)
  {
  }

public:

  template <class Viewer>
  void initialize_widgets(Viewer& viewer)
  {
    this->m_listWidget_Loaders_editor_includes_list = viewer.listWidget_Loaders_editor_includes_list;
    this->m_listWidget_Loaders_editor_output_list = viewer.listWidget_Loaders_editor_output_list;
    this->m_listWidget_Loaders_editor_parameters_list = viewer.listWidget_Loaders_editor_parameters_list;
    this->m_listWidget_Loaders_editor_types_list = viewer.listWidget_Loaders_editor_types_list;
    this->m_listWidget_Loaders_list = viewer.listWidget_Loaders_list;
    // viewer.fileDialog_Import_Loader->setFileMode(QFileDialog::Directory || QFileDialog::ExistingFile);
  }
  

signals:

  void name_updated(const QString&);
  void current_loader_include_updated(const QString&);
  void current_loader_traits_type_updated(const QString&);
  void current_loader_output_type_updated(const QString&);
  void current_loader_output_name_updated(const QString&);
  void current_loader_output_default_updated(const QString&);
  void current_loader_parameter_type_updated(const QString&);
  void current_loader_parameter_name_updated(const QString&);
  void current_loader_parameter_option_updated(const QString&);
  void current_loader_parameter_help_updated(const QString&);
  void load_content_updated(const QString&);
  void check_options_content_updated(const QString&);
  void get_output_prefix_content_updated(const QString&);

public slots:

  void create_new_loader(const QString& file_name)
  {
    //Check that the file does not exist
    boost::filesystem::path p(file_name.toStdString());
    if(boost::filesystem::exists(p))
      {
	std::cerr << "File exists !" << std::endl;
	return;
      }

    //Create default content
    this->m_name_to_content.insert(std::make_pair(p.stem().string(), Loader_content()));
    Loader_content& content = this->m_name_to_content.find(p.stem().string())->second;

    content.name = p.stem().string();
    content.path = p;
    content.load_content               = "Base::load(verbose, out);";
    content.check_options_content     = "return Base::check_options(message);";
    content.get_output_prefix_content = "return Base::get_output_prefix();";


    //Set current loader
    this->m_current_loader_name = content.name;
    this->m_current_include_name = "";

    this->m_listWidget_Loaders_list->addItem(QString(this->m_current_loader_name.c_str()));

    //create the file
    this->save_loader();

    //emit the updates
    emit(name_updated(content.name.c_str()));
    emit(load_content_updated(content.load_content.c_str()));
    emit(check_options_content_updated(content.check_options_content.c_str()));
    emit(get_output_prefix_content_updated(content.get_output_prefix_content.c_str()));

  }

  void save_loader(void)
  {

    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    std::ofstream out(content.path.string().c_str());
    
    //header
    out << "#ifndef _SBL_LOADERS_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    out << "#define _SBL_LOADERS_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    
    //includes
    out << std::endl;
    out << "#include <SBL/Loaders/Loader_base.hpp>" << std::endl;
    for(std::set<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      out << "#include " << *it << std::endl;
    
    //namespaces
    out << std::endl;
    out << "namespace SBL" << std::endl;
    out << "{" << std::endl;
    out << "  namespace Loaders" << std::endl;
    out << "  {" << std::endl;

    //class declaration
    out << std::endl;
    out << "    template <class LoaderTraits>" << std::endl;
    out << "    class T_" << content.name << " : public SBL::Modules::Loader_base" << std::endl;
    out << "    {" << std::endl;

    //types declaration
    out << std::endl;
    out << "      //Types" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;
    out << "      typedef T_" << content.name << "<LoaderTraits>  Self;" << std::endl << std::endl;
    out << "      typedef SBL::Modules::Loader_base Base;" << std::endl << std::endl;
    for(std::set<std::string>::const_iterator it = content.traits_types.begin(); it != content.traits_types.end(); it++)
      out << "      typedef typename LoaderTraits::" << *it << "  " << *it << std::endl << std::endl;

    //output
    out << "      //sbl-tag Output" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_type.begin(); it != content.output_name_to_type.end(); it++)
      {
	out << "    private:" << std::endl << std::endl;
	out << "      " << (*it).second << " m_" <<(*it).first << ";" << std::endl << std::endl;
	out << "    public:" << std::endl << std::endl;
	out << "inline " << (*it).second << "& get_" << (*it).first << "(void) {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
	out << "inline const " << (*it).second << "& get_" << (*it).first << "(void)const {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
      }
    out << "      //sbl-tag end output" << std::endl << std::endl;

    //parameters
    out << "      //sbl-tag Parameters" << std::endl << std::endl;
    out << "    private:" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      {
	out << "      " << (*it).second << " m_" <<(*it).first << ";" << std::endl << std::endl;
      }
    out << "      //sbl-tag end parameters" << std::endl << std::endl;

    //constructors
    out << "      //Constructors" << std::endl << std::endl;
    out << "      //sbl-tag default constructor" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;
    out << "      inline T_" << content.name << "(void)" << std::endl;
    out << "      : Base(\"" << content.name << "\")";
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_default.begin(); it != content.output_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    out  << std::endl << "      {" << std::endl;
    if(!content.parameters_name_to_type.empty())
      {
	out << "        this->get_options()->add_options()";
	for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
	  out << std::endl << "          (\"" << content.parameters_name_to_option[(*it).first] << "\", boost::program_options::value<" << (*it).second << ">(&this->m_" << (*it).first << "), \"" << content.parameters_name_to_help[(*it).first] << "\")";
	out << ";" << std::endl;
      }
    out << "      }" << std::endl << std::endl;
    out << "      //sbl-tag end default constructor" << std::endl << std::endl;

    out << "      inline T_" << content.name << "(const Self& other)" << std::endl;
    out << "      : Base()";
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_default.begin(); it != content.output_name_to_default.end(); it++)
      out << ",\n        m_" << (*it).first << "(" <<(*it).second << ")";
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      out << ",\n        m_" << (*it).first << "(other.m_" <<(*it).first << ")";
    out << std::endl << "      {" << std::endl;
    out << "      }" << std::endl << std::endl;

    //mandatory requirements
    out << "      //Mandatory Requirements" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;

    out << "      inline void load(bool verbose, std::ostream& out)" << std::endl;
    out << "      {" << std::endl;
    out << content.load_content << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

    out << "      virtual inline bool check_options(std::string& message)const" << std::endl;
    out << "      {" << std::endl;
    out << content.check_options_content << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

    out << "      virtual inline std::string get_output_prefix(void)const" << std::endl;
    out << "      {" << std::endl;
    out << content.get_output_prefix_content << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

    out << "      inline std::string get_name(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return \"SBL::Modules::T_" << content.name << "\";" << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

    //optional requirements
    out << "      //Optional Requirements" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;

    out << "      virtual inline const boost::program_options::options_description* get_options(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

    out << "      virtual inline boost::program_options::options_description* get_options(void)" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }//sbl-tag end method" << std::endl << std::endl;

      
    //end
    out << "    };//end class T_" << content.name << std::endl;
    out << "  }//end namespace Loaders" << std::endl;
    out << " }//end namespace SBL" << std::endl << std::endl;
    out << "#endif" << std::endl;


    out.close();
  }

  void save_loader_as(const QString& file_name)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    content.path = boost::filesystem::path(file_name.toStdString());
    this->save_loader();
  }

  void import_loaders(const QString& path_name)
  {
    //Check that path exists and is a file
    boost::filesystem::path p(path_name.toStdString());
    if(!boost::filesystem::exists(p))
      {
	std::cerr << "Path does not exist !" << std::endl;
	return;
      }

    if(boost::filesystem::is_regular_file(p))
      {
	this->import_loader(path_name);
	return;
      }


    if(boost::filesystem::is_directory(p))
      {
	for(boost::filesystem::directory_iterator it(p); it != boost::filesystem::directory_iterator(); it++)
	  {
	    if (boost::filesystem::is_regular_file(it->path())) 
	      {
		this->import_loader(QString(it->path().string().c_str()));
	      }
	  } 
	return;
      }
    
    
  }

  void import_loader(const QString& path_name)
  {
    //Check that path exists and is a file
    boost::filesystem::path p(path_name.toStdString());
    if(!boost::filesystem::exists(p) || !boost::filesystem::is_regular_file(p))
      {
	std::cerr << "File does not exist !" << std::endl;
	return;
      }
    
    //try to parse the file and to file the content.
    Loader_content content;
    content.path = p;
    
    std::ifstream in(content.path.string().c_str());
    
    while(!in.eof())
      {
	try
	  {
	    std::string line;
	    std::getline(in, line);

	    //skip comment lines
	    boost::regex sbl_tag_regex("//sbl-tag");
	    if(!boost::regex_search(line, sbl_tag_regex))
	      {
		boost::regex comment_regex("^\\s*//");
		if(boost::regex_search(line, comment_regex))
		  continue;
		
		//skip comment paragraphs
		boost::regex long_comment_begin_regex("^\\s*/\\*");
		boost::regex long_comment_end_regex("\\*/\\s*$");
		if(boost::regex_search(line, long_comment_begin_regex))
		  {
		    while(!in.eof() && !boost::regex_search(line, long_comment_end_regex))
		      std::getline(in, line);
		  }
	      }

	    //catch the includes
	    boost::regex include_regex("\\#include\\s(.+)\\s*");
	    boost::regex include_base_regex("SBL/Loaders/Loader_base\\.hpp");
	    boost::match_results<std::string::const_iterator> include_results;
	    if(boost::regex_search(line, include_results, include_regex))
	      {
		if(!boost::regex_search(line, include_base_regex))
		  content.includes.insert(std::string(include_results[1].first, include_results[1].second));
		continue;
	      }

	    //catch the name
	    boost::regex name_regex("class\\sT_([_\\w]+)");
	    boost::match_results<std::string::const_iterator> name_results;
	    if(boost::regex_search(line, name_results, name_regex))
	      {
		content.name = std::string(name_results[1].first, name_results[1].second);
		continue;
	      }

	    //catch the typedefs
	    boost::regex typedef_regex("typedef typename LoaderTraits::([_\\w]+)\\s+");
	    boost::match_results<std::string::const_iterator> typedef_results;
	    if(boost::regex_search(line, typedef_results, typedef_regex))
	      {
		content.traits_types.insert(std::string(typedef_results[1].first, typedef_results[1].second));
		continue;
	      }

	    //catch the output
	    boost::regex output_regex("//sbl-tag\\sOutput");
	    boost::regex end_output_regex("//sbl-tag\\send\\soutput");
	    boost::match_results<std::string::const_iterator> output_variable_results;
	    if(boost::regex_search(line, output_regex))
	      {
		boost::regex output_variable_regex("^\\s*(\\w.*)\\sm_(.+);\\s*$");
		while(!boost::regex_search(line, end_output_regex))
		  {
		    std::getline(in, line);
		    boost::match_results<std::string::const_iterator> output_variable_results;
		    if(boost::regex_search(line, output_variable_results, output_variable_regex))
		      {
			content.output_name_to_type.insert(std::make_pair(std::string(output_variable_results[2].first, output_variable_results[2].second),
									  std::string(output_variable_results[1].first, output_variable_results[1].second)));
		      }

		  }
	      }

	    //catch the parameters
	    boost::regex parameters_regex("//sbl-tag\\sParameters");
	    boost::regex end_parameters_regex("//sbl-tag\\send\\sparameters");
	    boost::match_results<std::string::const_iterator> parameters_variable_results;
	    if(boost::regex_search(line, parameters_regex))
	      {
		boost::regex parameters_variable_regex("^\\s*(\\w.*)\\sm_(.+);\\s*$");
		while(!boost::regex_search(line, end_parameters_regex))
		  {
		    std::getline(in, line);
		    boost::match_results<std::string::const_iterator> parameters_variable_results;
		    if(boost::regex_search(line, parameters_variable_results, parameters_variable_regex))
		      {
			content.parameters_name_to_type.insert(std::make_pair(std::string(parameters_variable_results[2].first, parameters_variable_results[2].second),
									      std::string(parameters_variable_results[1].first, parameters_variable_results[1].second)));
		      }

		  }
	      }

	    //catch default values
	    boost::regex begin_attribute_default_regex("//sbl-tag\\sdefault\\sconstructor");
	    boost::regex end_attribute_default_regex("//sbl-tag\\send\\sdefault\\sconstructor");
	    if(boost::regex_search(line, begin_attribute_default_regex))
	      {
		boost::regex attribute_default_regex("m_(.+)\\((.*)\\)");
		boost::regex parameter_option_regex("\"(.+)\",\\sboost::program_options::value.+\\(&this->m_(.+)\\),\\s\"(.+)\"\\)");
		while(!boost::regex_search(line, end_attribute_default_regex))
		  {
		    std::getline(in, line);
		    boost::match_results<std::string::const_iterator> attribute_default_results;
		    if(boost::regex_search(line, attribute_default_results, attribute_default_regex))
		      {

			if(content.output_name_to_type.find(std::string(attribute_default_results[1].first, attribute_default_results[1].second)) != content.output_name_to_type.end())
			  content.output_name_to_default.insert(std::make_pair(std::string(attribute_default_results[1].first, attribute_default_results[1].second),
									      std::string(attribute_default_results[2].first, attribute_default_results[2].second)));
			  
		      }

		    boost::match_results<std::string::const_iterator> parameter_option_results;
		    if(boost::regex_search(line, parameter_option_results, parameter_option_regex))
		      {
			content.parameters_name_to_option.insert(std::make_pair(std::string(parameter_option_results[2].first, parameter_option_results[2].second),
										std::string(parameter_option_results[1].first, parameter_option_results[1].second)));
			content.parameters_name_to_help.insert(std::make_pair(std::string(parameter_option_results[2].first, parameter_option_results[2].second),
									      std::string(parameter_option_results[3].first, parameter_option_results[3].second)));
			
		      }
		    
		  }
	      }
	    

	    //catch the requirements
	    boost::regex end_method_regex("\\}//sbl-tag\\send\\smethod");

	    boost::regex load_regex("inline\\svoid\\sload\\(bool\\sverbose\\,\\sstd::ostream\\&\\sout\\)");
	    if(boost::regex_search(line, load_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.load_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }

	    boost::regex check_options_regex("inline\\sbool\\scheck_options\\(std::string\\&\\smessage\\)const");
	    if(boost::regex_search(line, check_options_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.check_options_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }

	    boost::regex get_output_prefix_regex("inline\\sstd::string\\sget_output_prefix\\(void\\)const");
	    if(boost::regex_search(line, get_output_prefix_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.get_output_prefix_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }


	  }
	catch(std::exception e)
	  {
	    std::cerr << "This file does not contain a loader produced by this software !" << std::endl;	
	    in.close();
	    return;
	  }
	
      }
    in.close();
    this->m_name_to_content.insert(std::make_pair(content.name, content));
    this->m_listWidget_Loaders_list->addItem(QString(content.name.c_str()));

  }

  void select_loader(QListWidgetItem* item)
  {
    this->m_current_loader_name = item->text().toStdString();
    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;

    this->m_listWidget_Loaders_editor_includes_list->clear();
    for(std::set<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      {
	this->m_listWidget_Loaders_editor_includes_list->addItem(QString((*it).c_str()));
      }

    this->m_listWidget_Loaders_editor_types_list->clear();
    for(std::set<std::string>::const_iterator it = content.traits_types.begin(); it != content.traits_types.end(); it++)
      {
	this->m_listWidget_Loaders_editor_types_list->addItem(QString((*it).c_str()));
      }

    this->m_listWidget_Loaders_editor_output_list->clear();
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_type.begin(); it != content.output_name_to_type.end(); it++)
      {
	this->m_listWidget_Loaders_editor_output_list->addItem(QString(((*it).second + " " + (*it).first).c_str()));
      }


    this->m_listWidget_Loaders_editor_parameters_list->clear();
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      {
	this->m_listWidget_Loaders_editor_parameters_list->addItem(QString(((*it).second + " " + (*it).first).c_str()));
      }

    //emit the updates
    emit(name_updated(content.name.c_str()));
    emit(load_content_updated(content.load_content.c_str()));
    emit(check_options_content_updated(content.check_options_content.c_str()));
    emit(get_output_prefix_content_updated(content.get_output_prefix_content.c_str()));
  }

  void update_current_loader_include_name(const QString& include_name)
  {
    this->m_current_include_name = include_name.toStdString();
  }

  void update_current_loader_traits_type(const QString& traits_type)
  {
    this->m_current_traits_type = traits_type.toStdString();
  }

  void update_current_loader_output_type(const QString& output_type)
  {
    this->m_current_output_type = output_type.toStdString();
  }

  void update_current_loader_output_name(const QString& output_name)
  {
    this->m_current_output_name = output_name.toStdString();
  }

  void update_current_loader_output_default(const QString& output_default)
  {
    this->m_current_output_default = output_default.toStdString();
  }

  void update_current_loader_parameters_type(const QString& parameters_type)
  {
    this->m_current_parameter_type = parameters_type.toStdString();
  }

  void update_current_loader_parameters_name(const QString& parameters_name)
  {
    this->m_current_parameter_name = parameters_name.toStdString();
  }

  void update_current_loader_parameters_help(const QString& parameters_help)
  {
    this->m_current_parameter_help = parameters_help.toStdString();
  }

  void update_current_loader_parameters_option(const QString& parameters_option)
  {
    this->m_current_parameter_option = parameters_option.toStdString();
  }

  void select_current_include(QListWidgetItem* item)
  {
    this->m_current_include_name = item->text().toStdString();
    emit(current_loader_include_updated(QString(this->m_current_include_name.c_str())));
  }

  void select_current_traits_type(QListWidgetItem* item)
  {
    this->m_current_traits_type = item->text().toStdString();
    emit(current_loader_traits_type_updated(QString(this->m_current_traits_type.c_str())));
  }

  void select_current_output(QListWidgetItem* item)
  {
    boost::regex output_regex("\\s(\\w+)\\s*$");
    boost::match_results<std::string::const_iterator> output_results;
    if(boost::regex_search(item->text().toStdString(), output_results, output_regex))
      {
	this->m_current_output_name = std::string(output_results[1].first, output_results[1].second);
	this->m_current_output_type = this->m_name_to_content.find(this->m_current_loader_name)->second.output_name_to_type.find(this->m_current_output_name)->second;
	this->m_current_output_default = this->m_name_to_content.find(this->m_current_loader_name)->second.output_name_to_default.find(this->m_current_output_name)->second;
	emit(current_loader_output_type_updated(QString(this->m_current_output_type.c_str())));
	emit(current_loader_output_name_updated(QString(this->m_current_output_name.c_str())));
	emit(current_loader_output_default_updated(QString(this->m_current_output_default.c_str())));
      }
  }

  void select_current_parameter(QListWidgetItem* item)
  {
    boost::regex parameter_regex("\\s(\\w+)\\s*$");
    boost::match_results<std::string::const_iterator> parameter_results;
    if(boost::regex_search(item->text().toStdString(), parameter_results, parameter_regex))
      {
	this->m_current_parameter_name = std::string(parameter_results[1].first, parameter_results[1].second);
	this->m_current_parameter_type = this->m_name_to_content.find(this->m_current_loader_name)->second.parameters_name_to_type.find(this->m_current_parameter_name)->second;
	this->m_current_parameter_option = this->m_name_to_content.find(this->m_current_loader_name)->second.parameters_name_to_option.find(this->m_current_parameter_name)->second;
	this->m_current_parameter_help = this->m_name_to_content.find(this->m_current_loader_name)->second.parameters_name_to_help.find(this->m_current_parameter_name)->second;
	emit(current_loader_parameter_type_updated(QString(this->m_current_parameter_type.c_str())));
	emit(current_loader_parameter_name_updated(QString(this->m_current_parameter_name.c_str())));
	emit(current_loader_parameter_option_updated(QString(this->m_current_parameter_option.c_str())));
	emit(current_loader_parameter_help_updated(QString(this->m_current_parameter_help.c_str())));
      }
  }

  void add_loader_include(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.includes.size();
    content.includes.insert(this->m_current_include_name);

    if(content.includes.size() > n)
      {
	this->m_listWidget_Loaders_editor_includes_list->addItem(QString(this->m_current_include_name.c_str()));
      }
  }

  void delete_loader_include(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.includes.size();
    if(content.includes.find(this->m_current_include_name) != content.includes.end())
      content.includes.erase(this->m_current_include_name);

    if(content.includes.size() < n)
      {
	QList<QListWidgetItem *> items = this->m_listWidget_Loaders_editor_includes_list->findItems(QString(this->m_current_include_name.c_str()), 
												    Qt::MatchExactly);
	assert(items.size() == 1);
	delete items.front();
      }

  }

  void add_loader_output(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.output_name_to_type.size();
    content.output_name_to_type.insert(std::make_pair(this->m_current_output_name, this->m_current_output_type));
    content.output_name_to_default.insert(std::make_pair(this->m_current_output_name, this->m_current_output_default));

    if(content.output_name_to_type.size() > n)
      {
	this->m_listWidget_Loaders_editor_output_list->addItem(QString((this->m_current_output_type + " " + this->m_current_output_name).c_str()));
      }
  }

  void delete_loader_output(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.output_name_to_type.size();
    if(content.output_name_to_type.find(this->m_current_output_name) != content.output_name_to_type.end())
      {
	content.output_name_to_type.erase(this->m_current_output_name);
	content.output_name_to_default.erase(this->m_current_output_name);
      }

    if(content.output_name_to_type.size() < n)
      {
	QList<QListWidgetItem *> items = this->m_listWidget_Loaders_editor_output_list->findItems(QString((this->m_current_output_type + " " + this->m_current_output_name).c_str()), 
												 Qt::MatchExactly);
	assert(items.size() == 1);
	delete items.front();
      }

  }

  void add_loader_parameter(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.parameters_name_to_type.size();
    content.parameters_name_to_type.insert(std::make_pair(this->m_current_parameter_name, this->m_current_parameter_type));
    content.parameters_name_to_option.insert(std::make_pair(this->m_current_parameter_name, this->m_current_parameter_option));
    content.parameters_name_to_help.insert(std::make_pair(this->m_current_parameter_name, this->m_current_parameter_help));

    if(content.parameters_name_to_type.size() > n)
      {
	this->m_listWidget_Loaders_editor_parameters_list->addItem(QString((this->m_current_parameter_type + " " + this->m_current_parameter_name).c_str()));
      }
  }

  void delete_loader_parameter(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.parameters_name_to_type.size();
    if(content.parameters_name_to_type.find(this->m_current_parameter_name) != content.parameters_name_to_type.end())
      {
	content.parameters_name_to_type.erase(this->m_current_parameter_name);
	content.parameters_name_to_option.erase(this->m_current_parameter_name);
	content.parameters_name_to_help.erase(this->m_current_parameter_name);
      }

    if(content.parameters_name_to_type.size() < n)
      {
	QList<QListWidgetItem *> items = this->m_listWidget_Loaders_editor_parameters_list->findItems(QString((this->m_current_parameter_type + " " + this->m_current_parameter_name).c_str()), 
												      Qt::MatchExactly);
	assert(items.size() == 1);
	delete items.front();
      }

  }

  void add_loader_traits_type(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.traits_types.size();
    content.traits_types.insert(this->m_current_traits_type);

    if(content.traits_types.size() > n)
      {
	this->m_listWidget_Loaders_editor_types_list->addItem(QString(this->m_current_traits_type.c_str()));
      }
  }

  void delete_loader_traits_type(void)
  {
    if(this->m_name_to_content.find(this->m_current_loader_name) == this->m_name_to_content.end())
      return;

    Loader_content& content = this->m_name_to_content.find(this->m_current_loader_name)->second;
    unsigned n = content.traits_types.size();
    if(content.traits_types.find(this->m_current_traits_type) != content.traits_types.end())
      content.traits_types.erase(this->m_current_traits_type);

    if(content.traits_types.size() < n)
      {
	QList<QListWidgetItem *> items = this->m_listWidget_Loaders_editor_types_list->findItems(QString(this->m_current_traits_type.c_str()), 
												 Qt::MatchExactly);
	assert(items.size() == 1);
	delete items.front();
      }

  }


};//end Workflow_builder_loaders_manager

#endif

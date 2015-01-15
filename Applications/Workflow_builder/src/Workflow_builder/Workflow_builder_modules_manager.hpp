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
#include <set>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/regex.hpp>

class Workflow_builder_modules_manager : public QDockWidget
{
  Q_OBJECT

  //Types

public:

  struct Module_content
  {
    std::string                         name;
    boost::filesystem::path             path;
    std::set<std::string>               includes;
    std::set<std::string>               traits_types;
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

  std::string                           m_current_include_name;
  std::string                           m_current_module_name;
  std::map<std::string, Module_content> m_name_to_content;
  
  QListWidget*                          m_listWidget_Modules_list;
  QListWidget*                          m_listWidget_Modules_editor_includes_list;

  //Constructor / Destructor

public:

  inline Workflow_builder_modules_manager(QWidget* parent)
    : QDockWidget(parent)
  {
  }

public:

  template <class Viewer>
  void initialize_widgets(Viewer& viewer)
  {
    this->m_listWidget_Modules_editor_includes_list = viewer.listWidget_Modules_editor_includes_list;
    this->m_listWidget_Modules_list = viewer.listWidget_Modules_list;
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
    this->m_current_include_name = "";

    this->m_listWidget_Modules_list->addItem(QString(this->m_current_module_name.c_str()));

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
    if(this->m_name_to_content.find(this->m_current_module_name) == this->m_name_to_content.end())
      return;

    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;
    std::ofstream out(content.path.string().c_str());
    
    //header
    out << "#ifndef _SBL_MODULES_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    out << "#define _SBL_MODULES_" << boost::to_upper_copy(content.name) << "_HPP_" << std::endl;
    
    //includes
    out << std::endl;
    out << "#include <SBL/Modules/Module_base.hpp>" << std::endl;
    for(std::set<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      out << "#include " << *it << std::endl;
    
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
    for(std::set<std::string>::const_iterator it = content.includes.begin(); it != content.includes.end(); it++)
      out << "      typedef typename ModuleTraits::" << *it << "  " << *it << std::endl << std::endl;

    //input
    out << "      //sbl-tag\\sInput" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.input_name_to_type.begin(); it != content.input_name_to_type.end(); it++)
      {
	out << "    private:" << std::endl << std::endl;
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
	out << "    public:" << std::endl << std::endl;
	out << "inline " << (*it).second << "& get_" << (*it).first << "(void) {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
      }
    out << "      //sbl-tag\\send input" << std::endl << std::endl;

    //output
    out << "      //sbl-tag\\sOutput" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.output_name_to_type.begin(); it != content.output_name_to_type.end(); it++)
      {
	out << "    private:" << std::endl << std::endl;
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
	out << "    public:" << std::endl << std::endl;
	out << "inline " << (*it).second << "& get_" << (*it).first << "(void) {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
	out << "inline const " << (*it).second << "& get_" << (*it).first << "(void)const {return this->m_" <<(*it).first << ";}" << std::endl << std::endl;
      }
    out << "      //sbl-tag\\send output" << std::endl << std::endl;

    //parameters
    out << "      //sbl-tag\\sParameters" << std::endl << std::endl;
    out << "    private:" << std::endl << std::endl;
    for(std::map<std::string, std::string>::const_iterator it = content.parameters_name_to_type.begin(); it != content.parameters_name_to_type.end(); it++)
      {
	out << "      " << (*it).second << " m_" <<(*it).first << std::endl << std::endl;
      }
    out << "      //sbl-tag\\send parameters" << std::endl << std::endl;

    //constructors
    out << "      //Constructors" << std::endl << std::endl;
    out << "      //sbl-tag\\sdefault constructor" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;
    out << "      inline T_" << content.name << "(void)" << std::endl;
    out << "      : Base(\"" << content.name << "\")" << std::endl;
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
    out << "      //sbl-tag\\send default constructor" << std::endl << std::endl;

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
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      inline bool is_runnable(void)const" << std::endl;
    out << "      {" << std::endl;
    out << content.is_runnable_content << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      inline void statistics(std::ostream& out)" << std::endl;
    out << "      {" << std::endl;
    out << content.statistics_content << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      inline Self* clone(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return new Self(*this);" << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      inline std::string get_name(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return \"SBL::Modules::T_" << content.name << "\";" << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    //optional requirements
    out << "      //Optional Requirements" << std::endl << std::endl;
    out << "    public:" << std::endl << std::endl;

    out << "      virtual inline const boost::program_options::options_description* get_options(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      virtual inline boost::program_options::options_description* get_options(void)" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::get_options();" << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      virtual inline bool check_options(std::string& message)const" << std::endl;
    out << "      {" << std::endl;
    out << content.check_options_content << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      virtual inline std::string get_output_prefix(void)const" << std::endl;
    out << "      {" << std::endl;
    out << content.get_output_prefix_content << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      virtual inline void report(const std::string& prefix)" << std::endl;
    out << "      {" << std::endl;
    out << content.report_content << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

    out << "      virtual inline bool is_logical_module(void)const" << std::endl;
    out << "      {" << std::endl;
    out << "        return Base::is_logical_module();" << std::endl;
    out << "      }//sbl-tag\\send method" << std::endl << std::endl;

      
    //end
    out << "    };//end class T_" << content.name << std::endl;
    out << "  }//end namespace Modules" << std::endl;
    out << " }//end namespace SBL" << std::endl << std::endl;
    out << "#endif" << std::endl;


    out.close();
  }

  void save_module_as(const QString& file_name)
  {
    if(this->m_name_to_content.find(this->m_current_module_name) == this->m_name_to_content.end())
      return;

    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;
    content.path = boost::filesystem::path(file_name.toStdString());
    this->save_module();
  }

  void import_modules(const QString& path_name)
  {
    //Check that path exists and is a file
    boost::filesystem::path p(path_name.toStdString());
    if(!boost::filesystem::exists(p) || !boost::filesystem::is_regular_file(p))
      {
	std::cerr << "File does not exist !" << std::endl;
	return;
      }
    
    //try to parse the file and to file the content.
    Module_content content;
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
	    boost::regex include_regex("#include\\s([<\\\"].*[>\\\"])\\s*\\n");
	    boost::match_results<std::string::const_iterator> include_results;
	    if(boost::regex_search(line, include_results, include_regex))
	      {
		if(include_results.str().compare("<SBL/Modules/Module_base.hpp>") != 0)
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
	    boost::regex typedef_regex("typedef typename ModuleTraits::([_\\w]+)\\s+");
	    boost::match_results<std::string::const_iterator> typedef_results;
	    if(boost::regex_search(line, typedef_results, typedef_regex))
	      {
		content.traits_types.insert(std::string(typedef_results[1].first, typedef_results[1].second));
		continue;
	      }

	    //catch the input
	    boost::regex input_regex("//sbl-tag\\sInput");
	    boost::regex end_input_regex("//sbl-tag\\send\\sinput");
	    boost::match_results<std::string::const_iterator> input_variable_results;
	    if(boost::regex_search(line, input_regex))
	      {
		boost::regex input_variable_regex("^\\s*(\\w.*)\\sm_(.+);\\s*$");
		while(!boost::regex_search(line, end_input_regex))
		  {
		    std::getline(in, line);
		    boost::match_results<std::string::const_iterator> input_variable_results;
		    if(boost::regex_search(line, input_variable_results, input_variable_regex))
		      {
			content.input_name_to_type.insert(std::make_pair(std::string(input_variable_results[1].first, input_variable_results[1].second),
									 std::string(input_variable_results[2].first, input_variable_results[2].second)));
		      }

		  }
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
			content.output_name_to_type.insert(std::make_pair(std::string(output_variable_results[1].first, output_variable_results[1].second),
									  std::string(output_variable_results[2].first, output_variable_results[2].second)));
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
			content.parameters_name_to_type.insert(std::make_pair(std::string(parameters_variable_results[1].first, parameters_variable_results[1].second),
									      std::string(parameters_variable_results[2].first, parameters_variable_results[2].second)));
		      }

		  }
	      }

	    //catch default values
	    boost::regex begin_attribute_default_regex("//sbl-tag\\sdefault\\sconstructor");
	    boost::regex end_attribute_default_regex("//sbl-tag\\send\\sdefault\\sconstructor");
	    if(boost::regex_search(line, begin_attribute_default_regex))
	      {
		boost::regex attribute_default_regex("m_(.+)\\((.*)\\)");
		boost::regex parameter_option_regex("\"(.+)\",\\sboost::program_options::value.+&this->m_(.+),\\s\"(.+)\"\\)");
		while(!boost::regex_search(line, end_attribute_default_regex))
		  {
		    std::getline(in, line);
		    boost::match_results<std::string::const_iterator> attribute_default_results;
		    if(boost::regex_search(line, attribute_default_results, attribute_default_regex))
		      {
			if(content.input_name_to_type.find(std::string(attribute_default_results[1].first, attribute_default_results[1].second)) != content.input_name_to_type.end())
			  content.input_name_to_default.insert(std::make_pair(std::string(attribute_default_results[1].first, attribute_default_results[1].second),
									      std::string(attribute_default_results[2].first, attribute_default_results[2].second)));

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

	    boost::regex run_regex("inline\\svoid\\srun\\(bool\\sverbose\\,\\sstd::ostream\\&\\sout\\)");
	    if(boost::regex_search(line, run_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.run_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }

	    boost::regex is_runnable_regex("inline\\sbool\\sis_runnable\\(void\\)const");
	    if(boost::regex_search(line, is_runnable_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.is_runnable_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }

	    boost::regex statistics_regex("inline\\svoid\\sstatistics\\(std::ostream\\&\\sout\\)");
	    if(boost::regex_search(line, statistics_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.statistics_content += line;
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

	    boost::regex report_regex("inline\\svoid\\sreport\\(const\\sstd::string\\&\\sprefix\\)");
	    if(boost::regex_search(line, report_regex))
	      {
		std::getline(in, line);
		std::getline(in, line);
		while(!boost::regex_search(line, end_method_regex))
		  {
		    content.report_content += line;
		    std::getline(in, line);
		  }
		continue;
	      }


	  }
	catch(std::exception e)
	  {
	    std::cerr << "This file does not contain a module produced by this software !" << std::endl;	
	    in.close();
	    return;
	  }
	
      }
    in.close();
    this->m_name_to_content.insert(std::make_pair(content.name, content));
    this->m_listWidget_Modules_list->addItem(QString(content.name.c_str()));

  }

  void select_module(QListWidgetItem* item)
  {
    this->m_current_module_name = item->text().toStdString();
    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;

    //emit the updates
    emit(name_updated(content.name.c_str()));
    emit(run_content_updated(content.run_content.c_str()));
    emit(is_runnable_content_updated(content.is_runnable_content.c_str()));
    emit(statistics_content_updated(content.statistics_content.c_str()));
    emit(check_options_content_updated(content.check_options_content.c_str()));
    emit(get_output_prefix_content_updated(content.get_output_prefix_content.c_str()));
    emit(report_content_updated(content.report_content.c_str()));    
  }

  void update_current_module_include_name(const QString& include_name)
  {
    this->m_current_include_name = include_name.toStdString();
  }

  void add_module_include(void)
  {
    if(this->m_name_to_content.find(this->m_current_module_name) == this->m_name_to_content.end())
      return;

    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;
    unsigned n = content.includes.size();
    content.includes.insert(this->m_current_include_name);

    if(content.includes.size() > n)
      {
	this->m_listWidget_Modules_editor_includes_list->addItem(QString(this->m_current_include_name.c_str()));
      }
  }

  void delete_module_include(void)
  {
    if(this->m_name_to_content.find(this->m_current_module_name) == this->m_name_to_content.end())
      return;

    Module_content& content = this->m_name_to_content.find(this->m_current_module_name)->second;
    unsigned n = content.includes.size();
    if(content.includes.find(this->m_current_include_name) != content.includes.end())
      content.includes.erase(this->m_current_include_name);

    if(content.includes.size() < n)
      {
	QList<QListWidgetItem *> items = this->m_listWidget_Modules_editor_includes_list->findItems(QString(this->m_current_include_name.c_str()), 
												    Qt::MatchExactly);
	assert(items.size() == 1);
	delete items.front();
      }

  }


};//end Workflow_builder_modules_manager

#endif

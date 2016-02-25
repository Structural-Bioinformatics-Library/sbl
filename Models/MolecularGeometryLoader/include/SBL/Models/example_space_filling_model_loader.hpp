#include <SBL/IO/Loader_base>

class Space_filling_model_loader : public SBL::IO::Loader_base
{
public:
  
  //Virtual methods from Loader_base
  boost::program_options::options_description add_options(void)const;
  bool load(unsigned verbose, std::ostream& out);
  bool check_options(std::string& message)const;
  std::string get_output_prefix(void)const;
  std::string get_name(void)const;

  //Accessing molecular geometric models
  const Molecular_geometric_model& get_geometric_model(unsigned i)const;
  Molecular_geometric_model& get_geometric_model(unsigned i);
  const  Molecular_geometric_model& get_geometric_model(void)const;
  Molecular_geometric_model& get_geometric_model(void);
};

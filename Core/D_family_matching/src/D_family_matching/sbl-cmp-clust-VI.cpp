//! \sbl_add_program_to_Core{sbl-cmp-clust-VI.exe, An executable which computes the variation of information to compare two clusterings of the same set, D_family_matching}
#include <boost/program_options/options_description.hpp>
#include <SBL/IO/Clustering_loader.hpp>
#include <SBL/CADS/VI_computer.hpp>


typedef std::vector<unsigned>                    Cluster;

typedef std::vector<Cluster>                     Clustering;

typedef SBL::IO::T_Clustering_loader<Clustering> Clustering_loader;

typedef SBL::CADS::T_VI_computer<Clustering>       VI_Computer;

void parse_command_line(int argc, char *argv[], boost::program_options::options_description& options)
{   
  boost::program_options::command_line_parser parser(argc,argv);
  parser.allow_unregistered().options(options);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::variables_map vm;
  boost::program_options::store(parsed, vm);
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
      
  if (!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(),unknown_options.end(),std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
    
  if(argc < 2)
    { 
      std::cout << options << std::endl;
      exit(EXIT_SUCCESS);
    }
       
}


int main(int argc, char *argv[])
{
  Clustering_loader cl;
  VI_Computer VI;
  boost::program_options::options_description options;
  options.add(cl.add_options());

  parse_command_line(argc, argv, options);

  cl.load(0, std::cout);
  std::cout << "Variation of Information: " << VI(cl.get_clustering(0), cl.get_clustering(1)) << std::endl;

  return 0;
}

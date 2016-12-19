#include <cstdlib>
#include <cmath>

#include<sstream>
#include<fstream>

#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>

#include <SBL/CADS/Earth_mover_distance.hpp>
#include <SBL/CADS/Earth_mover_distance_vertices_accessor_vector.hpp>

#include "sequence_alignments_utils.hpp"


//i===============================================================================

// ATT: this assumes the following:
// Identical sequences will have a score of 0
// Non identical sequences will have a negative score
// Taking the opposite of this results in a distance.,
//
// This is a workaround due to the fact that alignment algorithm try
// to maximize a similarity score, which can not be turned into a
// distance. By setting the highest score 0, we get recover a distance
// by taking the negative of the score.

typedef SBL::CADS::T_Earth_mover_distance_vertices_accessor_vector<unsigned, double> EMD_vertices_accessor;
class Distance
{
public:
  typedef double FT;
  
private:
  std::vector<std::vector<FT> > distances;
  std::string sequence_type;
  bool invert;
  
public: 
  Distance(std::string fpath1, std::string fpath2,
	   std::string _sequence_type, bool _invert=false);
  
  inline FT operator()(const unsigned i, const unsigned j)const
  {
    if (! this->invert)
      return distances[i][j];
    else
      return -distances[i][j];
  }
};

Distance::Distance(std::string fpath1, std::string fpath2,
		   std::string _sequence_type, bool _invert):
  sequence_type(_sequence_type),
  invert(_invert)
{
  std::vector<std::vector<std::string> > clonotypes1(load_clonotypes(fpath1)), clonotypes2(load_clonotypes(fpath2));
  unsigned nb_clono1 = clonotypes1.size(), nb_clono2 = clonotypes2.size();
  
  this->distances = std::vector<std::vector<double> >(nb_clono1, std::vector<double>(nb_clono2, 0));

  for (unsigned i = 0; i < nb_clono1; i++)
    {
      for (unsigned j = 0; j < nb_clono2; j++)
	{	  
	  double dist = 0 ;
	  // if (clonotypes1[i][1] != clonotypes2[j][1]) // different C genes
	  //   dist = - std::numeric_limits<float>::max();
	  // else if (clonotypes1[i][2] != clonotypes2[j][2]) // different V genes
	  //   dist = - std::numeric_limits<float>::max();
	  // else if (clonotypes1[i][3] != clonotypes2[j][3]) // different J genes
	  //   dist = - std::numeric_limits<float>::max();
	  // else {
	  std::string seq1 = clonotypes1[i][5], seq2 = clonotypes2[j][5];
	  if(sequence_type == "nt")
	    dist = align_and_score_nt(seq1, seq2);
	  else if (sequence_type == "aa")
	    dist = align_and_score_aa(seq1, seq2);
	  else
	    {
	      std::cerr << "Distance::Distance() Error: unknown sequence type: "
			<< sequence_type << std::endl;
	      exit(EXIT_FAILURE);
	    }
	  // }
	  this->distances[i][j] = dist;
	}
    }
}

//i===============================================================================

double load_weights(std::string fpath, std::vector<double> &cont)
{
  std::string line;
  std::ifstream ifh(fpath.c_str());
  assert(ifh.is_open() && ifh.good());
  double total_weight = 0;

  // skip the header
  std::getline(ifh, line);
    
  while (std::getline(ifh, line))
    {
      std::vector<std::string> tokens;
      boost::split(tokens, line, boost::is_any_of(" "));
      double weight = std::atof(tokens[4].c_str());
      total_weight += weight;
      cont.push_back(weight);
    }
  
  ifh.close();
  return total_weight;
}

// Normalize: set the demand equal to the source to get a real
// distance.
void load_vertices(std::string fpath1, std::string fpath2,
		   std::vector<EMD_vertices_accessor::Weighted_vertex> &cont1,
		   std::vector<EMD_vertices_accessor::Weighted_vertex> &cont2,
		   bool normalize)
{
  std::vector<EMD_vertices_accessor::Weighted_vertex> cont;
  std::vector<double> weights1, weights2;
  double total_weight1 = load_weights(fpath1, weights1),
    total_weight2 = load_weights(fpath2, weights2);

  if (normalize)
    {
      for (unsigned i = 0; i < weights1.size(); i++)
	cont1.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights1[i] / total_weight1));
      for (unsigned i = 0; i < weights2.size(); i++)
  	  cont2.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights2[i] / total_weight2));
    }
  else
    {
      for (unsigned i = 0; i < weights1.size(); i++)
	cont1.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights1[i]));

      for (unsigned i = 0; i < weights2.size(); i++)
	cont2.push_back(EMD_vertices_accessor::Weighted_vertex(i, weights2[i])); 	  
    }
}


//i===============================================================================

typedef SBL::CADS::T_Earth_mover_distance<EMD_vertices_accessor, Distance> EMD;

int main(int argc, char *argv[])
{
  std::string out_fname, sequence_type; // , dist_fpath;
  std::vector<std::string> seq_counts_fpaths;
   
  boost::program_options::options_description all_options("Earth mover distance computation between immunological repertoires");
  all_options.add_options()
    ("help,h", "Produces this help message")
    ("count-files,f", boost::program_options::value<std::vector<std::string> >(),
     "Sequence count files (exactly two)")
    ("seq-type,s", boost::program_options::value<std::string>(),
     "Sequence type ('nt' or 'aa' for nucleotides or amino-acids)")
    ("output-file-name,o", boost::program_options::value<std::string>()->default_value(""),
     "Name of the ouput file");

  boost::program_options::variables_map vm;
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, all_options), vm);
  std::string usage(" -f counts1.txt -f counts2.txt -d dists.txt [-o out_fname]");
    
  if (vm.count("help") || ! vm.count("count-files"))
    {
      std::cout << "Usage: " << argv[0] << usage << std::endl;
      std::cout << all_options << std::endl;
      std::exit(EXIT_SUCCESS);
    }

  seq_counts_fpaths = vm["count-files"].as<std::vector<std::string> >();
  sequence_type = vm["seq-type"].as<std::string>();
  
  if (seq_counts_fpaths.size() != 2)
    {
      std::cerr << "Error: two count files should be provided" << std::endl;
      std::exit(EXIT_FAILURE);
    }

  out_fname = vm["output-file-name"].as<std::string>();

  //i===============================================================================

  if (out_fname == "")
    {
      std::stringstream ss;
      ss << get_file_prefix(seq_counts_fpaths[0])
	 << "_vs_"
	 << get_file_prefix(seq_counts_fpaths[1])
	 << "_emd_solution.txt";
      out_fname = ss.str();
    }

  std::ofstream ofh(out_fname.c_str());
  assert(ofh.is_open() && ofh.good());

  // true: invert to get distance from similarities
  Distance distance(seq_counts_fpaths[0], seq_counts_fpaths[1],
		    sequence_type, true);

  std::vector<EMD_vertices_accessor::Weighted_vertex> source, target;
  load_vertices(seq_counts_fpaths[0], seq_counts_fpaths[1],
		source, target, true);


  // EMD emd 
  EMD emd(distance);
  EMD::Transportation_plan tplan = emd(source, target);

  ofh << "Total source: " << tplan.get_total_source() << std::endl;
  ofh << "Total demand: " << tplan.get_total_demand() << std::endl;
  ofh << "Total flow (relative to total source) [relative to total demand]: " << tplan.get_final_flow()
	    << " (" << tplan.get_percentage_of_used_flow() << ")"
  	    << " [" << tplan.get_demand_flow_ratio() << "]"<< std::endl;  
  ofh << "Remaining demand (relative to total demand): " << tplan.get_remaining_demand()
	    << " (" << tplan.get_percentage_of_remaining_demand() << ")"  << std::endl;
  ofh << "Transportation cost (normalized by total flow): " << tplan.get_transportation_cost()
	    << " (" << tplan.get_normalized_transportation_cost() << ")" << std::endl;

  ofh << std::endl << "Transport plan:" << std::endl;
  ofh << tplan << std::endl;

  ofh.close();
  return 0;
}


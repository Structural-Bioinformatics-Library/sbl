//! \sbl_add_program_to_Core{sbl-emd-sequences.exe, Earth Mover Distance solver for aligned sequences, Earth_mover_distance}

#include <cstdlib>
#include <cmath>

#include<sstream>
#include<fstream>

#include <boost/program_options.hpp>
#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>

#include "EMD_sequences_workflow.hpp"
#include "EMD_sequences_traits.hpp"

typedef T_EMD_sequences_traits<double>   Traits;
typedef T_EMD_sequences_workflow<Traits> Workflow;

int main(int argc, char *argv[])
{
  Workflow workflow("sbl-emd-sequences", "This application is designed for aligned sequences.");
  workflow.start(argc, argv);
  return 0;
}

  // Distance distance(seq_counts_fpaths[0], seq_counts_fpaths[1],
  // 		    sequence_type, true);
  // EMD emd(distance);


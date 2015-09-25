// file Emboss_needle_alignment_wrapper.cpp

#include "Emboss_needle_alignment_wrapper.hpp"
// DEBUG
// #include <boost/filesystem.hpp>

// the output format is harcoded because it is probably useless to change it if we have the right parser
void 
Emboss_needle_alignment_wrapper::
run_alignment(std::vector<std::string> &sequences)
{
  assert(sequences.size() == 2);
  if (this->executable_path == "")
    {
      std::cerr << "Emboss_needle_alignment_wrapper::run_alignment() Error: "
		<< "No executable path provided" << std::endl;
      exit(EXIT_FAILURE);
    }

  std::stringstream params_ss;
  params_ss <<
    " -gapopen "    <<  this->gapopen    << 
    " -gapextend "  <<  this->gapextend  << 
    " -outfile "    <<  this->output_alignment_file_path << 
    " -aformat_outfile markx10 -aglobal_outfile ";
  
  if (this->score_matrix_path != "default")
    params_ss << " -datafile " <<  this->score_matrix_path;

  std::string params(params_ss.str());
  std::vector<std::string> tmp_fnames;


  this->clean_temporary_files();
  // clean previous temporary alignment files to make sure we do not
  // use those of an older run
  // std::remove(this->output_alignment_file_path.c_str());

  // create the sequence files
  for (unsigned i = 0; i < 2; i++)
    {
      std::stringstream ss;
      ss << this->tmp_sequence_file_prefix
	 << i << this->tmp_sequence_file_extension;
      std::string fname = ss.str();
      // delete previous temporary sequence files  to make sure we do not
      // use those of an older run
      //std::remove(fname.c_str());
      tmp_fnames.push_back(fname);
      std::ofstream ofh(fname.c_str());
      assert(ofh.good());
      ofh << "> sequence_" << i << std::endl << sequences[i];
      ofh.close();
    }
  // build the command line
  // TODO: find a way to redirect the output in a system-independent way
  std::string command(this->executable_path + 
		      " -asequence " + tmp_fnames[0] + 
		      " -bsequence " + tmp_fnames[1] + 
		      params +
		      " &>  _needle_tmp_output.txt");
  // DEBUG
  if (this->verbose)
    std::cout << "Emboss_needle_alignment_wrapper::run_alignment(): Running < " << command << " >" << std::endl;
  // run the commands line
  // DEBUG
  // std::cout <<"PATH:::::::::::::::::::: " << boost::filesystem::current_path() << std::endl;
  system(command.c_str());
  // DEBUG
  if (this->verbose)
    std::cout << "Emboss_needle_alignment_wrapper::run_alignment(): Done < " << command << " >" << std::endl << std::endl;
}

void
Emboss_needle_alignment_wrapper::
clean_temporary_files(void)
{
  std::remove(this->output_alignment_file_path.c_str());
  for (unsigned i = 0; i < 2 ; i++)
    {
      std::stringstream ss;
      ss << this->tmp_sequence_file_prefix << i << this->tmp_sequence_file_extension;
      std::string fname = ss.str();
      std::remove(fname.c_str());
    }

}


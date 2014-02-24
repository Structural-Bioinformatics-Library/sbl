#ifndef _FILE_LOADER_FOR_PROTEIN_CONFORMATIONS_WITH_ENERGY_HPP_
#define _FILE_LOADER_FOR_PROTEIN_CONFORMATIONS_WITH_ENERGY_HPP_

#include <iostream>
#include <fstream>

template <class ProteinConformation>
struct T_File_loader_for_protein_conformations_with_energy
{

  template<class OutputIterator>

  friend std::ifstream& operator>>(std::ifstream& in, OutputIterator out)
  {
    std::vector<std::string> files;

    get_list_of_pdb_files_in_dir(files);

    boost::progress_display show_progress(files.size());

    for(unsigned i = 0; i < files.size(); i++){
      ++show_progress;

      ProteinConformation conf; 
      double energy;
      
      load_pdb_frame(files[i], conf, energy);
      *out = std::make_pair(conf, energy);
      out++;
			      
  }
    
  
  }
  load_pdb_frame(std::string& frame, ){
  
    // regular expression to match the first line of the file, namely:
    //    REMARK  TIME 3 PSEC WITH ENERGY -723.049
    const boost::regex re_index_energy("REMARK  TIME (\\d+) PSEC WITH ENERGY ([- ]?\\d*[\\.]?\\d*)");
    boost::cmatch matches;// corresponding matches
    
    // regular expression to detect a line featuring an ATOM:
    const boost::regex re_atom("^ATOM");
  
    int time;
    long frame_index=0;//frame index
    double energy;// corresponding energy
    std::vector<double> coords;

    // possibly unzip file
    std::string dir_fn = std::string(this->idname) + "/" + frame;
    boost::match_results< std::string::const_iterator > matches_b;
    if (boost::regex_search(dir_fn, matches_b, fname_pdbgz_re)) {
     
      boost::format fm("gunzip %s"); fm % dir_fn;
      std::system(fm.str().c_str());
     
      dir_fn = boost::regex_replace(dir_fn, fname_pdbgz_re, ".pdb");
    }

    // opening the file to processing
    std::ifstream infile(dir_fn.c_str(), std::ios::in);
    if(!infile.good()){
      std::cerr << boost::format("404: File not found: %s\n") % dir_fn;    exit(1);}
    while(!infile.eof()){

      //test if the line is a commentary
      char line[max_char_per_line];
      std::streampos pos = infile.tellg();
      infile.getline(line,max_char_per_line);
      std::string line_str(line);
    
      // no information
      if(line_str.find("#") != line_str.npos)  continue;//comment
      if(line_str.size() <= 1)  continue;//empty line
    
      // first line detected: record frame index and energy
      // notce the trick to get around the ouput type of regexp::match !!!
      if (boost::regex_search(line_str.c_str(), matches, re_index_energy)){

	boost::format f1("%d");   f1 % matches[1]; time    = atoi( f1.str().c_str() ); frame_index = time;
	boost::format f2("%.3f"); f2 % matches[2]; energy  = atof( f2.str().c_str() );
      }
      //ATOM line?
      if (regex_search(line_str.c_str(), re_atom)){
	std::string sx = line_str.substr(30, 8);//starts at 31: C++ index starts at 0
	std::string sy = line_str.substr(38, 8);//starts at 39: "
	std::string sz = line_str.substr(46, 8);//starts at 47: "

	// we push the coordinates into a vector
	coords.push_back( atof(sx.c_str()) );
	coords.push_back( atof(sy.c_str()) );
	coords.push_back( atof(sz.c_str()) );
      }

    }//end while
    infile.close();
  
  ProteinConformation::Base point(coords.size(), coords.begin(), coords.end());
  conf(p, time, frame_index);

}
  int get_list_of_pdb_files_in_dir(std::vector<std::string>& files)
{
  //which kind of file do we process?
  const boost::regex re_dot_pdb(".pdb");

  DIR *dp;
  struct dirent *dirp;
  dp  = opendir(this->idname.c_str());
  if(dp == NULL) {
    OFiles_gen::get_log_file() << boost::format("Error %d openening the directory %s\n") % errno % this->idname;
    return errno;
  }
  
  while ((dirp = readdir(dp)) != NULL) {
    if (regex_search(dirp->d_name, re_dot_pdb))
      files.push_back(std::string(dirp->d_name));
  }
  closedir(dp);
  return 0;
}



};

#endif

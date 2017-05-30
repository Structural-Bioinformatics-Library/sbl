// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Noel Malod-Dognin
//                 Rumen Andonov
// Contact       : sbl-contact@inria.fr
//                
//

#include <sys/times.h>
#include <iostream>
#include <list>
#include <cstdlib>
#include <fstream>
#include <string>
#include <iostream>
#include <sstream>
#include <cstring>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <string>
#include <boost/program_options.hpp>

#include "symbols.h"
#include "parameters.h"
#include "contact_map.h"
#include "graph.h"
#include "lambda_matrix.h"
#include "dynamic_programming.h"
#include "problem.h"
#include "bandb.h"




#define MAX(x,y) ((x<y)?y:x)
#define MIN(x,y) ((x<y)?x:y)

template<class ParticleContainer>
class T_Apurva{
public:

	/**
	 * Defining the types
	 */

  typedef ParticleContainer                                        Particle_container;
  typedef T_Apurva<Particle_container>            Apurva;
  typedef T_Contact_Map_T<Particle_container>     Contact_Map_T;
  typedef lambda_matrix<graph>                                     lambda_matrix_t;
  typedef dp_mat_apurva<graph, lambda_matrix_t>                    dp_t;
  typedef problem<graph, dp_t, lambda_matrix_t, parameters>        problem_t;
  typedef branch_and_bound<problem_t>                              bandb_t;

private:
	/******
	 * Data
	 */

	/** the first contact map */
	Contact_Map_T CM1;

	/** the numbers of nodes and edges in the two contact maps */
	int nb_node1, nb_node2, nb_edge1, nb_edge2;

	/** the second contact map */
	Contact_Map_T CM2;

	/** a matrix encoding the forbidden residue matchings */
	vector<vector<int> > forbidden_res;

	/** the alignment between the secondary structures */
	vector<int> sse_alignment;

	/** the alignment between the residues */
	vector<int> res_alignment;

	/**
	 * Parameters
	 */

	/** The various file names */
	string cm_file1, cm_file2, pdb_file1, pdb_file2;

	/** the PDB chain ids, if needed */
	char chain1, chain2;

	/** the distance threshold used for defining contact between residues */
	static double s_dthr;

	/** display alignments ? */
	int disp_level;

	/** only produce SSE alignment */
	int sse_only;

	/** hierarchical alignment ? */
	int h_filter_param;

	/** level of SSE filtering */
	int sse_filter_param;

	/** branch and bound node limit */
	static int s_n_limit_param;

	/* SGD iteration limit */
	static int s_iter_limit_param;

	/** Total timelimit */
	static float s_t_limit;

	/** set the outup to vmd files */
	int vmd;

	/** allowed steps around matched secondary structures */
	int sse_res_thr;

	/** solvant accessibility based filtering ? */
	int solv_filter_param;


public:

 T_Apurva(void) : disp_level(1), 
	  sse_only(0), 
	  h_filter_param(0), 
	  sse_filter_param(0),
	  n_limit_param(10000000), //XRT: IN PREVIOUS CODE ITERLIMIT PARAM AND NLIMIT PARAM WHERE SWITCHED (JUST FOR FUTURE REFERENCE)  
    iter_limit_param(4000),
	  t_limit(3600.),
	  vmd(0) 
  { };

public:
	
  static void add_options(boost::program_options::options_description& options)
    {
      options.add_options()
	("apurva-iter-limit-param", boost::program_options::value<int>(&s_iter_limit_param)->default_value(4000), "iter limit param"),
	("apurva-n-limit-param", boost::program_options::value<int>(&s_n_limit_param)->default_value(10000000), "n limit param"),
	("apurva-t-limit", boost::program_options::value<float>(&s_t_limit)->default_value(3600.), "time limit"),
	("apurva-dthr", boost::program_options::value<double>(&s_dthr)->default_value(7.5), "dthr");
    }

  void set_dthr(double new_threshold){ s_dthr = new_threshold; };

  void set_sse_only(int sse){ sse_only = sse; };

  void set_h_filter_param(int h_filter){ h_filter_param = h_filter; };

  void set_sse_filter_param(int sse_filter){ sse_filter_param = sse_filter; };

  void set_n_limit_param(int n_limit){ s_n_limit_param = n_limit; };

  void set_iter_limit_param(int iter_limit){ s_iter_limit_param = iter_limit; };

  void set_t_limit(float t){ s_t_limit = t; };
  

private:


	/**
	 * Secondary structure filter
	 * mode 1 -> prohibit alpha <-> beta
	 * mode 2 -> only allow alpha <-> alpha, beta <-> beta and coil <-> coil
	 ***/
	void sse_filter(){
		vector<char> node_type1(CM1.get_nb_aa());
		vector<char> node_type2(CM2.get_nb_aa());
		char type;

		fill(node_type1.begin(), node_type1.end(), '.');
		fill(node_type2.begin(), node_type2.end(), '.');

		for(int cur_sse(0); cur_sse != CM1.get_nb_sse(); cur_sse++){
			type = CM1.get_sse_type()[cur_sse];
			for(int i(CM1.get_sse_beg()[cur_sse] ); i <= CM1.get_sse_end()[cur_sse]; ++i){
				node_type1[i] = type;
			}}
		for(int cur_sse(0); cur_sse != CM2.get_nb_sse(); cur_sse++){
			type = CM2.get_sse_type()[cur_sse];
			for(int i(CM2.get_sse_beg()[cur_sse] ); i <= CM2.get_sse_end()[cur_sse]; ++i){
				node_type2[i] = type;
			}}

		if(sse_filter_param == 1){
			for(int i(0); i != CM2.get_nb_aa(); ++i){
				for(int j(0); j != CM1.get_nb_aa(); ++j) {
					if(     ( node_type2[i] == 'H' && node_type1[j] == 'b' )
							|| ( node_type2[i] == 'b' && node_type1[j] == 'H' ) )
					{
						forbidden_res[i][j] = 1;
					}}}}
		else if(sse_filter_param == 2){
			for(int i(0); i != CM2.get_nb_aa(); ++i){
				for(int j(0); j != CM1.get_nb_aa(); ++j){
					if(node_type2[i] != node_type1[j]){
						forbidden_res[i][j] = 1;
					}}}}
	}


	/**
	 * Solvent accessibility filter
	 * only allow matching between residues having similar solvent accessibility
	 * Solvent accessibility is estimated using contact information :
	 * the densest is the neighbourhood of a residue, the less it is accessible.
	 ***/
	void solvant_access_filter(){
		for(int i(0); i != CM2.get_nb_aa(); ++i){
			for(int j(0); j != CM1.get_nb_aa(); ++j){
				if( CM1.get_degree()[i] - CM2.get_degree()[j] >= 3 || CM2.get_degree()[i] - CM1.get_degree()[j] <= -3)
				{
					forbidden_res[i][j] = 1;
				}}}
	}



	/**
	 * Hierachical filter
	 * Use the result of SSEs alignement to filter residus alignment
	 ***/
	// to be corrected
	void hierachical_filter(){
		int nb_node1(CM1.get_nb_aa());
		int nb_node2(CM2.get_nb_aa());
		int nb_sse1(CM1.get_nb_sse());
		int nb_sse2(CM2.get_nb_sse());
		int ss10, ss11, ss12, ss20, ss21, ss22;
		int loop_col_b, loop_col_e, loop_row_b, loop_row_e;

		//first all nodes are forbidden
		for(int col(0); col != nb_node2; ++col){
			fill(forbidden_res[col].begin(), forbidden_res[col].end(), 1);
		}

		//allow node from aligned sse (+/- res_thr residues)
		for(int ss1(0); ss1 < nb_sse2; ++ss1){
			int ss2 = sse_alignment[ss1];
			if(ss2 >= 0){
				int colb(MAX((CM2.get_sse_beg()[ss1] - sse_res_thr), 0));
				int cole(MIN((CM2.get_sse_end()[ss1] + sse_res_thr), nb_node2 - 1));
				int rowb(MAX((CM1.get_sse_beg()[ss2] - sse_res_thr),0));
				int rowe(MIN((CM1.get_sse_end()[ss2] + sse_res_thr), nb_node1 -1));
				for(int col(colb); col <= cole; ++col){
					for(int row(rowb); row <= rowe; ++row){
						forbidden_res[col][row] = 0;
					}}}}

		for(ss11 = 0; ss11 < nb_sse2; ++ss11){
			ss21 = sse_alignment[ss11];
			if(ss21 >= 0){
				//allow nodes from loops after aligned sse (+/- res_thr residues)
				ss12 = ss11 + 1;
				ss22 = ss21 + 1;
				loop_col_b = MAX((CM2.get_sse_end()[ss11] + 1 - sse_res_thr), 0);
				loop_row_b = MAX((CM1.get_sse_end()[ss21] + 1 - sse_res_thr), 0);
				if(ss12 < nb_sse2)
					loop_col_e = MIN((CM2.get_sse_beg()[ss12] - 1 + sse_res_thr), nb_node2 - 1);
				else
					loop_col_e = nb_node2 - 1;
				if(ss22 < nb_sse1)
					loop_row_e = MIN((CM1.get_sse_beg()[ss22] - 1 + sse_res_thr), nb_node1 - 1);
				else
					loop_row_e = nb_node1 - 1;

				for(int col(loop_col_b); col <= loop_col_e; ++col){
					for(int row(loop_row_b); row <= loop_row_e; ++row){
						forbidden_res[col][row] = 0;
					}}

				//allow nodes from loops before aligned sse (+/- res_thr residues)
				ss10 = ss11 - 1;
				ss20 = ss21 - 1;
				loop_col_e = MIN((CM2.get_sse_beg()[ss11] -1 + sse_res_thr), nb_node2 - 1);
				loop_row_e = MIN((CM1.get_sse_beg()[ss21] -1 + sse_res_thr), nb_node1 - 1);

				if(ss10 < 0)
					loop_col_b = 0;
				else
					loop_col_b = MAX((CM2.get_sse_end()[ss10] + 1 - sse_res_thr), 0);
				if(ss20 < 0)
					loop_row_b = 0;
				else
					loop_row_b = MAX((CM1.get_sse_end()[ss20] + 1 - sse_res_thr), 0);

				for(int col(loop_col_b); col <= loop_col_e; ++col){
					for(int row(loop_row_b); row <= loop_row_e; ++row){
						forbidden_res[col][row] = 0;
					}}}}

	};


	/** a generic function for solving SSE or Residue alignment */

	int solve_prb(int nb_row, vector<vector<int> > & row_map, int nb_col, vector<vector<int> > & col_map, vector<vector<int> > & forbidden,
			vector<int> & sol, double & alloc_time, double & solve_time, float & ub, float & lb)
	{	    
		int status(0);

		//start time
		long tic_per_sec = sysconf(_SC_CLK_TCK);
		struct tms start, end;
		int tic1(times(&start));

		parameters p    = parameters();
		p.max_iteration = s_iter_limit_param;
		p.max_node      = s_n_limit_param;
		p.time_limit    = s_t_limit;

		//create problem
		graph g(nb_row, row_map, nb_col, col_map, forbidden);
		lambda_matrix_t lm(g);
		dp_t dp(g);
		problem_t prb(g,dp,lm);
		bandb_t bandb;

		//compute allocation time
		int tic2 = times(&end);
		alloc_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;

		//branch and bound solve
		bandb.solve(prb, p);
		status = bandb.get_solution_status();
		ub = bandb.get_ub();
		lb = bandb.get_lb();
		sol = bandb.get_solution();
		//get solving time
		solve_time = bandb.get_solve_time();
		return(status);
	}


	/** Display the alignment, using contact map indices */
	void display_alignment(){
		int col(0);
		int nseg(0);
		while(col < nb_node2){
			//find begin of segment
			while(res_alignment[col] == -1 && col < nb_node2){	col++;}
			if(col < nb_node2){
				nseg++;
				col++;
				//find end of segment
				while( res_alignment[col] == (res_alignment[col-1] + 1)  && col < nb_node2 ){	col++;}
			}}

		cout << "ALIGNMENT :\nCM1 <-> CM2: " << nseg << " segments\n";

		int rowb, rowe,colb,cole;
		vector<int> srowb(nseg);
		vector<int> srowe(nseg);
		vector<int> scolb(nseg);
		vector<int> scole(nseg);

		/* Filling segments area */
		col=0;
		nseg=0;
		while(col < nb_node2){
			//find begin of segment
			while(res_alignment[col] == -1 && col < nb_node2){	col++;}
			if(col < nb_node2){
				colb = col;
				rowb = res_alignment[col];
				col++;
				//find end of segment
				while( res_alignment[col] == (res_alignment[col-1] + 1)  && col < nb_node2 ){	col++;}
				cole = col-1;
				rowe = res_alignment[col-1];
				srowb[nseg] = rowb;
				srowe[nseg] = rowe;
				scolb[nseg] = colb;
				scole[nseg] = cole;
				nseg++;
			}}
		for(int i(0); i<nseg; ++i){
			cout << "[" << srowb[i] << " - " << srowe[i] << "] <-> [" << scolb[i] << " - " << scole[i] << "]\n";
		}
		cout << "\n";
	};


	/** Display the alignment, using residue PDB ids */
	void display_alignment_pdbid(){
		int row, pid_col, pid_row;
		cout << "\nALIGNMENT :\nPDB1 <-> PDB2\n";
		for(int col(0); col<res_alignment.size(); ++col){
			row = res_alignment[col];
			if(row != -1){
				pid_col = CM2.get_pdb_number(col);
				pid_row = CM1.get_pdb_number(row);
				cout << pid_row << "\t" << pid_col << endl;
			}}
	};


	/** Display the alignment, using residue PDB ids */
  void fill_alignment_vector_pdbid(std::vector< std::pair<unsigned, unsigned> >& align){
		int row, pid_col, pid_row;
		for(int col(0); col<res_alignment.size(); ++col){
			row = res_alignment[col];
			if(row != -1){
				pid_col = CM2.get_pdb_number(col);
				pid_row = CM1.get_pdb_number(row);
				align.push_back(make_pair(pid_row, pid_col));
			}}
	};
  void fill_alignment(std::vector< std::pair<unsigned, unsigned> >& align){
    int row;
		for(size_t col(0); col<res_alignment.size(); ++col){
			row = res_alignment[col];
			if(row != -1){
			  std::cerr << row << " " << col << std::endl;
				align.push_back(make_pair(row, col));
			}}
	};

	int alignment_length(){
		int al(0);
		for(size_t i(0); i<res_alignment.size(); ++i){
			if (res_alignment[i]!=-1){
				al++;
		}}
		return(al);
	}

	// /** Generates two output files for VMD, for 3D visualization */
	// void vmd_plugin(string & vmd_filename1, string & vmd_filename2){
	// 	int col(0);
	// 	int nseg(0);
	// 	while(col < nb_node2){
	// 		//find begin of segment
	// 		while(res_alignment[col] == -1 && col < nb_node2){	col++; }
	// 		if(col < nb_node2){
	// 			nseg++;
	// 			col++;
	// 			//find end of segment
	// 			while( res_alignment[col] == (res_alignment[col-1] + 1)  && col < nb_node2 ){	col++;}
	// 		}}

	// 	int rowb, rowe,colb,cole;
	// 	vector<int> srowb(nseg);
	// 	vector<int> srowe(nseg);
	// 	vector<int> scolb(nseg);
	// 	vector<int> scole(nseg);

	// 	/* Filling segments area */
	// 	col=0;
	// 	nseg=0;

	// 	while(col < nb_node2){
	// 		//find begin of segment
	// 		while(res_alignment[col] == -1 && col < nb_node2){	col++;}
	// 		if(col < nb_node2){
	// 			colb = col;
	// 			rowb = res_alignment[col];
	// 			col++;

	// 			//find end of segment
	// 			while( res_alignment[col] == (res_alignment[col-1] + 1)  && col < nb_node2 ){ col++;}
	// 			cole = col-1;
	// 			rowe = res_alignment[col-1];
	// 			srowb[nseg] = rowb;
	// 			srowe[nseg] = rowe;
	// 			scolb[nseg] = colb;
	// 			scole[nseg] = cole;
	// 			nseg++;
	// 		}}

	// 	ofstream vmd_out1(vmd_filename1.c_str());
	// 	if(!vmd_out1.is_open()){
	// 		cout << "Unable to write vmd output file\n";
	// 		exit(1);
	// 	}

	// 	//VMD header - load pdb_file
	// 	//vmd_out1 << "mol new " << pdb_file1 << " type pdb\n";
	// 	vmd_out1 << "mol delrep 0 top\n";
	// 	vmd_out1 << "mol rename top {Protein 1}\n";
	// 	vmd_out1 << "set vmd_molecules [molinfo top]\n\n";

	// 	//baground color = white
	// 	vmd_out1 << "color Display Background 8\n\n";

	// 	//first selection: whole chain in transparent
	// 	vmd_out1 << "mol representation Trace\n";
	// 	vmd_out1 << "mol color ColorId 0\n";
	// 	vmd_out1 << "mol material Transparent\n";
	// 	vmd_out1 << "mol selection { chain " << chain1 << " }\n";
	// 	vmd_out1 << "mol addrep ${vmd_molecules}\n\n";

	// 	//loop constructing each segment
	// 	for(int i(0); i<nseg; ++i){
	// 		vmd_out1 << "mol representation NewCartoon\n";
	// 		vmd_out1 << "mol color ColorId " << i << "\n";
	// 		vmd_out1 << "mol material Opaque\n";
	// 		vmd_out1 << "mol selection { chain " << chain1 << " and resid " << CM1.get_pdb_number(srowb[i])
	// 					<< " to " << CM1.get_pdb_number(srowe[i]) << "}\n";
	// 		vmd_out1 << "mol addrep ${vmd_molecules}\n\n";}
	// 	//closing VMD file1
	// 	vmd_out1.close();

	// 	//Opening VMD file2
	// 	ofstream vmd_out2(vmd_filename2.c_str());
	// 	if(!vmd_out2.is_open()){
	// 		cout << "Unable to write vmd output file\n";
	// 		exit(1);
	// 	}

	// 	//VMD header - load pdb_file
	// 	//vmd_out2 << "mol new " << pdb_file2 << " type pdb\n";
	// 	vmd_out2 << "mol delrep 0 top\n";
	// 	vmd_out2 << "mol rename top {Protein 2}\n";
	// 	vmd_out2 << "set vmd_molecules [molinfo top]\n\n";

	// 	//baground color = white
	// 	vmd_out2 << "color Display Background 8\n\n";

	// 	//first selection: whole chain in transparent
	// 	vmd_out2 << "mol representation Trace\n";
	// 	vmd_out2 << "mol color ColorId 0\n";
	// 	vmd_out2 << "mol material Transparent\n";
	// 	vmd_out2 << "mol selection { chain " << chain2 << " }\n";
	// 	vmd_out2 << "mol addrep ${vmd_molecules}\n\n";

	// 	//loop constructing each segment
	// 	for(int i(0); i<nseg; ++i)
	// 	{
	// 		vmd_out2 << "mol representation NewCartoon\n";
	// 		vmd_out2 << "mol color ColorId " << i << "\n";
	// 		vmd_out2 << "mol material Opaque\n";
	// 		vmd_out2 << "mol selection { chain " << chain2 << " and resid " << CM2.get_pdb_number(scolb[i])
	// 			<< " to " << CM2.get_pdb_number(scole[i]) << "}\n";
	// 		vmd_out2 << "mol addrep ${vmd_molecules}\n\n";
	// 	}
	// 	//closing VMD file2
	// 	vmd_out2.close();
	// };

	void command_line_parser(int argc, char ** argv){
		// Command line parser
		boost::program_options::options_description desc("\nA_purva's command line options");

		boost::program_options::options_description pdboptions("Using PDB files");
		pdboptions.add_options()
		    ("pdb1", boost::program_options::value<string>(&pdb_file1)->default_value(""), "First PDB file")
		    ("pdb2", boost::program_options::value<string>(&pdb_file2)->default_value(""), "Second PDB file")
		    ("chain1", boost::program_options::value<char>(&chain1)->default_value('_'), "Chain Id for first PDB")
		    ("chain2", boost::program_options::value<char>(&chain2)->default_value('_'), "Chain Id for second PDB")
			("dthr", boost::program_options::value<double>(&s_dthr)->default_value(7.5), "Distance threshold for contacts");

		boost::program_options::options_description cmapoptions("Using contact map files");
		cmapoptions.add_options()
		    ("cmap1", boost::program_options::value<string>(&cm_file1)->default_value(""), "First contact map file")
		    ("cmap2", boost::program_options::value<string>(&cm_file2)->default_value(""), "Second contact map file");

		boost::program_options::options_description outoptions("Output options");
		outoptions.add_options()
			("display", boost::program_options::value<int>(&disp_level)->default_value(0), "0-> only show Apurva's similarity score\n1-> print all Apurva's statistics\n2->Also output the alignment")
			("vmd", boost::program_options::value<int>(&vmd)->default_value(0), "1-> generate visualisation file for VMD\n only when inputs are pdb files");

		boost::program_options::options_description filteroptions("Filtering options");
		filteroptions.add_options()
			("sss-only", boost::program_options::value<int>(&sse_only)->default_value(0), "1-> only align SSEs")
			("hierarchical", boost::program_options::value<int>(&h_filter_param)->default_value(0), "1-> Enable hierarchical alignment")
			("sse-filter", boost::program_options::value<int>(&sse_filter_param)->default_value(0), "SSE filter:\n 0-> disable,\n 1-> prohibit : alpha <-> beta\n 2-> only allow : alpha <-> alpha, beta <-> beta and coil <-> coil\n");

		boost::program_options::options_description adv("Advanced SGD options");
		adv.add_options()
		    ("banb-node-limit", boost::program_options::value<int>(&s_n_limit_param)->default_value(10000000), "Maximum number of BandB nodes")
		    ("iterlimit", boost::program_options::value<int>(&s_iter_limit_param)->default_value(4000), "Iteration limit")
		    ("timelimit", boost::program_options::value<float>(&s_t_limit)->default_value(3600.), "Time limit in second");

		//desc.add(pdboptions).add(cmapoptions).add(outoptions).add(filteroptions).add(adv);
		desc.add(pdboptions).add(cmapoptions).add(outoptions).add(adv);

		//transfer command line to variable vm
		try{
			boost::program_options::variables_map vm;
			boost::program_options::store(boost::program_options::parse_command_line(argc, argv, desc), vm);
			boost::program_options::notify(vm);
			//pull back values
			if (vm.count("help"))	{std::cerr << desc << std::endl; exit(EXIT_FAILURE);}
		}
		catch(std::exception& e)
		{
			std::cerr << "\nError: " << e.what() << "\n\n";
			std::cerr << desc << std::endl; exit(EXIT_FAILURE);
		}

		//checking that either pdbs or cmaps or sets
		if((cm_file1 == "" || cm_file2 == "") && (pdb_file1 == "" || pdb_file2 == "")){
			std::cout << "You MUST input either two pdb files or two contact map files" << std::endl;
			std::cerr << desc << std::endl; exit(EXIT_FAILURE);
		}
		//if pdbfiles are chosen, check that chain IDs are set

		if((pdb_file1 != "" && pdb_file2 != "") && (chain1 == '_' || chain2 == '_')){
			std::cout << "You MUST input the chain IDs" << std::endl;
			std::cerr << desc << std::endl; exit(EXIT_FAILURE);
		}
	};

public:

	//work returns now the score in addition of the status, and has a verbose mode.
	int work(const Particle_container& one, const Particle_container& two, std::vector< std::pair<unsigned, unsigned> >& align, double& score, bool verbose = true){
		int status(0);

		
		//DEBUG
		std::ofstream out_one("particles_one.txt");
		std::ofstream out_two("particles_two.txt");
		for(typename Particle_container::const_iterator it = one.begin(); it != one.end(); it++) 
		  out_one << it->residue()->residue_sequence_number() << std::endl;
		for(typename Particle_container::const_iterator it = two.begin(); it != two.end(); it++) 
		  out_two << it->residue()->residue_sequence_number() << std::endl;
		out_one.close();
		out_two.close();

		


		
		//Start time counter
		long tic_per_sec = sysconf(_SC_CLK_TCK);
		struct tms start, end;
		int tic1(times(&start));

		//Loading first contact maps
		status = CM1.load_particles(one, s_dthr);
		if(status){	return 1;}
		if(CM1.get_nb_aa() == 0 || CM1.get_nb_aa_contact() == 0){
		  if(verbose)
		    cout << "No residue or contact in the first protein\n";
			return 1;
		}

		//Loading second contact maps
		status = CM2.load_particles(two, s_dthr);
		if(status){	return 1;}
		if(CM2.get_nb_aa() == 0 || CM2.get_nb_aa_contact() == 0){
		  if(verbose)
		    cout << "No residue or contact in the second protein\n";
		        return 1;
		}

		nb_node1 = CM1.get_nb_aa();
		nb_node2 = CM2.get_nb_aa();
		nb_edge1 = CM1.get_nb_aa_contact();
		nb_edge2 = CM2.get_nb_aa_contact();

		//allocate node-mapping filter matrix
		forbidden_res.resize(nb_node2);
		for(int i(0); i< nb_node2; ++i){
			forbidden_res[i].resize(nb_node1);
			fill(forbidden_res[i].begin(), forbidden_res[i].end(), 0);
		}

		//allocate node_mapping
		res_alignment.resize(nb_node2);
		fill(res_alignment.begin(), res_alignment.end(), -1);

		//apply filter, if needed (not accessible with current interface)
		//sse_filter();
		//solvant_access_filter();

		//Align residues
		float UB(1000000.), LB(0.);
		double res_alloc_time(0.), res_solve_time(0.);

		
		solve_prb(nb_node1, CM1.get_aa_contact_map(), nb_node2, CM2.get_aa_contact_map(), forbidden_res, res_alignment, res_alloc_time, res_solve_time, UB, LB);

		//ending time counter
		int tic2 = times(&end);
		double total_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;

		score = -2* UB/(nb_edge1 + nb_edge2);
		/* if(verbose) */
		  {
		    cout << "RES : score = " << score << "\n";
		    if(disp_level >= 1){
		      cout << "      |E1| = " << nb_edge1 <<"\n";
		      cout << "      |E2| = " << nb_edge2 <<"\n";
		      cout << "      UB = " << max(-LB, -UB) <<"\n";
		      cout << "      LB = " << -UB <<"\n";
		      cout << "      |V1| = " << nb_node1 <<"\n";
		      cout << "      |V2| = " << nb_node2 <<"\n";
		      cout << "      #aligned node = " << alignment_length() << "\n";
		      cout << "      T(sec) = " << total_time <<"\n\n";
		    }
		  }
		//WARNING: do not fill anymore related to the res id,
	        //but related to the position of the residue in the
	        //input container.
	        //fill_alignment_vector_pdbid(align);
	        fill_alignment(align);
		return(status);
	};

	/** Process the command line, and lunch the corresponding computations */

	int work(int argc, char ** argv){
		int status(0);
		command_line_parser(argc, argv);

		//Start time counter
		long tic_per_sec = sysconf(_SC_CLK_TCK);
		struct tms start, end;
		int tic1(times(&start));

		//Loading first contact maps
		if(cm_file1 != ""){
			status = CM1.load_contact_map_file(cm_file1);
			if(status){	exit(0);}
		}
		else{
			status = CM1.load_rcsb_pdb_file(pdb_file1, chain1, s_dthr);

			// std::ofstream out ("contact_map.txt");
			// out << CM1.get_nb_aa() << std::endl;
			// int nb_contacts = 0;
			// for(unsigned i = 0; i < CM1.get_nb_aa(); i++)
			//   for(unsigned j = i+1; j < CM1.get_nb_aa(); j++)
			//     if(CM1.get_aa_contact_map()[i][j] > 0)
			//       nb_contacts++;
			// out << nb_contacts << std::endl;
			
			// for(unsigned i = 0;i < CM1.get_nb_aa(); i++)
			//   for(unsigned j = i+1;j < CM1.get_nb_aa(); j++)
			//     if(CM1.get_aa_contact_map()[i][j] > 0)
			//       out << i << " " << j << std::endl;

			
			// out << std::endl;
			
			// out << CM1.get_nb_sse() << std::endl;
			// for(unsigned i = 0; i < CM1.get_nb_sse(); i++)
			//   out << CM1.get_sse_beg()[i] << " " << CM1.get_sse_end()[i] << " " << CM1.get_sse_type()[i] << std::endl;
			// int nb_sse_edges = 0;
			// for(unsigned i = 0; i < CM1.get_nb_sse(); i++)
			//   for(unsigned j = i+1; j < CM1.get_nb_sse(); j++)
			//     if(CM1.get_sse_contact_map()[i][j] > 0)
			//       nb_sse_edges++;
			// out << nb_sse_edges << std::endl;
			// for(unsigned i = 0; i < CM1.get_nb_sse(); i++)
			//   for(unsigned j = i+1; j < CM1.get_nb_sse(); j++)
			//     if(CM1.get_sse_contact_map()[i][j] > 0)
			//       out << i << " " << j << " " << CM1.get_sse_contact_map()[i][j] << std::endl;
			
			// out.close();
			
			if(status){	exit(0);}
		}
		if(CM1.get_nb_aa() == 0 || CM1.get_nb_aa_contact() == 0){
			cout << "No residue or contact in the first protein\n";
			exit(0);
		}

		//Loading second contact maps
		if(cm_file2 != ""){
			status = CM2.load_contact_map_file(cm_file2);
			if(status){	exit(0);}
		}
		else{
			status = CM2.load_rcsb_pdb_file(pdb_file2, chain2, s_dthr);
			if(status){	exit(0);}
		}
		if(CM2.get_nb_aa() == 0 || CM2.get_nb_aa_contact() == 0){
			cout << "No residue or contact in the second protein\n";
			exit(0);
		}

		nb_node1 = CM1.get_nb_aa();
		nb_node2 = CM2.get_nb_aa();
		nb_edge1 = CM1.get_nb_aa_contact();
		nb_edge2 = CM2.get_nb_aa_contact();
		
		//allocate node-mapping filter matrix
		forbidden_res.resize(nb_node2);
		for(size_t i(0); i< nb_node2; ++i){
			forbidden_res[i].resize(nb_node1);
			fill(forbidden_res[i].begin(), forbidden_res[i].end(), 0);
		}

		//allocate node_mapping
		res_alignment.resize(nb_node2);
		fill(res_alignment.begin(), res_alignment.end(), -1);

		//apply filter, if needed (not accessible with current interface)
		//sse_filter();
		//solvant_access_filter();

		//Align residues
		float UB(1000000.), LB(0.);
		double res_alloc_time(0.), res_solve_time(0.);
		
		solve_prb(nb_node1, CM1.get_aa_contact_map(), nb_node2, CM2.get_aa_contact_map(), forbidden_res, res_alignment, res_alloc_time, res_solve_time, UB, LB);

		//ending time counter
		int tic2 = times(&end);
		double total_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;

		cout << "RES : score = " << -2* UB/(nb_edge1 + nb_edge2) << "\n";
		if(disp_level >= 1){
			cout << "      |E1| = " << nb_edge1 <<"\n";
			cout << "      |E2| = " << nb_edge2 <<"\n";
			cout << "      UB = " << max(-LB, -UB) <<"\n";
			cout << "      LB = " << -UB <<"\n";
			cout << "      |V1| = " << nb_node1 <<"\n";
			cout << "      |V2| = " << nb_node2 <<"\n";
			cout << "      #aligned node = " << alignment_length() << "\n";
			cout << "      T(sec) = " << total_time <<"\n";
		}

		if(disp_level == 2)
		{
			if(cm_file1 != "" && cm_file2 != ""){
				// display alignment based on contact map id
				display_alignment();
			}
			else{
				// display alignment based on pdb residue id
				display_alignment_pdbid();
			}
		}

		//if(vmd == 1)
		//{
		//	vmd_plugin(nb_node2, res_alignment);
		//}
		return(status);
	};
};

template<class ParticleContainer>
double T_Apurva<ParticleContainer>::s_dthr = 7.5;

template<class ParticleContainer>
int T_Apurva<ParticleContainer>::s_iter_limit_param = 4000;

template<class ParticleContainer>
int T_Apurva<ParticleContainer>::s_n_limit_param = 10000000;

template<class ParticleContainer>
float T_Apurva<ParticleContainer>::s_t_limit = 3600.;

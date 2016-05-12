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

	/** the distance threshold used for defining contact between residues */
	double dthr;

	/** display alignments ? */
	int disp_level;

	/** only produce SSE alignment */
	int sse_only;

	/** hierarchical alignment ? */
	int h_filter_param;

	/** level of SSE filtering */
	int sse_filter_param;

	/** branch and bound node limit */
	int n_limit_param;

	/* SGD iteration limit */
	int iter_limit_param;

	/** Total timelimit */
	float t_limit;

	/** set the outup to vmd files */
	int vmd;

	/** allowed steps around matched secondary structures */
	int sse_res_thr;

	/** solvant accessibility based filtering ? */
	int solv_filter_param;


public:

  T_Apurva(void) : dthr(7.5), 
		   disp_level(1), 
		   sse_only(0), 
		   h_filter_param(0), 
		   sse_filter_param(0),
		   n_limit_param(10000000), 
		   iter_limit_param(4000),
		   t_limit(1.), //3600.) //XRT: Change the time limit for trial purposes
		   vmd(0) 
  { };

public:

  void set_dthr(double new_threshold){ dthr = new_threshold; };

  void set_sse_only(int sse){ sse_only = sse; };

  void set_h_filter_param(int h_filter){ h_filter_param = h_filter; };

  void set_sse_filter_param(int sse_filter){ sse_filter_param = sse_filter; };

  void set_n_limit_param(int n_limit){ n_limit_param = n_limit; };

  void set_iter_limit_param(int iter_limit){ iter_limit_param = iter_limit; };

  void set_t_limit(float t){ t_limit = t; };
  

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
		p.max_iteration = iter_limit_param;
		p.max_node      = n_limit_param;
		p.time_limit    = t_limit;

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

public:

	//work returns now the score in addition of the status, and has a verbose mode.
	int work(const Particle_container& one, const Particle_container& two, std::vector< std::pair<unsigned, unsigned> >& align, double& score, bool verbose = true){
		int status(0);

		//Start time counter
		long tic_per_sec = sysconf(_SC_CLK_TCK);
		struct tms start, end;
		int tic1(times(&start));

		//Loading first contact maps
		status = CM1.load_particles(one, dthr);
		if(status){	return 1;}
		if(CM1.get_nb_aa() == 0 || CM1.get_nb_aa_contact() == 0){
		  if(verbose)
		    cout << "No residue or contact in the first protein\n";
			return 1;
		}

		//Loading second contact maps
		status = CM2.load_particles(two, dthr);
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
		if(verbose)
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
	/*
	int work(int argc, char * const argv[])
	{
		float sse_ub(0);
		float sse_lb(0);

		//RES alignment data
		vector<vector<int> > forbidden_res;
		vector<int> res_alignment;
		float res_ub(0);
		float res_lb(0);




		//various time check
		double load_map_times(0.);
		double sse_alloc_time(0.);
		double sse_solve_time(0.);
		double res_alloc_time(0.);
		double res_solve_time(0.);
		double total_time(0.);


		int status(0);

		long tic_per_sec = sysconf(_SC_CLK_TCK);
		struct tms start, end;
		int tic1(times(&start));

		command_line_parser(argc, argv);

		if(cm_file1 == NULL && pdb_file1 == NULL){
			cout << "You must give a first protein (contact map or pdb file)\n\n";
			show_menu();
			return(1);
		}
		if(cm_file2 == NULL && pdb_file2 == NULL){
			cout << "You must give a second protein (contact map or pdb file)\n\n";
			show_menu();
			return(1);
		}
		if(pdb_file1 != NULL && chain1 == '_'){
			cout << "You must set the chain of pdb file 1\n\n";
			show_menu();
			return(1);
		}
		if(pdb_file2 != NULL && chain2 == '_'){
			cout << "You must set the chain of pdb file 2\n\n";
			show_menu();
			return(1);
		}
		if( 0>= dthr){
			cout << "Distance threshold cannot be negative\n\n";
			show_menu();
			return(1);
		}
		if( dthr>= 15){
			cout << "Warning: Distance threshold >= 15, computation may be very slow...\n\n";
		}
		if( 0 > vmd || vmd > 1){
			cout << "Invalid value for --vmd parameter\n\n";
			show_menu();
			return(1);
		}
		if( vmd == 1 && (pdb_file1 == NULL || pdb_file2 == NULL) ){
			cout << "Cannot generate VMD files without pdb inputs\n\n";
			show_menu();
			return(1);
		}



		//allocate SSE contact map filter
		int nb_sse2( CM2.get_nb_sse() );
		int nb_sse1( CM1.get_nb_sse() );
		int nb_node2( CM2.get_nb_aa() );
		int nb_node1( CM1.get_nb_aa() );

		forbidden_sse = new int* [nb_sse2 +1];
		for(int sse(0); sse != nb_sse2; ++sse)
		{
			forbidden_sse[sse] = new int [nb_sse1+1];
			fill_n(forbidden_sse[sse], nb_sse1, static_cast<int>(0));
		}

		//alloc residues contact map filter
		forbidden_res = new int* [nb_node2];
		for(int col(0); col != nb_node2; ++col)
		{
			forbidden_res[col] = new int [nb_node1];
			//by default all nodes are allowed
			fill_n(forbidden_res[col], nb_node1, static_cast<int>(0));
		}
		//alloc solution arrays
		res_alignment = new int [nb_node2];
		for(int col(0); col != nb_node2; ++col)
		{
			res_alignment[col] = -1;
		}
		sse_alignment = new int [nb_sse2+1];
		for(int sse(0); sse != nb_sse2; ++sse)
		{
			sse_alignment[sse] = -1;
		}




		// Use of SSEs informations
		if(h_filter_param)
		{
			//Hierachical mode
			solve_prb(CM1.get_nb_sse(), CM1.get_sse_contact_map(), CM2.get_nb_sse(), CM2.get_sse_contact_map(), forbidden_sse, sse_alignment, sse_alloc_time, sse_solve_time, sse_ub, sse_lb);

			cout << "SSE : score = " << -2.* sse_ub/(CM1.get_sum_sse_edge() + CM2.get_sum_sse_edge() ) << "\n";
			if(disp_level >= 1)
			{
				cout << "      UB = " << -sse_lb <<"\n";
				cout << "      LB = " << -sse_ub <<"\n";
				cout << "      Sum SSE1 = " << CM1.get_sum_sse_edge() <<"\n";
				cout << "      Sum SSE2 = " << CM2.get_sum_sse_edge() <<"\n";
				cout << "      T(sec) = " << sse_alloc_time + sse_solve_time <<"\n";
			}
			cout << "\n";
			hierachical_filter();
		}
		else
		{
			//Apply sse filter if necessary
			sse_filter();
		}

		// Apply solvant accessibility filter if necessary
		if(solv_filter_param)
		{
			solvant_access_filter();
		}

		//Residus Stage
		solve_prb(CM1.get_nb_aa(), CM1.get_aa_contact_map(), CM2.get_nb_aa(), CM2.get_aa_contact_map(), forbidden_res, res_alignment, res_alloc_time, res_solve_time, res_ub, res_lb);

		int tic2 = times(&end);
		total_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;

		//cout << "RES : ub = " << -res_lb << " lb = " << -res_ub << " time = " << total_time << " (s)\n\n";
		//cout << "ub = " << -res_lb << " lb=" << -res_ub << " gap = " << (res_lb - res_ub)/res_lb << " time_mip = " << total_time << " n1= " << nb_node1 << " n2= " << nb_node2 << " narcs1= " << nb_edge1 << ", narcs2= " << nb_edge2 << ", iter= 0" << "\n";

		cout << "RES : score = " << -2* res_ub/(CM1.get_nb_aa_contact() + CM2.get_nb_aa_contact()) << "\n";
		if(disp_level >= 1)
		{
			cout << "      UB = " << -res_lb <<"\n";
			cout << "      LB = " << -res_ub <<"\n";
			cout << "      |E1| = " << CM1.get_nb_aa_contact() <<"\n";
			cout << "      |E2| = " << CM2.get_nb_aa_contact() <<"\n";
			cout << "      T(sec) = " << total_time <<"\n";
		}
		cout << "\n";

		if(disp_level == 2)
		{
			display_alignment(nb_node2, res_alignment);
		}

		if(vmd == 1)
		{
			vmd_plugin(nb_node2, res_alignment);
		}
	}
	*/
};

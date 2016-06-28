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

#ifndef PROBLEM_APURVA
#define PROBLEM_APURVA

#include <limits>

using namespace std;

/**
 * Problem Class
 * This is used to solve a Contact Map Overlap Maximisation problem,
 * using the A_purva integer programming model and lagrangian relaxation approach.
 */
template<class graph, class dp_mat, class lambda_mat, class parameter>class problem
{
private :

	//
	//   Data
	//
	//


	/**
	 * Size of the problem, in terms of columns.
	 */
	int size;

	/**
	 * Upper limits of the problem.
	 */
	vector<int> up;

	/**
	 * Lower limits of the problem.
	 */
	vector<int> lo;

	/**
	 * Current best feasible solution, associated with ub
	 */
	vector<int> best_solution;

	/**
	 * Current best upperbound of the problem, associated with best solution
	 */
	float ub;

	/**
	 * Current best lowerbound of the problem
	 */
	float lb;

	/**
	 * Lowerbound of father problem.
	 */
	float lb_father;

	/**
	 * Upperbound of father problem.
	 */
	float ub_father;

	/**
	 * Status of the problem
	 */
	int status;

	/**
	 * Boolean, =1 if the problem was divided without problem
	 */
	bool is_split;

	/**
	 * Time taken by the resolution process
	 */
	double solve_time;

	/**
	 * Number of iteration of the resolution process
	 */
	int iter;



	vector<int> solution;

	/**
	 * A Contact Map Alignment graph.
	 */
	graph & g;

	/**
	 * The Dynamic Programming object used to solve relaxed problem.
	 */
	dp_mat & dp;

	/**
	 * The Lambda coefficient associated to relaxed constraints.
	 */
	lambda_mat & lb_mat;


public:
	//
	//   Functions
	//
	//


	/**
	 * Accessors
	 */

	/**
	 * Return the size of the problem.
	 */
	inline int get_size(){ return size; };
	/**
	 * Return the upper limits of the problem.
	 */
	inline vector<int> & get_up(){ return up; };
	/**
	 * Return the lower limits of the problem.
	 */
	inline vector<int> & get_lo(){ return lo; };
	/**
	 * Return the best feasible solution of the problem.
	 */
	inline vector<int> & get_solution(){ return best_solution; };
	/**
	 * Return the current upperbound of the problem.
	 */
	inline float get_ub(){ return ub; };
	/**
	 * Return the current lowerbound of the problem.
	 */
	inline float get_lb(){ return lb; };
	/**
	 * Return the lowerbound of the father problem.
	 */
	inline float get_lb_father(){ return lb_father; };
	/**
	 * Return the upperbound of the father problem.
	 */
	inline float get_ub_father(){ return ub_father; };
	/**
	 * Return the status of the problem (see symbols.h).
	 */
	inline int get_status(){ return status; };
	/**
	 * Boolean function, return 1 if the problem was successfully splitted, 0 else.
	 */
	inline bool is_splitted(){ return is_split; };
	/**
	 * Return the time needed to solve the problem.
	 */
	inline double get_solve_time(){ return solve_time; };
	/**
	 * Return the number of iteration needed to solve the problem.
	 */
	inline int get_iter(){ return iter; };

	/**
	 * Methods
	 */

	/**
	 * Set the upperlimits of the problem.
	 */
	inline void set_up(int col, int val){ up[col]=val; };
	/**
	 * Set the lowerlimits of the problem.
	 */
	inline void set_lo(int col, int val){ lo[col]=val; };
	/**
	 * Problem Solver, using Lagrangian Relaxation, with Dual problem solved using SubGradient Descent.
	 */
	inline void lr_sgd_solve(parameter & params)
	{
	    float step;

	    float gamma(params.gamma);
	    float theta(params.theta);
	    int cnt_non_increas(0);
	    int cnt_increas(0);
	    int cnt_break(0);
	    //int nb_iter(0);
	    //lb_mat.init(0.0);
	    cout.precision(12);

	    long tic_per_sec = sysconf(_SC_CLK_TCK);
	    struct tms start, end;
	    int tic1(times(&start));


	    //clear lambda values
	    //lb_mat.clear_lambda(g);
	    //Prohibit edge going out range
	    lb_mat.prohibit(g, lo, up);

	    while(status == 1)
	    {
	        ++iter;
	        dp.fill(lb_mat,lo,up);

	        float current_lb(dp.solve(solution,lo,up));
	        float current_ub(get_correct_value(solution));
	        int sub_gr_norm(get_nz_sub_gr(solution));

	        if (current_lb > lb)    // if current_lb > lb then increase the number of improving iteration, and number of non-improving iteration = 0.
	        {
	            lb = current_lb;
	            cnt_non_increas = 0;
	            cnt_break = 0;
	            cnt_increas++;
	        }
	        if (current_ub < ub)    // if current_ub < ub then increase the number of improving iteration, and number of non-improving iteration = 0.
	        {
	            ub = current_ub;
	            cnt_non_increas = 0;
	            cnt_break = 0;
	            cnt_increas++;
	            for(int ii(0); ii < size ;ii++)
	            {
	                 best_solution[ii] = solution[ii];
	            }
	        }
	        if (current_lb != lb && current_ub != ub)   // else, number of improving iteration = 0, and increase number of non-improving iteration
	        {
	            cnt_non_increas++;
	            cnt_break++;
	            cnt_increas = 0;
	        }
	        if (cnt_non_increas > 5)   // after 20 non-improving iteration, reduce gamma
	        {
	            gamma *= theta;
	            cnt_non_increas = 0;
	        }
	        if (cnt_increas > 5)       // after 20 improving iteration, increase gamma
	        {
	            gamma /= theta;
	            cnt_increas = 0;
	        }
	        if ((int)lb >= (int)ub)    //trick for apurva, since objective function is integer
	        {
	            ub = (float)(int)lb;
	            status = OPTIMAL;
	        }
	        else if(sub_gr_norm == 0)
	        {
	            cout <<"Subgradient = 0\n";
	            status = APPROXIMATE;
	        }
	        else if (iter >= params.max_iteration)
	        {
	            status = MAX_ITER;
	        }
	        else if (ub-lb <= params.epsilon)
	        {
	            status = EPSILON;
	        }
	        else if ((int)lb >= (int)params.limit_lb)
	        {
	            status = APPROXIMATE;
	        }
	        else if(gamma <= 0.005)
	        {
	            status = APPROXIMATE;
	        }
	        else if(cnt_break > 500)
	        {
	            //cout << "too many non increasing steps\n";
	            status = APPROXIMATE;
	        }
	        else
	        {
	            //step = gamma * 1./sub_gr_norm;
	            step = gamma * ((current_ub - lb) / sub_gr_norm);
	            if(step <= 0.)
	            {
	                cout << "Error in step value (negative step are not allowed)\n";
	                status = APPROXIMATE;
	            }
	            update_lambda(step);
	        }
	    }

	    //Prohibited edges are reallowed
	    lb_mat.allow(lo, up);

	    lb = (float)(int)lb;    //trick for apurva again
	    int tic2 = times(&end);
	    solve_time = ((double)tic2 - (double)tic1) / (double)tic_per_sec;
	};


	/**
	 * Return the value of the solution for the Primal problem.
	 */
	inline float get_correct_value(vector<int> & sol)
	{
	    float score(0.);
	    int nb_col(g.get_nb_col());

	    for (int col(0); col != nb_col; ++col) {
	        int row(sol[col]);
	        if(row >= 0){
	            int nb_next_col(g.get_nb_next_col(col, row));
	            score += g.get_node_coef(col,row);
	            for (int ind_ncol(0); ind_ncol != nb_next_col; ++ind_ncol) {
	                int ncol(g.get_next_col(col, row, ind_ncol));
	                int nrow(sol[ncol]);
	                if(nrow >=0)
	                    if(g.is_an_edge(col,row,ncol,nrow))
	                        score += g.get_edge_coef(col,row,ncol,nrow);
	    }}}
	    return(score);
	}


	/**
	 * Return the nb of non-zero component of the subgradient vector,
	 * and the list of non-zero components is stored in nz_sgv
	 */
	inline int get_nz_sub_gr(vector<int> & sol)
	{
	    int nz_c(0);
	    int nz_r(0);

	    vector<vector<int> > & nz_sgv_c(lb_mat.get_nz_sgv_c());
	    vector<vector<int> > & nz_sgv_r(lb_mat.get_nz_sgv_r());

	    nz_sgv_c.clear();
	    nz_sgv_r.clear();
	    int nb_col(g.get_nb_col());

	    //Step 0 : find selected outgoing edges
	    for(int col1(0); col1 != nb_col; ++col1)
	    {
	        int row1(sol[col1]);
	        if(row1 >= 0)
	        {
	            int nb_next_row(g.get_nb_next_row(col1,row1));
	            int nb_next_col(g.get_nb_next_col(col1,row1));
	            if(nb_next_col >= 1 && nb_next_row >= 1)
	                dp.calc_arcs_out(col1, row1, lb_mat, lo, up);
	        }
	    }

	    //Step 1 : Find equations : - lambda (X - Sum Y) < 0  (lambda should be decreased : maximization)
	    for(int col1(0); col1 != nb_col; ++col1)
	    {
	        int row1(sol[col1]);
	        if(row1 >= 0)
	        {
	            //Node col1,row1 is activated (x = 1)
	            int nb_pred_col(g.get_nb_pred_col(col1,row1));
	            int nb_pred_row(g.get_nb_pred_row(col1,row1));

	            //find which equations has a Sum Y = 0
	            if(nb_pred_col >=1 && nb_pred_row >=1)
	            {
	                //col checker
	                for(int ind_col(0); ind_col != nb_pred_col; ind_col++)
	                {
	                    int col0(g.get_pred_col(col1,row1,ind_col));
	                    if(is_brk_cst_col_node(col0, col1, row1, sol) != 0)
	                    {
	                        if(lb_mat.get_node_col(col0,col1,row1) > 0.)
	                        {
	                        	vector<int> data_sg(4,0);
	                        	data_sg[0] = col0;
	                        	data_sg[1] = col1;
	                        	data_sg[2] = row1;
	                        	data_sg[3] = -1;
	                            nz_sgv_c.push_back( data_sg );
	                            ++nz_c;
	                        }
	                    }
	                }
	                //row checker
	                for(int ind_row(0); ind_row != nb_pred_row; ind_row++)
	                {
	                    int row0(g.get_pred_row(col1,row1,ind_row));
	                    if(is_brk_cst_row_node(row0, col1, row1, sol) != 0)
	                    {
	                        if(lb_mat.get_node_row(row0,col1,row1) > 0.)
	                        {
	                        	vector<int> data_sg(4,0);
	                        	data_sg[0] = row0;
	                        	data_sg[1] = col1;
	                        	data_sg[2] = row1;
	                        	data_sg[3] = -1;
	                        	nz_sgv_r.push_back( data_sg );
	                            ++nz_r;
	                        }
	                    }
	                }
	            }
	        }
	    }

	    //Step 2 : Find equations : - lambda (X - Sum Y) > 0  (lambda should be increased : maximization)
	    for(int col1(0); col1 != nb_col; ++col1)
	    {
	        int row1(sol[col1]);
	        if(row1 >= 0)
	        {
	            int nb_next_row(g.get_nb_next_row(col1,row1));
	            int nb_next_col(g.get_nb_next_col(col1,row1));

	            if(nb_next_col >= 1 && nb_next_row >= 1)
	            {
	                //Find activated edges which tail is not activated
	                for(int ind_col2(0); ind_col2 != nb_next_col; ++ind_col2)
	                {
	                    int col2(g.get_next_col(col1,row1,ind_col2));
	                    int arc_end(dp.get_arc_out(col1,row1,ind_col2));
	                    int row2(sol[col2]);

	                    if(arc_end != row2 && arc_end >= 0)
	                    {
	                        // col2.arc_end is not selected, x = 0,
	                        // but edge col1,row1,col2,arc_end is selected, ie Y = 1
	                        // Find equations containing this Y
	                        int nb_pred_col = g.get_nb_pred_col(col2,arc_end);
	                        int nb_pred_row = g.get_nb_pred_row(col2,arc_end);
	                        int ind_col1 = g.get_ind_col_col(col2, col1);
	                        int ind_row1 = g.get_ind_row_row(arc_end, row1);

	                        if(ind_col1 == -1 || ind_row1 == -1)
	                        {
	                            cout << "fatal error in sub_gradient norm\n";
	                            exit(0);
	                        }

	                        //lambda_col_node checker
	                        if(ind_row1 > 0 && ind_row1 < nb_pred_row - 1)
	                        {
	                            //only 1 broken lambda_col_node constraint
	                        	vector<int> data_sg(4,0);
	                        	data_sg[0] = col1;
	                        	data_sg[1] = col2;
	                        	data_sg[2] = arc_end;
	                        	data_sg[3] = 1;
	                            nz_sgv_c.push_back( data_sg );
	                            ++nz_c;
	                        }
	                        else if(ind_row1 == 0)
	                        {
	                            //lambda_col_node from 0 to ind_col1
	                            for(int ind_col0(0); ind_col0 != ind_col1 + 1; ++ind_col0)
	                            {
	                                int col0 = g.get_pred_col(col2,arc_end,ind_col0);
	                                vector<int> data_sg(4,0);
	                                data_sg[0] = col0;
	                                data_sg[1] = col2;
	                                data_sg[2] = arc_end;
	                                data_sg[3] = 1;
	                                nz_sgv_c.push_back( data_sg );
	                                ++nz_c;
	                            }
	                        }
	                        else
	                        {
	                            //lambda_col_node from nb_pred_col to ind_col1
	                            for(int ind_col0(ind_col1); ind_col0 != nb_pred_col; ++ind_col0)
	                            {
	                                int col0 = g.get_pred_col(col2,arc_end,ind_col0);
	                                vector<int> data_sg(4,0);
	                                data_sg[0] = col0;
	                                data_sg[1] = col2;
	                                data_sg[2] = arc_end;
	                                data_sg[3] = 1;
	                                nz_sgv_c.push_back( data_sg );
	                                ++nz_c;
	                            }
	                        }

	                        //lambda_row_node checker
	                        if(ind_col1 > 0 && ind_col1 < nb_pred_col - 1)
	                        {
	                            //only 1 broken lambda_row_node constraint
	                        	vector<int> data_sg(4,0);
	                        	data_sg[0] = row1;
	                        	data_sg[1] = col2;
	                        	data_sg[2] = arc_end;
	                        	data_sg[3] = 1;
	                            nz_sgv_r.push_back(data_sg);
	                            ++nz_r;
	                        }
	                        else if(ind_col1 == 0)
	                        {
	                            //lambda_row_node from 0 to ind_row1
	                            for(int ind_row0(0); ind_row0 != ind_row1 + 1; ++ind_row0)
	                            {
	                                int row0 = g.get_pred_row(col2,arc_end,ind_row0);
	                                vector<int> data_sg(4,0);
	                                data_sg[0] = row0;
	                                data_sg[1] = col2;
	                                data_sg[2] = arc_end;
	                                data_sg[3] = 1;
	                                nz_sgv_r.push_back(data_sg);
	                                ++nz_r;
	                            }
	                        }
	                        else
	                        {
	                            //lambda_row_node from nb_pred_row to ind_row1
	                            for(int ind_row0(ind_row1); ind_row0 != nb_pred_row; ++ind_row0)
	                            {
	                                int row0 = g.get_pred_row(col2,arc_end,ind_row0);
	                                vector<int> data_sg(4,0);
	                                data_sg[0] = row0;
	                                data_sg[1] = col2;
	                                data_sg[2] = arc_end;
	                                data_sg[3] = 1;
	                                nz_sgv_r.push_back(data_sg);
	                                ++nz_r;
	                            }
	                        }
	                    }
	                }
	            }
	        }
	    }

	    lb_mat.set_nz_c(nz_c);
	    lb_mat.set_nz_r(nz_r);

	    return(nz_c + nz_r);
	}


	/**
	 * Update Lambda coeficients.
	 */
	inline void update_lambda(float step)
	{
	    int col0(0), col1(0), row0(0), row1(0), sens(0);
	    vector<vector<int> > & nz_sgv_c(lb_mat.get_nz_sgv_c());
	    vector<vector<int> > & nz_sgv_r(lb_mat.get_nz_sgv_r());
	    int nz_c = nz_sgv_c.size();
	    int nz_r = nz_sgv_r.size();

	    //Updating lambda_node_col
	    for(int i(0); i< nz_c; ++i)
	    {
	        col0 = nz_sgv_c[i][0];
	        col1 = nz_sgv_c[i][1];
	        row1 = nz_sgv_c[i][2];
	        sens = nz_sgv_c[i][3];

	        if(sens == 1)
	        {
	            lb_mat.add_node_col(col0, col1, row1, step);
	        }
	        else
	        {
	            lb_mat.sub_node_col(col0, col1, row1, step);
	        }
	    }
	    //Updating lambda_node_row
	    for(int i(0); i< nz_r; ++i)
	    {
	        row0 = nz_sgv_r[i][0];
	        col1 = nz_sgv_r[i][1];
	        row1 = nz_sgv_r[i][2];
	        sens = nz_sgv_r[i][3];

	        if(sens == 1)
	        {
	            lb_mat.add_node_row(row0, col1, row1, step);
	        }
	        else
	        {
	            lb_mat.sub_node_row(row0, col1, row1, step);
	        }
	    }
	}

	/**
	 * return the value of the X_{col2,row2} - SUM Y_{col1,row1,col2,row2} col / node constraint.
	 */
	inline int is_brk_cst_col_node(int col1, int col2, int row2, vector<int> & sol)
	{
	    int nb_pred_col(g.get_nb_pred_col(col2,row2));
	    int nb_pred_row(g.get_nb_pred_row(col2,row2));
	    int row0(g.get_pred_row(col2,row2,0));
	    int rowl(g.get_pred_row(col2,row2,nb_pred_row - 1));
	    int ind_col1 = g.get_ind_col_col(col2,col1);
	    int Sum_Y_edge(0);
	    int X_node(0);

	    //X_col_row   is the node taken in the solution ?
	    if(sol[col2] == row2){	X_node = 1;	}

	    //Sum_Y_edge
	    //->upper_part
	    for(int ind_coln(nb_pred_col - 1); ind_coln > ind_col1; --ind_coln){
	        int coln(g.get_pred_col(col2,row2,ind_coln));
	        if(sol[coln] == row0){
	            int ind_col2(g.get_ind_col_col(coln,col2));
	            if( dp.get_arc_out(coln,row0,ind_col2) == row2){
	                Sum_Y_edge=1;
	                ind_coln = ind_col1;
	    }}}
	    //->col_part
	    if(Sum_Y_edge == 0){
	        for(int ind_rown(0); ind_rown < nb_pred_row; ++ind_rown){
	            int rown(g.get_pred_row(col2,row2,ind_rown));
	            if(sol[col1] == rown){
	                int ind_col2(g.get_ind_col_col(col1,col2));
	                if( dp.get_arc_out(col1,rown,ind_col2) == row2){
	                    Sum_Y_edge=1;
	                    ind_rown = nb_pred_row;
	    }}}}
	    //->lower_part
	    if(Sum_Y_edge == 0){
	        for(int ind_coln(ind_col1 - 1); ind_coln >= 0; --ind_coln){
	            int coln(g.get_pred_col(col2,row2,ind_coln));
	            if(sol[coln] == rowl){
	                int ind_col2(g.get_ind_col_col(coln,col2));
	                if( dp.get_arc_out(coln,rowl,ind_col2) == row2){
	                    Sum_Y_edge=1;
	                    ind_coln = -1;
	    }}}}
	    return(X_node - Sum_Y_edge);
	};


	/**
	 * return the value of the X_{col2,row2} - SUM Y_{col1,row1,col2,row2} row / node constraint.
	 */
	inline int is_brk_cst_row_node(int row1, int col2, int row2, vector<int> & sol){
	    int nb_pred_col(g.get_nb_pred_col(col2,row2));
	    int nb_pred_row(g.get_nb_pred_row(col2,row2));
	    int col0(g.get_pred_col(col2,row2,0));
	    int coll(g.get_pred_col(col2,row2,nb_pred_col - 1));
	    int ind_row1 = g.get_ind_row_row(row2,row1);
	    int Sum_Y_edge(0);
	    int X_node(0);

	    //X_col_row   is the node taken in the solution ?
	    if(sol[col2] == row2){	X_node = 1;	}

	    //Sum_Y_edge
	    //-> upper_part
	    for(int ind_rown(0); ind_rown < ind_row1; ++ind_rown){
	        int rown(g.get_pred_row(col2,row2,ind_rown));
	        if(sol[coll] == rown){
	            int ind_col2(g.get_ind_col_col(coll,col2));
	            if( dp.get_arc_out(coll,rown,ind_col2) == row2){
	                Sum_Y_edge=1;
	                ind_rown = ind_row1;
	    }}}
	    //-> row_part
	    if(Sum_Y_edge == 0){
	        for(int ind_coln(0); ind_coln < nb_pred_col; ++ind_coln) {
	            int coln(g.get_pred_col(col2,row2,ind_coln));
	            if(sol[coln] == row1){
	                int ind_col2(g.get_ind_col_col(coln,col2));
	                if( dp.get_arc_out(coln,row1,ind_col2) == row2){
	                    Sum_Y_edge=1;
	                    ind_coln = nb_pred_col;
	    }}}}
	    //->lower_part
	    if(Sum_Y_edge == 0) {
	        for(int ind_rown(ind_row1 + 1); ind_rown < nb_pred_row; ++ind_rown){
	            int rown(g.get_pred_row(col2,row2,ind_rown));
	            if(sol[col0] == rown) {
	                int ind_col2(g.get_ind_col_col(col0,col2));
	                if( dp.get_arc_out(col0,rown,ind_col2) == row2) {
	                    Sum_Y_edge=1;
	                    ind_rown = nb_pred_row;
	    }}}}
	    return(X_node - Sum_Y_edge);
	};

	/**
	 * return the value of the X_{col2,row2} - SUM Y_{col1,row1,col2,row2} col / node constraint.
	 */
	inline int check_cst_col_node(int col1, int col2, int row2, vector<int> & sol)
	{
	    int nb_pred_col(g.get_nb_pred_col(col2,row2));
	    int nb_pred_row(g.get_nb_pred_row(col2,row2));
	    int row0(g.get_pred_row(col2,row2,0));
	    int rowl(g.get_pred_row(col2,row2,nb_pred_row - 1));
	    int ind_col1 = g.get_ind_col_col(col2,col1);

	    int Sum_Y_edge(0);
	    int X_node(0);

	    //X_col_row   is the node taken in the solution ?
	    if(sol[col2] == row2)
	    {
	        X_node = 1;
	    }
	    //Sum_Y_edge
	    //->upper_part
	    for(int ind_coln(nb_pred_col - 1); ind_coln != ind_col1; --ind_coln)
	    {
	        int coln(g.get_pred_col(col2,row2,ind_coln));
	        if(sol[coln] == row0)
	        {
	            int ind_col2(g.get_ind_col_col(coln,col2));
	            if( dp.get_arc_out(coln,row0,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }
	    //->col_part
	    for(int ind_rown(0); ind_rown != nb_pred_row; ++ind_rown)
	    {
	        int rown(g.get_pred_row(col2,row2,ind_rown));
	        if(sol[col1] == rown)
	        {
	            int ind_col2(g.get_ind_col_col(col1,col2));
	            if( dp.get_arc_out(col1,rown,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }
	    //->lower_part
	    for(int ind_coln(ind_col1 - 1); ind_coln >= 0; --ind_coln)
	    {
	        int coln(g.get_pred_col(col2,row2,ind_coln));
	        if(sol[coln] == rowl)
	        {
	            int ind_col2(g.get_ind_col_col(coln,col2));
	            if( dp.get_arc_out(coln,rowl,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }

	    if(Sum_Y_edge > 1)
	    {
	        cout << "Fatal error in check_cst_col_node\n";
	        exit(0);
	    }

	    return(X_node - Sum_Y_edge);
	};

	/**
	 * return the value of the X_{col2,row2} - SUM Y_{col1,row1,col2,row2} row / node constraint.
	 */
	inline int check_cst_row_node(int row1, int col2, int row2, vector<int> & sol)
	{
	    int nb_pred_col(g.get_nb_pred_col(col2,row2));
	    int nb_pred_row(g.get_nb_pred_row(col2,row2));
	    int col0(g.get_pred_col(col2,row2,0));
	    int coll(g.get_pred_col(col2,row2,nb_pred_col - 1));
	    int ind_row1 = g.get_ind_row_row(row2,row1);

	    int Sum_Y_edge(0);
	    int X_node(0);

	    //X_col_row   is the node taken in the solution ?
	    if(sol[col2] == row2)
	    {
	        X_node = 1;
	    }
	    //Sum_Y_edge
	    //-> upper_part
	    for(int ind_rown(0); ind_rown != ind_row1; ++ind_rown)
	    {
	        int rown(g.get_pred_row(col2,row2,ind_rown));
	        if(sol[coll] == rown)
	        {
	            int ind_col2(g.get_ind_col_col(coll,col2));
	            if( dp.get_arc_out(coll,rown,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }
	    //-> row_part
	    for(int ind_coln(0); ind_coln != nb_pred_col; ++ind_coln)
	    {
	        int coln(g.get_pred_col(col2,row2,ind_coln));
	        if(sol[coln] == row1)
	        {
	            int ind_col2(g.get_ind_col_col(coln,col2));
	            if( dp.get_arc_out(coln,row1,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }
	    //->lower_part
	    for(int ind_rown(ind_row1 + 1); ind_rown != nb_pred_row; ++ind_rown)
	    {
	        int rown(g.get_pred_row(col2,row2,ind_rown));
	        if(sol[col0] == rown)
	        {
	            int ind_col2(g.get_ind_col_col(col0,col2));
	            if( dp.get_arc_out(col0,rown,ind_col2) == row2)
	                Sum_Y_edge++;
	        }
	    }

	    if(Sum_Y_edge > 1)
	    {
	        cout << "Fatal error in check_cst_col_node\n";
	        exit(0);
	    }

	    return(X_node - Sum_Y_edge);
	};

 public :

	/**
	 * Constructors : create a root problem.
	 */
 problem(graph & g1, dp_mat & dp1, lambda_mat & lb1)
   : size(g1.get_nb_col()),
	  up(g1.get_nb_col(), (g1.get_nb_row() - 1)),
	  lo(g1.get_nb_col(), 0),
	  best_solution(g1.get_nb_col(), -1),
	  ub(std::numeric_limits<float>::max()),
	  lb(-std::numeric_limits<float>::max()),
	  lb_father(-std::numeric_limits<float>::max()),
	  ub_father(std::numeric_limits<float>::max()),
	  status(INITIALIZED),
	  is_split(0),
	  solve_time(0),
	  iter(0),
	  solution(g1.get_nb_col(), -1),
	  g(g1),
	  dp(dp1),
	  lb_mat(lb1)
		
	{};

	/**
	 * Constructors: Build a sub-problem of problem p, using lo1 for lowerlimits and up1for upperlimits.
	 */
	problem(problem & p, vector<int> & lo1, vector<int> & up1):
		size(p.get_size()),
		up(up1),
		lo(lo1),
		best_solution(p.get_graph().get_nb_col(), -1),
		ub(std::numeric_limits<float>::max()),
		lb(p.get_lb()),
		lb_father(p.get_lb()),
		ub_father(p.get_ub()),
		status(INITIALIZED),
		is_split(0),
		solve_time(0),
		iter(0),
		solution(p.get_graph().get_nb_col(), -1),
		g(p.get_graph()),
		dp(p.get_dp_mat_apurva()),
		lb_mat(p.get_lambda_mat())
	{};



	/**
	 * Accessors
	 */

	/**
	 * Return the Lambda coeficients.
	 */
	inline lambda_mat & get_lambda_mat(){return lb_mat;};
	/**
	 * Return the Contact Map alignment graph.
	 */
	inline graph & get_graph(){return g;};
	/**
	 * Return the Dynamic programming object.
	 */
	inline dp_mat & get_dp_mat_apurva(){return dp;};

	/**
	 * Methods
	 */


	/**
	 * Being given a lower and an upper limits, create the corresponding sub-problem.
	 */
	problem * create_subproblem(vector<int> & lo1, vector<int> & up1)
	{
		return( new problem((*this), lo1, up1));
	};
	/**
	 * This function split a problem into two subproblem. In fact it generate the two corresponding sets of upper and lower limits.
	 */
	void split(vector<int> & lo1, vector<int> & up1, vector<int> & lo2, vector<int> & up2)
	{
	    int best_col(-1), best_row(-1), min_area(0), max_area(0);
	    int nb_col(g.get_nb_col());
	    int nb_row(g.get_nb_row());

	    int black[nb_col][nb_row];
	    int white[nb_col][nb_row];

	    /*
	    for(int col(0); col != nb_col; ++col)
	    {
	        for(int row(0); row != nb_row; ++row)
	        {
	            black[col][row] = 0;
	            white[col][row] = 0;
	        }
	    }
	    */

	    /*****************************************
	    * Step 1 - find the best splitting point *
	    *****************************************/

	    //Step 1.1 - Filling black values
	    for(int row(nb_row -1); row >= 0; --row)
	    {
	        if(row > up[0])
	        {
	            black[0][row] = 0;
	        }
	        else
	        {
	            black[0][row] = up[0] - row;
	        }
	    }
	    for(int col(1); col != nb_col; ++col)
	    {
	        for(int row(nb_row - 1); row >= 0; --row)
	        {
	            if(row > up[col])
	            {
	                black[col][row] = 0;
	            }
	            else
	            {
	                black[col][row] = (up[col] - row) + (black[col-1][row] + 1);
	            }
	        }
	    }

	    //Step 1.2 - filling white
	    for(int row(0); row < nb_row; ++row)
	    {
	        if(row < lo[nb_col-1])
	        {
	            white[nb_col-1][row] = 0;
	        }
	        else
	        {
	            white[nb_col-1][row] = row - lo[nb_col-1] + 1;
	        }
	    }
	    for(int col(nb_col-2); col >= 0; --col)
	    {
	        for(int row(0); row < nb_row; ++row)
	        {
	            if(row < lo[col])
	            {
	                white[col][row] = 0;
	            }
	            else
	            {
	                white[col][row] = (row - lo[col] + 1) + white[col+1][row];
	            }
	        }
	    }

	    //step 1.3 - finding best splitting point, maximising the minimum of black and white area
	    for(int col(0); col != nb_col; ++col)
	    {
	        for(int row(lo[col]); row <= up[col]; ++row)
	        {
	            if(MIN(black[col][row], white[col][row]) > min_area)
	            {
	                best_col = col;
	                best_row = row;
	                min_area = MIN(black[col][row], white[col][row]);
	                max_area = MAX(black[col][row], white[col][row]);
	            }
	            else if(MIN(black[col][row], white[col][row]) == min_area)
	            {
	                if(MAX(black[col][row], white[col][row]) > max_area)
	                {
	                    best_col = col;
	                    best_row = row;
	                    min_area = MIN(black[col][row], white[col][row]);
	                    max_area = MAX(black[col][row], white[col][row]);
	                }
	            }
	        }
	    }

	    if(best_col == -1 || best_row == -1 || min_area==0)
	        //The problem cannot be splitted anymore
	        return;

	    /*****************************************************************
	    * Step 2 - Computing the borders of white and black sub-problems *
	    *****************************************************************/

	    //Step 2.1 - Black sub-problem
	    for(int col(0); col != nb_col; ++col)
	    {
	        //lower_limits don't change
	        lo2[col] = lo[col];

	        //but upper do
	        if(col < best_col && up[col] > best_row -1)
	            up2[col] = best_row -1;
	        else if (col == best_col && up[col] > best_row)
	            up2[col] = best_row;
	        else
	            up2[col] = up[col];
	    }

	    //Step 2.2 - White sub-problem
	    for(int col(0); col != nb_col; ++col)
	    {
	        //upper_limits don't change
	        up1[col] = up[col];

	        //but lower do
	        if(col >= best_col && lo[col] < best_row)
	            lo1[col] = best_row;
	        else
	            lo1[col] = lo[col];
	    }

	    is_split = 1;
	    return;
	}
};

#endif

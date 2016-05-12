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

/**********************************************************
 *
 * A data-structure that compute the dynamic programming
 * of the Lagrangian relaxation scheme for CMO
 *
 * v3: - cleaner C++ without pointers,
 *
 **********************************************************/

#ifndef DP_MAT_APURVA_1
#define DP_MAT_APURVA_1

#include <vector>
#include <algorithm>

using namespace std;

/**
* DP_Mat_Apurva.
* Dynamic Programming used by the A_purva model for Contact Map Overlap Maximization Problem (CMO).
*/
template <class graph, class lambda_matrix> class dp_mat_apurva
{
    protected :

	graph & g;
    int nb_col;
    int nb_row;

    /**
    * For each node N_{col_row} and each next column, indicates chosen next row
    * ie, gives all activated outgoing edge.
    */
    vector<vector<vector<int > > > dp_arc_out_col;

    /**
    * 2D table used to compute by dynamic programming the best set of outgoing edges.
    * Contains values of outgoing edges sets
    */
    vector<vector<float> > dp_arc;

    /**
    * 2D table used to compute by dynamic programming the best set of outgoing edges.
    * Contains moves made to obtain values in dp_arc.
    */
    vector<vector<int> > arc_from;

    /**
    * 2D table used to compute by dynamic programming the best set of nodes.
    * Contains values of path made in DP_score.
    */
    vector<vector<float> > dp;

    /**
    * 2D table used to compute by dynamic programming the best set of nodes.
    * Contains score of each node, based on there coeficient and best outgoing edge value.
    */
    vector<vector<float> > dp_score;

    /**
    * 2D table used to compute by dynamic programming the best set of nodes.
    * Contain moves made to obtain values in dp_score.
    */
    vector<vector<int> > dp_from;

    public :

        /**
        * Constructors
        */
        dp_mat_apurva(graph & pg):
        	g(pg),
        	nb_col(g.get_nb_col()),
        	nb_row(g.get_nb_row())
            {
        	int max_size(max(nb_col,nb_row)+2);
                dp_arc.resize(max_size);
                arc_from.resize(max_size);
                for(int i(0); i<max_size;++i){
                    dp_arc[i].resize(max_size);
                    std::fill( dp_arc[i].begin(), dp_arc[i].end(), 0. );
                    arc_from[i].resize(max_size);
                    std::fill( arc_from[i].begin(), arc_from[i].end(), 0 );
                }
                std::fill( arc_from[0].begin(), arc_from[0].end(), -1 );
                dp_arc_out_col.resize(nb_col);
                for (int i(0); i != nb_col; ++i){
                    dp_arc_out_col[i].resize(nb_row);
                    for (int j(0); j != nb_row; ++j) {
                        dp_arc_out_col[i][j].resize(g.get_nb_next_col(i,j));
                        std::fill(dp_arc_out_col[i][j].begin(), dp_arc_out_col[i][j].end(), -1 );
                }}
                dp.resize(nb_col);
                dp_score.resize(nb_col);
                dp_from.resize(nb_col);
                for (int i(0); i != nb_col; ++i){
                    dp[i].resize(nb_row);
                    std::fill(dp[i].begin(), dp[i].end(), 0.);
                    dp_score[i].resize(nb_row);
                    std::fill(dp_score[i].begin(), dp_score[i].end(), 0.);
                    dp_from[i].resize(nb_row);
                    std::fill(dp_from[i].begin(), dp_from[i].end(), 0);
        }};

        /**
        * Destructor
        */
        ~dp_mat_apurva()
        {;};

        /**
        * Methods
        */

        /**
        * Fill the dp_score table, ie compute for each node, the value of outgoing edges set.
        */
        inline void fill(lambda_matrix & lb_mat, vector<int> & lo, vector<int> & up){
            vector<int> & nb_next_col(g.get_nb_next_col());
            vector<int> & nb_next_row(g.get_nb_next_row());
            vector<vector<int> > & next_col(g.get_next_col());
            vector<vector<int> > & next_row(g.get_next_row());
            vector<vector<int> > & node_to_ind(g.get_node_to_ind());
            vector<float> & coef_lambda_node(lb_mat.get_coef_lambda_node());
            vector<vector<float> > & coef_lambda_edge(lb_mat.get_coef_lambda_edge());
            vector<vector<bool> > & lambda_modified_nodes(lb_mat.get_lambda_modified_nodes());

            int i_nb_next_col, i_nb_next_row, ind_node1;
            float score;

            for(int col1(0); col1 != nb_col; ++col1){
            	// optimization : dont loop over every cell
            	for (int row1(lo[col1]); row1 <= up[col1]; ++row1){
                    //if col1.row1 is a valid node
                    ind_node1 = node_to_ind[col1][row1];
                    //  if(lo[col1] <= row1 && up[col1] >= row1 && ind_node1 >= 0)
                    if( ind_node1 >= 0){
                        if(lambda_modified_nodes[col1][row1]){
                            //We need to recompute the score of node col1.row1
                            //Score of node col1,row1   (in apurva, S_col1.row1 = 0.)
                            score = 0.;  // should be g.get_node_coef(col1,row1) in general case
                            i_nb_next_col = nb_next_col[col1];
                            i_nb_next_row = nb_next_row[row1];
                            //adding best sum of outgoing lambda-weighted edges
                            if(i_nb_next_col >= 1 && i_nb_next_row >=1){
                                score += value_arcs_out(i_nb_next_col, i_nb_next_row, next_col[col1], next_row[row1], coef_lambda_edge[ind_node1]);
                            }
                            //adding sum of lambda_node_row and sum of lambda_node_col, for node col1.row1, and all pred col, and all pred row
                            score -= coef_lambda_node[ind_node1];
                            dp_score[col1][row1] = score;
                            //Since score has been recomputed, setting node in order not to recompute it
                            lambda_modified_nodes[col1][row1] = 0;
                    }}
                    else  //node should not be taken
                        dp_score[col1][row1] = 0.;
        }}};

        /**
        * Find the node set having the best outgoing edges values
        */
        inline float solve(vector<int> & sol, vector<int> & lo, vector<int> & up){
            int nb_col(g.get_nb_col());
            int nb_row(g.get_nb_row());
            float horiz, diag, vert;
            vector<vector<int> > & node_to_ind(g.get_node_to_ind());

            // First node, col0.row0
            if(dp_score[0][0] < 0. && lo[0] <= 0 && up[0] >= 0 && node_to_ind[0][0] >= 0){
                dp[0][0] = dp_score[0][0];
                dp_from[0][0] = 1;
            }
            else{
                dp[0][0] = 0.;
                dp_from[0][0] = 0;
            }

            // First row
            for(int col(1); col != nb_col; ++col){
                horiz = dp[col-1][0];
                diag = dp_score[col][0];
                if(diag <= horiz && lo[col] <= 0 && up[col] >= 0 && node_to_ind[col][0] >= 0){
                    dp[col][0] = diag;
                    dp_from[col][0] = 1;
                }
                else{
                    dp[col][0] = horiz;
                    dp_from[col][0] = 0;
            }}

            // First col
            for(int row(1); row != nb_row; ++row){
                vert = dp[0][row-1];
                diag = dp_score[0][row];
                if(diag <= vert && lo[0] <= row && up[0] >= row && node_to_ind[0][row] >= 0){
                    dp[0][row] = diag;
                    dp_from[0][row] = 1;
                }
                else{
                    dp[0][row] = vert;
                    dp_from[0][row] = -1;
            }}

            // Dynamic programming
            for(int col(1); col != nb_col; ++col){
                for(int row(1); row != nb_row; ++row){
                    horiz = dp[col-1][row];
                    vert = dp[col][row-1];
                    diag = dp[col-1][row-1] + dp_score[col][row];

                    if (vert < horiz){
                        dp[col][row] = vert;
                        dp_from[col][row] = -1;
                    }
                    else{
                        dp[col][row] = horiz;
                        dp_from[col][row] = 0;
                    }

                    if(diag <= dp[col][row] && lo[col] <= row && up[col] >= row && node_to_ind[col][row] >= 0){
                        dp[col][row] = diag;
                        dp_from[col][row] = 1;
            }}}

            //clear sol
            for(int i(0); i != nb_col; ++i)
                sol[i] = -1;

            //save sol
            int row(nb_row - 1), col(nb_col - 1), from;
            while(row >= 0 && col >= 0){
                from = dp_from[col][row];
                if(from == -1)
                    --row;
                else if(from == 0){
                    sol[col] = -1;
                    --col;
                }
                else{
                    sol[col] = row;
                    --col;
                    --row;
            }}
            return( dp[nb_col - 1][nb_row - 1] );
        };

        /**
        * For a given node N_{col1,row1} and a given next column (define by a next_col indice ind), return
        * the chosen row2, corresponding to the activated edge E_{col1,row1,col2,row2}.
        */
        inline int get_arc_out(int col1, int row1, int ind){ return dp_arc_out_col[col1][row1][ind]; };

        /**
        * For a given node, find the best value of the best outgoing edges set.
        */
        inline float value_arcs_out(int nb_next_col, int nb_next_row, vector<int> & next_col, vector<int> & next_row, vector<float> & coef_lambda_edge){
            int ind_col2, ind_row2;
            float value, vert, diag;

            //Main dynamic programming loop
            for(ind_col2 = 0; ind_col2 != nb_next_col; ++ind_col2){
                //col2 = next_col[ind_col2];
                //For each node col2,row2, col2 in next_col(col1), row2 in next_row(row1)
                for (ind_row2 = 0; ind_row2 != nb_next_row; ++ind_row2){
                    // -> horizontal move
                    value = dp_arc[ind_col2][ind_row2+1];
                    // -> vertical move
                    vert = dp_arc[ind_col2+1][ind_row2];
                    if (vert < value)
                        value = vert;
                    // -> diagonal move, if col1,row1,col2,row2 is a valid edge
                    //if(row2 <= up[col2] && row2 >= lo[col2] && node_to_ind[col2][row2] >= 0)
                    diag = dp_arc[ind_col2][ind_row2] + coef_lambda_edge[ind_col2*nb_next_row + ind_row2];
                    if(diag <= value)
                        value = diag;
                    dp_arc[ind_col2+1][ind_row2+1] = value;
            }}
            return(dp_arc[nb_next_col][nb_next_row]);
        };

        /**
        * For a given node, find the best value of the best outgoing edges set, and fill dp_arc_out_col
        */
        inline void calc_arcs_out(int col1, int row1, lambda_matrix & lb_mat, vector<int> & lo, vector<int> & up){
            float value, vert, diag;
            int col2, row2, from, move;

            vector<vector<float> > & coef_lambda_edge = lb_mat.get_coef_lambda_edge();
            int ind_node1 = g.get_ind_from_node(col1,row1);
            int nb_next_col = g.get_nb_next_col(col1, row1);
            int nb_next_row = g.get_nb_next_row(col1, row1);

            //Main dynamic programming loop same as in the upper function
            for(int ind_col2(0); ind_col2 != nb_next_col; ++ind_col2) {
                col2 = g.get_next_col(col1,row1,ind_col2);
                for (int ind_row2(0); ind_row2 != nb_next_row; ++ind_row2){
                    row2 = g.get_next_row(col1,row1,ind_row2);
                    value = dp_arc[ind_col2][ind_row2+1];
                    move = 0;
                    vert = dp_arc[ind_col2+1][ind_row2];
                    if (vert < value){
                        value = vert; move = -1;
                    }
                    if(row2 <= up[col2] && row2 >= lo[col2] && g.is_a_node(col2,row2)){
                        diag = dp_arc[ind_col2][ind_row2] + coef_lambda_edge[ind_node1][ind_col2*nb_next_row + ind_row2];
                        if(diag <= value){	value = diag; move = 1;}
                    }
                    dp_arc[ind_col2+1][ind_row2+1] = value;
                    arc_from[ind_col2+1][ind_row2+1] = move;
            }}

            /*
            * Retrieve solution in dp_arc_out
            * Backward dynamic programming
            */
            int j(nb_next_row);
            row2 = g.get_next_row(col1, row1, j-1);
            for(int i(nb_next_col); i != 0; --i){
                from = arc_from[i][j];
                while(from == -1){
                    j--;
                    from = arc_from[i][j];
                }
                if (from == 0){
                    dp_arc_out_col[col1][row1][i-1] = -1;
                }
                else{
                    row2 = g.get_next_row(col1, row1, j-1);
                    dp_arc_out_col[col1][row1][i-1] = row2;
                    j--;
        }}};
};


#endif

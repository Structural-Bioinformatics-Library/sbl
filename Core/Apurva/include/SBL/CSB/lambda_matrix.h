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
 * A data-structure that handle the lambda coefficients
 * of the Lagrangian relaxation scheme for CMO
 *
 * v3: - cleaner C++ without pointers,
 *     - also remove old constants
 *
 **********************************************************/

#ifndef LAMBDA_MATRIX_
#define LAMBDA_MATRIX_

#include <vector>
#include <algorithm>

using namespace std;


#define MAX(x,y) ((x<y)?y:x)


/**
* Lambda_Mat_Apurva Class.
* Contain the lambda coeficients of the lagrangian relaxation of the A_purva model.
*/

template <class graph> class lambda_matrix
{
    protected:
        /**
        * The Contact Map Alignment graph
        */
        graph & g;

        //Lambda_multiplier for each king of relaxed constraints

        /**
        * Lambda coeficients for relaxed column/node constraints
        */
        vector<vector<float> > lambda_node_col;

        /**
        * Lambda coeficients for relaxed row/node constraints
        */
        vector<vector<float> > lambda_node_row;

        /**
        * Lambda modified coeficients for nodes
        */
        vector<float> coef_lambda_node;

        /**
        * Lambda modified coeficients for edges
        */
        vector<vector<float> > coef_lambda_edge;

        /**
        * Non-Zero components of the subgradient vector for lambda column/node
        */
        vector<vector<int> >nz_sgv_c;

        /**
        * Number of non-zero components of the subgradient vector for lambda column/node
        */
        int nz_c;

        /**
        * Non-Zero components of the subgradient vector for lambda row/node
        */
        vector<vector<int> >nz_sgv_r;

        /**
        * Number of non-zero components of the subgradient vector for lambda row/node
        */
        int nz_r;

        /**
        * Table recording which nodes were modified during last sgd iteration,
        * in order not to recompute the weight of all nodes...
        */
        vector<vector<bool> > lambda_modified_nodes;

    public:

        /**
        * Constructors
        */
        lambda_matrix(graph & g1):
            g(g1)
            {
                int nb_col(g1.get_nb_col());
                int nb_row(g1.get_nb_row());
                int nb_node(g1.get_nb_node());
                int size;
                int col1, row1, col2, row2;
                int nb_next_col, nb_next_row;
                int edge1, edge2, value;

                lambda_node_col.resize(nb_col);
                lambda_node_row.resize(nb_row);
                for(int col(0); col != nb_col; ++col){
                    lambda_node_col[col].resize(nb_node);
                    fill(lambda_node_col[col].begin(), lambda_node_col[col].end(), 0.);
                }
                for(int row(0); row != nb_row; ++row){
                    lambda_node_row[row].resize(nb_node);
                    fill( lambda_node_row[row].begin(), lambda_node_row[row].end(), 0.);
                }
                coef_lambda_node.resize(nb_node);
                fill(coef_lambda_node.begin(), coef_lambda_node.end(), 0.);
                coef_lambda_edge.resize(nb_node);
                for(int node(0);node != nb_node; ++node){
                    g1.get_node_from_ind(node, col1, row1);
                    nb_next_col = g1.get_nb_next_col(col1, row1);
                    nb_next_row = g1.get_nb_next_row(col1, row1);
                    size = nb_next_col * nb_next_row;
                    if(size > 0){
                        coef_lambda_edge[node].resize(size);
                        for(int ncol(0); ncol < nb_next_col; ncol++){
                            col2 = g1.get_next_col(col1, row1, ncol);
                            edge1 = g1.get_edge_col(col1, col2);
                            for(int nrow(0); nrow < nb_next_row; nrow++){
                                row2 = g1.get_next_row(col1, row1, nrow);
                                edge2 = g1.get_edge_row(row1,row2);
                                value = MIN(edge1,edge2);
                                coef_lambda_edge[node][ncol*nb_next_row + nrow] = -value;
                }}}}

                nz_sgv_c.clear();
                nz_c = 0;

                nz_sgv_r.clear();
                nz_r = 0;

                lambda_modified_nodes.resize(nb_col);
                for(int col(0); col < nb_col; ++col){
                    lambda_modified_nodes[col].resize(nb_row);
                    fill( lambda_modified_nodes[col].begin(), lambda_modified_nodes[col].end(), true );
                }
            };


        /**
        * Accessors
        */

        /**
        * Return the lambda coeficients for the relaxed constraint between column col1 and node N_{col2,row2}.
        */
        inline float get_node_col(int col1, int col2, int row2){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            return(lambda_node_col[col1][ind_node2]);
        };
        /**
        * Return the lambda coeficients for the relaxed constraint between row row1 and node N_{col2,row2}.
        */
        inline float get_node_row(int row1, int col2, int row2){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            return(lambda_node_row[row1][ind_node2]);
        };

        /**
        * Modificators
        */

        inline void clear_lambda(){
            int nb_col(g.get_nb_col());
            int nb_row(g.get_nb_row());
            int nb_node(g.get_nb_node());
            int size;
            int col1, row1, col2, row2;
            float value, edge1, edge2;
            size_t nb_next_col, nb_next_row;

            for(int col(0); col != nb_col; ++col){
                fill( lambda_node_col[col].begin(), lambda_node_col[col].end(), 0. );
            }
            for(int row(0); row != nb_row; ++row){
                fill( lambda_node_row[row].begin(), lambda_node_row[row].end(), 0. );
            }
            fill(coef_lambda_node.begin(), coef_lambda_node.end(), 0. );
            for(int node(0);node != nb_node; ++node){
                g.get_node_from_ind(node, col1, row1);
                nb_next_row = g.get_nb_next_row(col1, row1);
                nb_next_col = g.get_nb_next_col(col1, row1);
                size = nb_next_col*nb_next_row;
                if(size > 0){
                	for(int ncol(0); ncol < nb_next_col; ncol++){
                		col2 = g.get_next_col(col1, row1, ncol);
                		edge1 = g.get_edge_col(col1, col2);
                		for(int nrow(0); nrow < nb_next_row; nrow++){
                			row2 = g.get_next_row(col1, row1, nrow);
                			edge2 = g.get_edge_row(row1,row2);
                			value = MIN(edge1,edge2);
                			coef_lambda_edge[node][ncol*nb_next_row + nrow] = -value;
        }}}}};
        
        
        /**
        * Prohibit edges going out of lower and upper limits, by giving them very large penalty
        */
        inline void prohibit(graph &g, vector<int> & lo, vector<int> & up){
            int nb_col(g.get_nb_col());
            int nb_row(g.get_nb_row());

            //prohibit edge out of lower and upper limit
            for(int col1(0); col1 != nb_col; ++col1){
                for(int row1(0); row1 != nb_row; ++row1){
                    //all node need to be recomputed
                    lambda_modified_nodes[col1][row1] = 1;
                    int ind_node1(g.get_ind_from_node(col1,row1));
                    if(ind_node1>=0){
                        int nb_next_col(g.get_nb_next_col(col1,row1));
                        int nb_next_row(g.get_nb_next_row(col1,row1));
                        if(nb_next_col >= 1 && nb_next_row >= 1) {
                            for(int ind_col2(0); ind_col2 != nb_next_col; ++ind_col2){
                                int col2(g.get_next_col(col1,row1,ind_col2));
                                for(int ind_row2(0); ind_row2 != nb_next_row; ++ind_row2){
                                    int row2(g.get_next_row(col1,row1,ind_row2));
                                    if(row2 < lo[col2] || row2 > up[col2] || g.get_ind_from_node(col2,row2)<0){
                                        coef_lambda_edge[ind_node1][ind_col2 * nb_next_row + ind_row2] += 1000.;
        }}}}}}}};

        /**
        * Allow edges forbidden by function prohibit, by removing penalty
        */
        inline void allow(vector<int> & lo, vector<int> & up){
            int nb_col(g.get_nb_col());
            int nb_row(g.get_nb_row());
            //prohibit edge out of lower and upper limit
            for(int col1(0); col1 != nb_col; ++col1){
                for(int row1(0); row1 != nb_row; ++row1){
                    int ind_node1(g.get_ind_from_node(col1,row1));
                    if(ind_node1>=0){
                        int nb_next_col(g.get_nb_next_col(col1,row1));
                        int nb_next_row(g.get_nb_next_row(col1,row1));
                        if(nb_next_col >= 1 && nb_next_row >= 1){
                            for(int ind_col2(0); ind_col2 != nb_next_col; ++ind_col2){
                                int col2(g.get_next_col(col1,row1,ind_col2));
                                for(int ind_row2(0); ind_row2 != nb_next_row; ++ind_row2){
                                    int row2(g.get_next_row(col1,row1,ind_row2));
                                    if(row2 < lo[col2] || row2 > up[col2] || g.get_ind_from_node(col2,row2)<0){
                                        coef_lambda_edge[ind_node1][ind_col2 * nb_next_row + ind_row2] -= 1000.;
        }}}}}}}};

        /**
        * update lambda coeficients for constraint col1 / node N_{col2,row2}.
        * add step value to lambda coeficient.
        * This function also update the lambda modified coeficients for node and edges.
        */
        inline void add_node_col(int col1, int col2, int row2, float step){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            //update lambda value
            lambda_node_col[col1][ind_node2] += step;
            //update node modifier
            coef_lambda_node[ind_node2] += step;
            //update edge modifiers
            int nb_pred_row = g.get_nb_pred_row(col2,row2);
            int nb_pred_col = g.get_nb_pred_col(col2,row2);
            int ind_col1 = g.get_ind_col_col(col2,col1);
            //->up apurva part
            int row0 = g.get_pred_row(col2,row2,0);
            for(int ind_col0(nb_pred_col - 1); ind_col0 != ind_col1; --ind_col0){
                int col0 = g.get_pred_col(col2, row2, ind_col0);
                int ind_node0 = g.get_ind_from_node(col0,row0);
                if(ind_node0 >= 0){
                    int nb_next_row = g.get_nb_next_row(col0,row0);
                    int ind_col2 = g.get_ind_col_col(col0, col2);
                    int ind_row2 = g.get_ind_row_row(row0, row2);
                    if(ind_row2 == -1 || ind_col2 == -1){
                        cout << "Fatal error in lambda add_node_col\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node0][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col0][row0] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
            }}
            //->col part
            for(int ind_row1(0); ind_row1 != nb_pred_row; ++ind_row1){
                int row1 = g.get_pred_row(col2,row2,ind_row1);
                int ind_node1 = g.get_ind_from_node(col1,row1);
                if(ind_node1 >= 0){
                    int nb_next_row = g.get_nb_next_row(col1,row1);
                    int ind_col2 = g.get_ind_col_col(col1, col2);
                    int ind_row2 = g.get_ind_row_row(row1, row2);
                    if(ind_row2 == -1 || ind_col2 == -1){
                        cout << "Fatal error in lambda add_node_col\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node1][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col1][row1] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
            }}
            //->lo apurva part
            row0 = g.get_pred_row(col2,row2,nb_pred_row - 1);
            for(int ind_col0(0); ind_col0 != ind_col1; ++ind_col0){
                int col0 = g.get_pred_col(col2, row2, ind_col0);
                int ind_node0 = g.get_ind_from_node(col0,row0);
                if(ind_node0 >= 0){
                    int nb_next_row = g.get_nb_next_row(col0,row0);
                    int ind_col2 = g.get_ind_col_col(col0, col2);
                    int ind_row2 = g.get_ind_row_row(row0, row2);
                    if(ind_row2 == -1 || ind_col2 == -1){
                        cout << "Fatal error in lambda add_node_col\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node0][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col0][row0] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
        }}};

        /**
        * update lambda coeficients for constraint row1 / node N_{col2,row2}.
        * add step value to lambda coeficient.
        * This function also update the lambda modified coeficients for node and edges.
        */
        inline void add_node_row(int row1, int col2, int row2, float step){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            //update lambda value
            lambda_node_row[row1][ind_node2] += step;
            //update node modifier
            coef_lambda_node[ind_node2] += step;
            //update edge modifiers
            int nb_pred_row = g.get_nb_pred_row(col2,row2);
            int nb_pred_col = g.get_nb_pred_col(col2,row2);
            int ind_row1 = g.get_ind_row_row(row2,row1);
            //->up apurva part
            int col0 = g.get_pred_col(col2,row2,nb_pred_col - 1);
            for(int ind_row0(0); ind_row0 != ind_row1; ++ind_row0){
                int row0 = g.get_pred_row(col2, row2, ind_row0);
                int ind_node0 = g.get_ind_from_node(col0,row0);
                if(ind_node0 >= 0){
                    int nb_next_row = g.get_nb_next_row(col0,row0);
                    int ind_col2 = g.get_ind_col_col(col0, col2);
                    int ind_row2 = g.get_ind_row_row(row0, row2);
                    if(ind_row2 == -1 || ind_col2 == -1) {
                        cout << "Fatal error in lambda add_node_row\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node0][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col0][row0] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
            }}
            // -> row part
            for(int ind_col1(0); ind_col1 != nb_pred_col; ++ind_col1){
                int col1 = g.get_pred_col(col2,row2,ind_col1);
                int ind_node1 = g.get_ind_from_node(col1,row1);
                if(ind_node1 >= 0){
                    int nb_next_row = g.get_nb_next_row(col1,row1);
                    int ind_col2 = g.get_ind_col_col(col1, col2);
                    int ind_row2 = g.get_ind_row_row(row1, row2);
                    if(ind_row2 == -1 || ind_col2 == -1){
                        cout << "Fatal error in lambda add_node_row\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node1][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col1][row1] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
            }}
            //->lo apurva part
            col0 = g.get_pred_col(col2,row2,0);
            for(int ind_row0(nb_pred_row - 1); ind_row0 != ind_row1; --ind_row0){
                int row0 = g.get_pred_row(col2, row2, ind_row0);
                int ind_node0 = g.get_ind_from_node(col0,row0);
                if(ind_node0 >= 0) {
                    int nb_next_row = g.get_nb_next_row(col0,row0);
                    int ind_col2 = g.get_ind_col_col(col0, col2);
                    int ind_row2 = g.get_ind_row_row(row0, row2);
                    if(ind_row2 == -1 || ind_col2 == -1) {
                        cout << "Fatal error in lambda add_node_row\n";
                        exit(0);
                    }
                    coef_lambda_edge[ind_node0][ind_col2 * nb_next_row + ind_row2] += step;
                    lambda_modified_nodes[col0][row0] = 1;
                    lambda_modified_nodes[col2][row2] = 1;
        }}};

        /**
        * Same as add_node_col, but for substracting the step value.
        * It modified the step value to avoid negative lambda (lambda are in R+)
        */
        inline void sub_node_col(int col1, int col2, int row2, float step){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            float my_step(step);
            //Fix step value to avoid negative lagrangian multiplicator
            if(lambda_node_col[col1][ind_node2] - step <= 0.)
                my_step = lambda_node_col[col1][ind_node2];
            add_node_col(col1,col2,row2, -my_step);
        };

        /**
        * Same as add_node_row, but for substracting the step value.
        * It modified the step value to avoid negative lambda (lambda are in R+)
        */
        inline void sub_node_row(int row1, int col2, int row2, float step){
            int ind_node2 = g.get_ind_from_node(col2,row2);
            float my_step(step);
            //Fix step value to avoid negative lagrangian multiplicator
            if(lambda_node_row[row1][ind_node2] - step <= 0.)
                my_step = lambda_node_row[row1][ind_node2];
            add_node_row(row1,col2,row2, -my_step);
        };

        /**
        * This should be forbidden !!!! But it allows much faster computation ^^;
        */

        inline vector<vector<float> > & get_lnc(){    return(lambda_node_col);};

        inline vector<vector<float> > & get_lnr(){    return(lambda_node_row);};

        inline vector<float> & get_coef_lambda_node(){    return(coef_lambda_node);};

        inline vector<vector<float> > & get_coef_lambda_edge(){    return(coef_lambda_edge); };
      
        inline vector<vector<int> > & get_nz_sgv_c(){    return(nz_sgv_c); };

        inline vector<vector<int> > & get_nz_sgv_r(){    return(nz_sgv_r); };

        inline int get_nz_c(){    return(nz_c); };

        inline int get_nz_r(){    return(nz_r); };

        inline void set_nz_c(int value){    nz_c = value; };

        inline void set_nz_r(int value){    nz_r = value; };

        inline vector<vector<bool> > & get_lambda_modified_nodes(){ return(lambda_modified_nodes);};
};
#endif

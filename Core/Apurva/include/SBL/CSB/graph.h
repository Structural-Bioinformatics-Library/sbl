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
 * A data-structure that handle the alignment graph
 * of two contact maps
 *
 * v3: - cleaner C++ without pointers
 *     - single pass for computing neighbours
 *     - note that it is still O(V^4) while O(E^2) is possible
 *
 **********************************************************/


#ifndef GRAPH_APURVA_
#define GRAPH_APURVA_

#include <vector>
#include <algorithm>
using namespace std;

#define MIN(x,y) ((x<y)?x:y)

class graph
{
protected :

	int nb_node;

	vector<vector<int> > node_to_ind;
	vector<vector<int> > ind_to_node;

	vector<vector<int> > & edge_col;
	vector<vector<int> > & edge_row;
	/**
	 * Number of columns.
	 */
	int nb_col;

	/**
	 * Number of rows.
	 */
	int nb_row;

	// neighbourhood
	vector<int> nb_next_col;
	vector<int> nb_next_row;
	vector<int> nb_pred_col;
	vector<int> nb_pred_row;
	vector<vector<int> > next_col;
	vector<vector<int> > next_row;
	vector<vector<int> > pred_col;
	vector<vector<int> > pred_row;

	vector<vector<int> > ind_col_col;
	vector<vector<int> > ind_row_row;

public :

	/* Constructors & Destructor */
	graph(int nb_node1, vector<vector<int> > & contacts1, int nb_node2, vector<vector<int> > & contacts2, vector<vector<int> > & forbidden):
		edge_col(contacts2),
		edge_row(contacts1),
		nb_col(nb_node2),
		nb_row(nb_node1)
	{
	    nb_node = 0;
	    node_to_ind.resize(nb_node2);
	    for(int col(0); col != nb_node2; ++col){
	        node_to_ind[col].resize(nb_node1);
	        for(int row(0); row != nb_node1; ++row){
	            if(!forbidden[col][row]){
	                node_to_ind[col][row] = nb_node;
	                ++nb_node;
	            }
	            else
	                node_to_ind[col][row] = -1;
	    }}

	    //ind_to_node = vector<vector<int> >(nb_node, vector<int>(2,0));
	    ind_to_node.resize(nb_node);
	    for(int col(0); col != nb_node2; ++col){
	        for(int row(0); row != nb_node1; ++row){
	            int node_ind =  node_to_ind[col][row];
	            if(node_ind >= 0){
	                ind_to_node[node_ind].resize(2);
	                ind_to_node[node_ind][0]=col;
	                ind_to_node[node_ind][1]=row;
	    }}}

	    ind_col_col.resize(nb_col);
	    for(int col1(0); col1 != nb_col ; ++ col1)
	    {
	        ind_col_col[col1].resize(nb_col);
	        fill(ind_col_col[col1].begin(), ind_col_col[col1].end(), -1);
	    }
	    ind_row_row.resize(nb_row);
	    for(int row1(0); row1 != nb_row ; ++ row1)
	    {
	        ind_row_row[row1].resize(nb_row);
	        fill(ind_row_row[row1].begin(), ind_row_row[row1].end(), -1);
	    }

	    //Step 2 Next_col
	    nb_next_col.resize(nb_col);
	    next_col.resize(nb_col);
	    for(int col1(0); col1 != nb_col; ++col1){
	        int nb_next(0);
	        next_col[col1].clear();
	        for(int col2(col1 + 1); col2 != nb_col; ++col2){
	            if(edge_col[col1][col2]){
	                next_col[col1].push_back(col2);
	                ind_col_col[col1][ col2 ] = nb_next;
	                nb_next++;
	        }}
	        nb_next_col[col1] = nb_next;
	    }

	    //Step 3 Next_row
	    nb_next_row.resize(nb_row);
	    next_row.resize(nb_row);
	    for(int row1(0); row1 != nb_row; ++row1){
	        int nb_next(0);
	        for(int row2(row1 + 1); row2 != nb_row; ++row2){
	            if(edge_row[row1][row2]){
	                next_row[row1].push_back(row2);
	                ind_row_row[row1][ row2 ] = nb_next;
	                nb_next++;
	        }}
	        nb_next_row[row1] = nb_next;
	    }

	    //Step 4 pred_col
	    nb_pred_col.resize(nb_col);
	    pred_col.resize(nb_col);
	    for(int col2(0); col2 != nb_col; ++col2){
	        int nb_pred(0);
	        for(int col1(col2 - 1); col1 >= 0; --col1){
	            if(edge_col[col1][col2]){
	                pred_col[col2].push_back(col1);
	                ind_col_col[col2][ col1 ] = nb_pred;
	                nb_pred++;
	        }}
	        nb_pred_col[col2] = nb_pred;
	    }

	    //Step 4 pred_row
	    nb_pred_row.resize(nb_row);
	    pred_row.resize(nb_row);
	    for(int row2(0); row2 != nb_row; ++row2){
	        int nb_pred(0);
	        for(int row1(row2 - 1); row1 >= 0; --row1){
	            if(edge_row[row1][row2]){
	                pred_row[row2].push_back(row1);
	                ind_row_row[row2][ row1 ] = nb_pred;
	                nb_pred++;
	        }}
	        nb_pred_row[row2] = nb_pred;
	    }
	};

	/* Accessors */
	/**
	 * Return column number
	 */
	 inline int get_nb_col(){return nb_col;}
	/**
	 * Return row number
	 */
	 inline int get_nb_row(){return nb_row;}
	inline int get_nb_node(){ return(nb_node); };
	inline int get_ind_from_node(int col, int row){ return(node_to_ind[col][row]); };
	inline void get_node_from_ind(int ind, int & col, int & row)
	{
		col = ind_to_node[ind][0];
		row = ind_to_node[ind][1];
	};

	/* Number of columns / rows that are successor / predecessor of a node */
	inline int get_nb_next_col(int col, int row){ return(nb_next_col[col]); };
	inline int get_nb_next_row(int col, int row){ return(nb_next_row[row]); };
	inline int get_nb_pred_col(int col, int row){ return(nb_pred_col[col]); };
	inline int get_nb_pred_row(int col, int row){ return(nb_pred_row[row]); };

	/* retrieve the column / row that is the nb^th successor / predecessor of a node */
	inline int get_next_col(int col, int row, int nb){ return(next_col[col][nb]); };
	inline int get_next_row(int col, int row, int nb){ return(next_row[row][nb]); };
	inline int get_pred_col(int col, int row, int nb){ return(pred_col[col][nb]); };
	inline int get_pred_row(int col, int row, int nb){ return(pred_row[row][nb]); };

	// return the coeficient of a node (0. for all node in the case of apurva)
	// this function doesn't check if col.row is valid node
	inline float get_node_coef(int col, int row)
	{
		return(0.);
	};

	// return the coeficient of an edge (1. for all edges in the case of apurva)
	// this function doesn't check if <col1.row1, col2.row2> is valid edge
	inline float get_edge_coef(int col1, int row1, int col2, int row2)
	{
		int edge1 = edge_col[col1][col2];
		int edge2 = edge_row[row1][row2];
		float value = MIN(edge1, edge2);
		return(-value);
	};

	/* boolean function, true if col.row is a node, else false */
	inline bool is_a_node(int col, int row){ return(node_to_ind[col][row] >= 0); };

	/* boolean function, true if <col1.row1, col2.row2> is an edge, else false */
	inline bool is_an_edge(int col1, int row1, int col2, int row2)
	{
		return(edge_col[col1][col2] && edge_row[row1][row2] && node_to_ind[col1][row1] >= 0 && node_to_ind[col2][row2] >= 0);
	};

	/* for each couple of columns / rows, give the next/pred indices */
	inline int get_ind_col_col(int col1, int col2){ return(ind_col_col[col1][col2]); };
	inline int get_ind_row_row(int row1, int row2){ return(ind_row_row[row1][row2]); };

	/* Direct access to data... */
	/* Should be forbidden, for security, but needed for speeding up */
	inline vector<vector<int> > & get_node_to_ind(){ return(node_to_ind); };
	inline vector<int> & get_nb_next_col(){ return(nb_next_col); };
	inline vector<int> & get_nb_pred_col(){ return(nb_pred_col); };
	inline vector<int> & get_nb_next_row(){ return(nb_next_row); };
	inline vector<int> & get_nb_pred_row(){ return(nb_pred_row); };
	inline vector<vector<int> > & get_next_col(){ return(next_col); };
	inline vector<vector<int> > & get_pred_col(){ return(pred_col); };
	inline vector<vector<int> > & get_next_row(){ return(next_row); };
	inline vector<vector<int> > & get_pred_row(){ return(pred_row); };
	inline int get_edge_col(int col1, int col2){ return(edge_col[col1][col2]);};
	inline int get_edge_row(int row1, int row2){ return(edge_row[row1][row2]);};
};

#endif


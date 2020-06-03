#include <iostream>
#include <fstream>
#include <algorithm>

#include "PPIN.h"

PPIN::PPIN(string ppin_file_path) {
	ifstream ppin_file(ppin_file_path);
	string proteinName1, proteinName2;

	if (ppin_file.is_open()) {
		while (ppin_file >> proteinName1 >> proteinName2) {
			if (find(this->proteins.begin(), this->proteins.end(), proteinName1) == this->proteins.end()) {
				// Protein 1 is beeing seen for the first time
				this->addProtein(proteinName1);
			}
			if (find(this->proteins.begin(), this->proteins.end(), proteinName2) == this->proteins.end()) {
				// Protein 2 is being seen for the first time
				this->addProtein(proteinName2);
			}

			this->adjacencyMatrix[this->proteinToIndexMap[proteinName1]][this->proteinToIndexMap[proteinName2]] = true;
			this->adjacencyMatrix[this->proteinToIndexMap[proteinName2]][this->proteinToIndexMap[proteinName1]] = true;
		}
	}
}

PPIN::~PPIN() {}

void PPIN::addProtein(string protein) {
	this->proteins.push_back(protein);
	this->proteinToIndexMap[protein] = this->adjacencyMatrix.size();
	// TODO: Maybe this could be faster?
	for (auto line_it = this->adjacencyMatrix.begin(); line_it != adjacencyMatrix.end(); line_it++) {
		(*line_it).push_back(false);
	}
	this->adjacencyMatrix.push_back(vector<bool>(this->proteins.size()));
}

pair<vector<int>, vector<int>> PPIN::shortestDistancesFrom(string protein) {
	// TODO: Make sure that the protein is actually in the PPIN to avoid segfault!
	return this->shortestDistancesFrom(this->proteinToIndexMap[protein]);
}

pair<vector<int>, vector<int>> PPIN::shortestDistancesFrom(int index) {
	set<int> Q;

	vector<int> dist = vector<int>(this->proteins.size(), inf);
	vector<int> pred = vector<int>(this->proteins.size(), -1);
	dist[index] = 0;

	for (int i = 0; i < this->proteins.size(); i++) {
		Q.insert(i);
	}

	while (!Q.empty()) {
		int u = closestToSourceIn(Q, dist);
		
		Q.erase(u);

		set<int> neighbors_u = this->neighborsOf(u); // TODO: Intersect with Q to get only unvisited neighbors
		for (auto neighbor_it = neighbors_u.begin(); neighbor_it != neighbors_u.end(); neighbor_it++) {
			int alt = dist[u] + 1;
			if (alt < dist[*neighbor_it]) {
				dist[*neighbor_it] = alt;
				pred[*neighbor_it] = u;
			}
		}
	}

	return make_pair(dist, pred);
}

int PPIN::closestToSourceIn(set<int> Q, vector<int> dist) {
	int best_index = *Q.begin();
	for (auto index_it = Q.begin(); index_it != Q.end(); index_it++) {
		if (dist.at(*index_it) < dist.at(best_index))
			best_index = *index_it;
	}

	return best_index;
}

set<int> PPIN::neighborsOf(int index) {
	vector<bool> adjacencies = this->adjacencyMatrix.at(index);

	set<int> neighbors;

	for (int i = 0; i < adjacencies.size(); i++) {
		if (adjacencies[i])
			neighbors.insert(i);
	}

	return neighbors;
}

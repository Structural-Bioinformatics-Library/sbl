#include <iostream>
#include <fstream>
#include <algorithm>
#include <execution>

#include "PPIN.h"

using namespace std;


int main(int argc, char* argv[]) {
	if (argc < 2) {
		cout << "Usage: ./PairwiseDistances </path/to/PPIN>" << endl;
		return -1;
	}

	PPIN mint = PPIN(argv[1]);

	//cout << "# Proteins: " << mint.proteins.size() << endl;

	for_each(
			execution::par_unseq,
			mint.proteins.begin(),
			mint.proteins.end(),
			[&mint] (auto&& protein) {
				//cout << "Calculating shortest paths from " << protein << endl;
				pair<vector<int>, vector<int>> dist_pred = mint.shortestDistancesFrom(protein);

				ofstream result_file("PairwiseDistanceResults/" + protein + ".results");
				
				result_file << "protein_name" << "\t" << "distance" << "\t" << "predecessor" << endl;
				for (int i = 0; i < mint.proteins.size(); i++) {
					result_file << mint.proteins[i] << "\t";
					result_file << dist_pred.first[i] << "\t";
					result_file << dist_pred.second[i] << endl;
				}
			});
}

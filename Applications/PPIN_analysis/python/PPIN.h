#ifndef _PPIN_H_
#define _PPIN_H_

#include <map>
#include <set>
#include <vector>
#include <string>
#include <utility>

using namespace std;

#define inf 999999999

class PPIN {
	private:
		map<string, int> proteinToIndexMap;

		void addProtein(string protein);

		int closestToSourceIn(set<int> Q, vector<int> dist);
		set<int> neighborsOf(int index);

	public:
		//PPIN();
		PPIN(string ppin_file_path);
		~PPIN();

		vector<string> proteins;
		vector<vector<bool>> adjacencyMatrix;

		pair<vector<int>, vector<int>> shortestDistancesFrom(string protein);
		pair<vector<int>, vector<int>> shortestDistancesFrom(int index);
};

#endif

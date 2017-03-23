#include <SBL/IO/Clustering_loader.hpp>
#include <SBL/CADS/VI_Computer.hpp>


typedef std::vector<unsigned>                    Cluster;

typedef std::vector<Cluster>                     Clustering;

typedef SBL::IO::T_Clustering_loader<Clustering> Clustering_loader;

typedef SBL::CADS::VI_Computer<Clustering>       VI_Computer;

int main(int argc, char *argv[])
{
  Clustering_loader cl;
  VI_Computer VI;

  return 0;
}

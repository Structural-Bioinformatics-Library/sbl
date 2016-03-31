#ifndef PARAMETERS_1
#define PARAMETERS_1

#include <limits>

using namespace std;

/**
* Parameters Class.
* Contain all parameters needed to run a Branch and bound solver.
*/

class parameters
{
    public :
        /**
        * Maximum iteration number of sub-gradient descent for each problem / sub-problem.
        */
        int max_iteration;
        /**
        * Maximum visited node number during the Branch and Bound process.
        */
        int max_node;
        /**
        * Maximum computation time allowed for the Branch and Bound process.
        */
        double time_limit;
        /**
        * Relative gap value allowed. For exact solving, epsilon = 0 (default).
        */
        double epsilon;

        /**
        * not used anymore, should be removed
        */
        float limit_lb;

        /**
        * Gamma parameters, needed for the computation of the lambda update step
        */
        float gamma;
        /**
        * Theta parameters, used to dynamicaly change Gamma during Sub-Gradient Descent process.
        */
        float theta;

        /**
        * Default Constructor, usualy for root problem
        */
        parameters():
                   max_iteration(4000),
                   max_node(1000000),
                   time_limit(1800.0),
                   epsilon(0.0),
		     limit_lb(std::numeric_limits<float>::max()),
                   gamma(1.),
                   theta(0.9) /*0.5*/
                   {};

        /**
        * Constructor not used anymore, should be removed...
        */
        parameters(int iter, int node, double time, double eps, float ub=std::numeric_limits<float>::max()) :
                max_iteration(iter),
                max_node(node),
                time_limit(time),
                epsilon(eps),
                limit_lb(ub),
                gamma(1.),
                theta(0.5)
                {};

        /**
        * Destructor
        */
        ~parameters(){};
};

#endif

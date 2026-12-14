#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include <cmath>
#include "constant.h"
#include "generate_Requests.h"

#define H 10		// 1/mu average holding time
#define req_Max 16	// Maximum demand size
#define K 100

using namespace std;

all_Request_List* generate_Requests_diagonal(int A, int N, int M, double d, int beta)
{
    int t_req, t_hold;
    all_Request_List* top, * now, * cash;
    cash = NULL;
    top = NULL;
    now = NULL;

    unsigned seed1 = g_traffic_seed1;
    unsigned seed2 = g_traffic_seed2;

	double mu = 1 / double(H);  // for exponentially-distributed duration with mean H=1/mu
	double inter_arr = double(H) / A;  // Inter-arrival time for poisson distribution A=H/inter_arr


    
    srand(seed2);
    default_random_engine generator(seed1);
    poisson_distribution<int> next_arr(K * inter_arr);
    exponential_distribution<double> hold_time(mu);
    uniform_int_distribution<int> traff_dist(1, req_Max);
    uniform_real_distribution<double> uni_dist(0.0, 1.0);

    printf("%d [Erl] - Diagonal traffic model (d=%.2f, beta=%d)\n", A, d, beta);

    t_req = 0;

    for (int i = 0; i < M; ++i) {
        now = (all_Request_List*)malloc(sizeof(all_Request_List));
        if (cash != NULL) cash->next = now;
        if (i == 0) top = now;

        // --- Generate request parameters ---
        double temp1 = hold_time(generator);
        t_hold = int(K * temp1) + 1;  // Holding time
        int arr_int = next_arr(generator); // Inter-arrival time
        int lp_size = traff_dist(generator); // Demand size
        int source = rand() % N;             // Random source node

        // --- Diagonal traffic destination selection ---
        int diag_node = (source + beta) % N;
        int next_diag = (source + beta + 1) % N;
        double r = uni_dist(generator);
        int dest;

        if (r < d)
            dest = diag_node;
        else
            dest = next_diag;

        // Store request data (convert to 1-indexed)
        now->source = source + 1;
        now->distination = dest + 1;
        now->size = lp_size;
        now->start = t_req;
        now->end = t_hold;
        cash = now;

        // Update next request arrival
        t_req = t_req + arr_int;
    }

    if (now != NULL) {
        now->next = NULL;
    }

    return top;
}

#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include <cmath>
#include "constant.h"
#include "generate_Requests.h"

#define H 10
#define req_Max 16
#define K 100

using namespace std;

all_Request_List* generate_Requests_PO2(int A, int N, int M)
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

    printf("%d [Erl] - PO2 (Power-of-2) traffic model\n", A);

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

        // --- PO2 (Power-of-2) destination selection ---
        vector<double> prob(N, 0.0);
        vector<double> cumulative(N, 0.0);

        double total = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == source) {
                prob[j] = 0.0; // No self-traffic
            } else {
                // Distance on circular topology
                int d = (j - source + N) % N;
                prob[j] = 1.0 / pow(2.0, d);
            }
            total += prob[j];
        }

        // Normalize probabilities
        for (int j = 0; j < N; ++j)
            prob[j] /= total;

        // Build cumulative probability array
        cumulative[0] = prob[0];
        for (int j = 1; j < N; ++j)
            cumulative[j] = cumulative[j - 1] + prob[j];

        // Sample destination based on probabilities
        double r = uni_dist(generator);
        int dest = 0;
        for (int j = 0; j < N; ++j) {
            if (r <= cumulative[j]) {
                dest = j;
                break;
            }
        }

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

#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <iomanip>
#include <random>
#include <vector>
#include "constant.h"
#include "generate_Requests.h"




using namespace std;

// #define M 1000      // Maximum number of demands
// #define N 14          // Number of Nodes
// #define L 42
// #define S 50
// #define A 40
#define H 10
#define req_Max 16
#define K 100


all_Request_List* generate_Requests_unbalanced(int A, int N, int M, double alpha)
{
    int t_req, t_hold;
    all_Request_List* top, * now, * cash;
    cash = NULL;
    top = NULL;
    now = NULL;

    unsigned seed1 = g_traffic_seed1;
    unsigned seed2 = g_traffic_seed2;
    
    // alpha parameter is now passed from outside
	double mu = 1 / double(H);  // for exponentially-distributed duration with mean H=1/mu
	double inter_arr = double(H) / A;  // Inter-arrival time for poisson distribution A=H/inter_arr
    

    
    srand(seed2);
    default_random_engine generator(seed1);
    poisson_distribution<int> next_arr(K * inter_arr);
    exponential_distribution<double> hold_time(mu);
    uniform_int_distribution<int> traff_dist(1, req_Max);
    uniform_real_distribution<double> uni_dist(0.0, 1.0);

    printf("%d [Erl] - Non-uniform Unbalanced traffic model (alpha=%.2f)\n", A, alpha);
    
    t_req = 0;
    
    for (int i = 0; i < M; ++i) {
        now = (all_Request_List*)malloc(sizeof(all_Request_List));
        if (cash != NULL) cash->next = now;
        if (i == 0) top = now;

        // Generate holding time and inter-arrival
        double temp1 = hold_time(generator);
        t_hold = int(K * temp1) + 1;
        int arr_int = next_arr(generator);
        int lp_size = traff_dist(generator);
        int source = rand() % N;

        // --- Non-uniform destination selection ---
        double p_base = (1.0 - alpha) / (N - 1);
        double p_special = alpha + p_base;
        double r = uni_dist(generator);
        double cumulative = 0.0;
        int next_node = (source + 1) % N;
        int dest = 0;

        for (int j = 0; j < N; ++j) {
            if (j == source) continue;
            double p = (j == next_node) ? p_special : p_base;
            cumulative += p;
            if (r <= cumulative) {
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

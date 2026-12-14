//#define M 5000000         // Maximum number of demands

//#define N 6            	// Number of Nodes. 

//#define A 200		// Traffic load
#define H 10		// 1/mu average holding time
#define req_Max 16	// Maximum demand size

#define K 100
//#define M 1000

#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <random>

#include"constant.h"

using namespace std;

unsigned g_traffic_seed1 = 123;
unsigned g_traffic_seed2 = 125;

// run_seed = 0 -> original seeds (123/125). Other values give independent
// traffic realisations, used to build confidence intervals over several runs.
void set_traffic_seed(unsigned run_seed) {
    g_traffic_seed1 = 123 + run_seed * 7919u;
    g_traffic_seed2 = 125 + run_seed * 104729u;
}

void save_requests_to_file(all_Request_List* top, int A, int M) {
    char filename[100];
    sprintf(filename, "Traffic/traffic_generated_%d_erl.txt", A);
    
    FILE* output_file = fopen(filename, "w");
    if (output_file == NULL) {
        fprintf(stderr, "Error: Can't create output file '%s'\n", filename);
        return;
    }

    all_Request_List* current = top;
    int request_id = 0;
    
    while (current != NULL) {
        fprintf(output_file, "%d: %d %d %d %d %d\n", 
                request_id, 
                current->source - 1,     // Convert to 0-indexed
                current->distination - 1, // Convert to 0-indexed
                current->size, 
                current->start, 
                current->end);
        
        current = current->next;
        request_id++;
    }

    fclose(output_file);
    printf("Generated %d requests and saved to '%s'\n", M, filename);
}

all_Request_List* generate_Requests(int A, int N, int M)
{
	int t_req, t_hold;

	all_Request_List* top, * now, * cash;
	cash = NULL;
	top = NULL;
	now = NULL;

	int max_hold;

	unsigned seed1 = g_traffic_seed1;
	unsigned seed2 = g_traffic_seed2;

	int lp_size, source, dest;


	int arr_int;
	double temp1;

	double mu = 1 / double(H);  // for exponentially-distributed duration with mean H=1/mu
	double inter_arr = double(H) / A;  // Inter-arrival time for poisson distribution A=H/inter_arr

	srand(seed2);	// Use srand = time(NULL) to generate data that change every time

	default_random_engine generator(seed1);
	poisson_distribution<int> next_arr(K * inter_arr);  // 100* to clock the steps to a 10ms, does not change A, 
	exponential_distribution<double> hold_time(mu);	  // A = 100*H/100*inter_arriv 
	uniform_int_distribution<int> traff_dist(1, req_Max);


	printf("%d [Erl]\n", A);

	max_hold = 0;
	t_req = 0;

	for (int i = 0; i < M; ++i) {
		now = (all_Request_List*)malloc(sizeof(all_Request_List));
		if (cash != NULL) cash->next = now;
		if (i == 0) top = now;

		temp1 = hold_time(generator);
		t_hold = int(K * temp1) + 1;							//100*
		if (max_hold < t_hold) max_hold = t_hold;
		arr_int = next_arr(generator);
		lp_size = traff_dist(generator);
		source = rand() % N;
		dest = rand() % N;
		while (source == dest) dest = rand() % N;

		now->source = source + 1;
		now->distination = dest + 1;
		now->size = lp_size;
		now->start = t_req;
		now->end = t_hold;
		cash = now;

		t_req = t_req + arr_int;
	}

	now->next = NULL;

	// Save to file
	save_requests_to_file(top, A, M);

	return top;
}
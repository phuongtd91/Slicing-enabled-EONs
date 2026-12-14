#pragma once

all_Request_List* generate_Requests(int A, int N, int M);
all_Request_List* generate_Requests_unbalanced(int A, int N, int M, double alpha);
all_Request_List* generate_Requests_PO2(int A, int N, int M);
all_Request_List* generate_Requests_diagonal(int A, int N, int M, double d, int beta);

// Seed control for the traffic generators.
// set_traffic_seed(0) keeps the original fixed seeds (123/125), so existing
// results stay reproducible; any other value derives a new independent stream.
extern unsigned g_traffic_seed1;
extern unsigned g_traffic_seed2;
void set_traffic_seed(unsigned run_seed);

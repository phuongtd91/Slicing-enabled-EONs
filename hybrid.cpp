/*

v1: 30/7/2025
	+ update first_fit_algorithm
	+ add parameter algorithm to select algorithm: 1 for L-shape, 0 for First Fit, (default is 0)
v2: 
    + add first_exact fit alrogorithm
    + add best fit algorithm
    + add parameter algorithm to select algorithm: 1 for L-shape, 0 for First Fit, (default is 0) & 2 for Best Fit

v4:
    + Hybrid algorithm: Best fit (priority) + l-shape 
    + add parameter algorithm to select algorithm: 1 for L-shape, 0 for First Fit, (default is 0) & 2 for Best Fit; 3 for Hybrid

v5: 29/11/2025
	+ add new traffic model: Non-uniform Unbalanced, PO2, diagonal traffic model
	+ add function generate_Requests_unbalanced, PO2, diagonal 

v6: 05/02/2026
	+ parameter -s: total number of slicers (instead of number of slicers per node)
	+ print max slicer concurrent usage per node

v7: 05/8/2026
	+ if -u == 0	-s is number of slicers per node
	+ if -u != 0	-s is total number of slicers

v8: 05/8/2026
	+ add Spectrum Fragmentation Index (SFI): external fragmentation ratio + Shannon entropy
	+ two new columns in result-v3.csv: SFI (external), SFI (entropy)

v13: 24/9/2026
	+ "-P 1|0" bat/tat chi so path-level.  MAC DINH TAT vi ton them 2-19% thoi
	  gian chay tuy topology; khi tat thi bo qua ca viec dung tuyen lan viec lay
	  mau, cac cot EEC/C3/SFI path ghi 0 nhung vi tri cot giu nguyen.
	  "-F n" (n > 0) tu bat, "-F 0" hoac "-P 0" thi tat.
	+ path-level spectrum metrics (the per-link SFI cannot tell whether a demand is
	  routable, since a slot is usable only if it is free on EVERY link of a route):
	    EEC (path) - largest end-to-end contiguous free region of a route
	    C3  (path) - capacity of the 3 largest end-to-end free regions; with the
	                 3-slice limit a demand of R slots fits on route r iff C3 >= R
	    SFI path (external) = 1 - EEC / (end-to-end free slots), path-level
	                 counterpart of the per-link external SFI
	  Averaged over the shortest path of every source-destination pair, sampled
	  periodically during the run ("-F n" = every n steps, "-F 0" = off, default
	  auto = about 1000 samples spread over the run).

v12: 22/9/2026
	+ add "-o <file>": result file for this run.  The aggregated rows go to
	  "<file without .csv>-ci.csv".  Giving every command its own file lets a
	  parallel batch merge the files back in command order (run_batch_v2.sh).
	+ result rows now carry every parameter of the invocation: traffic type, alpha,
	  d, beta, usage file, number of runs, the seed of THAT row, plus max split
	  slices and the full command line.  The per-node slicer block moved to the end
	  of the row so that every named column has a fixed position.

v11: 21/9/2026
	+ add "-R <n>": run the same configuration n times, one traffic seed per run
	  (seeds -S..-S+n-1, so the set of samples is identical on every invocation).
	  With n > 1 the per-run rows still go to the result file and a summary with the
	  mean BBR and its 95% confidence interval is printed and appended to
	  result-ci.csv.  n = 1 (default) keeps the previous single-seed behaviour.
	+ new result: average number of slices per request (total slices of the accepted
	  requests / number of accepted requests; a request that is never cut counts as
	  1).  Printed after "Max split slices" and written as the LAST field of each
	  result row, after the per-node slicer block, so the existing column positions
	  are unchanged.

v10: 18/9/2026
	+ add "-S <seed>" to pick the traffic seed (0 = original fixed seeds), so a
	  configuration can be repeated over several independent traffic realisations
	+ add L-shape with source-node slicing only (parameter -ls, algorithm = 5):
	  same L-shape search as -l but no L foot is allowed to end at an intermediate
	  node, so every slice of a request starts at its source node

v9: 20/8/2026
	+ add Best-Fit L-shape algorithm (parameter -L, algorithm = 4): same L-shape
	  candidate generation as -l, but instead of keeping the L with the largest
	  area it keeps the L (or the rectangle, when the free block is wide enough
	  and no cut is needed) whose number of slots is the closest match to the
	  number of slots the request asks for
*/

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <sys/time.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <iostream>
#include <string>
#include <cstring>

#include"constant.h"
#include"generate_Requests.h"




#define MAX_SEED_RUNS 200	// upper bound for -R (one simulation per traffic seed)
#define MAX_SLICER_HIST 64	// max slicer occupancy bin tracked for per-node PMF P(t_a = k)

// Return codes for master() on failure (non-negative return value = total slicers used)
#define MASTER_ERR_NO_SPECTRUM (-1)
#define MASTER_ERR_SLICE_LIMIT (-2)
#define MASTER_ERR_NO_SLICER   (-3)

// Two-sided 95% Student-t critical value, indexed by degrees of freedom (n-1).
// Past 30 degrees of freedom the normal approximation is close enough.
static double t_crit_95(int df) {
	static const double t[31] = { 0.0,
		12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228,
		2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086,
		2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042 };
	if (df < 1) return 0.0;
	if (df <= 30) return t[df];
	return 1.960;
}

void read_Topology(int** Topology, int select)	// Read topology from file
{
    FILE* f;
    int n, m, N, cost;

    if (select == 1) {
        if ((f = fopen("topologies/Cost239.txt", "r")) == NULL) {
            fprintf(stderr, "%s\n", "error: can't read Topology file.");
            exit(1);
        }
    }
    else if (select == 2) {
        if ((f = fopen("topologies/NSFNet.txt", "r")) == NULL) {
            fprintf(stderr, "%s\n", "error: can't read Topology file.");
            exit(1);
        }
    }
    else if (select == 3) {
        if ((f = fopen("topologies/JPN48.txt", "r")) == NULL) {
            fprintf(stderr, "%s\n", "error: can't read Topology file.");
            exit(1);
        }
    }
    else if (select == 4) {
        if ((f = fopen("topologies/JPN12.txt", "r")) == NULL) {
            fprintf(stderr, "%s\n", "error: can't read Topology file.");
            exit(1);
        }
    }
    else if (select == 5) {
        if ((f = fopen("topologies/TMN23.txt", "r")) == NULL) {
            fprintf(stderr, "%s\n", "error: can't read Topology file.");
            exit(1);
        }
    }
    // else if (select == 6) {
    //     if ((f = fopen("topologies/NSFNET.txt", "r")) == NULL) {
    //         fprintf(stderr, "%s\n", "error: can't read Topology file.");
    //         exit(1);
    //     }
    // }
    // else if (select == 7) {
    //     if ((f = fopen("topologies/usip.txt", "r")) == NULL) {
    //         fprintf(stderr, "%s\n", "error: can't read Topology file.");
    //         exit(1);
    //     }
    // }
    // else {
    //     if ((f = fopen("topologies/topology.txt", "r")) == NULL) {
    //         fprintf(stderr, "%s\n", "error: can't read Topology file.");
    //         exit(1);
    //     }
    //     exit(1);
    // }

    if (fscanf(f, "%d", &N) == EOF) {
        printf("error: Topology file is empty.\n");
        exit(1);
    }

    Topology[0][0] = N;	//Save the number of nodes in[0][0]

    while (fscanf(f, "%d %d %d", &n, &m, &cost) != EOF) {
        Topology[n][m] = cost;
        Topology[m][n] = cost;
        //Generating the Adjacency Matrix
    }

    fclose(f);
}

void generate_Slots(int** Topology, int*** slot_Table) {
	for (int n = 1; n <= Topology[0][0]; n++) {
		for (int m = 1; m <= Topology[0][0]; m++) {
			if (Topology[n][m] != 0) {
				slot_Table[n][m] = (int*)calloc(MAX_SLOTS + 1, sizeof(int));
				//slot_Table[n][m]のポインタの指定先にcost分のスロットを確保
			}
		}
	}
}

void read_centrality(int* bc){
	FILE* f;
	int i = 0;

	if ((f = fopen("centrality.txt", "r")) == NULL) {
		fprintf(stderr, "%s\n", "error: can't read centrality file.");
		exit(1);
	}

	if (fscanf(f, "%d", &bc[i]) == EOF) {
		printf("error: centrality file is empty.\n");
		exit(1);
	}

	i++;

	while (fscanf(f, "%d", &bc[i]) != EOF) {
		i++;
	}

	fclose(f);
}

bool read_peak_usage(int* peak_usage, int num_nodes, int select, const char* custom_file) {
	char file_name[100];
	if (custom_file != NULL && custom_file[0] != '\0') {
		if (custom_file[0] == '/') {
			sprintf(file_name, "%s", custom_file);
		} else {
			sprintf(file_name, "peak_slicers_usage/%s", custom_file);
		}
	} else {
		switch (select) {
			case 1: sprintf(file_name, "peak_slicers_usage/peak_usage_Cost239.txt"); break;
			case 2: sprintf(file_name, "peak_slicers_usage/peak_usage_NSFNet.txt"); break;
			case 3: sprintf(file_name, "peak_slicers_usage/peak_usage_JPN48.txt"); break;
			case 4: sprintf(file_name, "peak_slicers_usage/peak_usage_JPN12.txt"); break;
			case 5: sprintf(file_name, "peak_slicers_usage/peak_usage_TMN23.txt"); break;
			default: sprintf(file_name, "peak_slicers_usage/peak_usage.txt"); break;
		}
	}

	FILE* f = fopen(file_name, "r");
	if (f == NULL) {
		printf("[WARN] Peak usage file '%s' not found. Falling back to equal distribution.\n", file_name);
		return false;
	}

	for (int i = 0; i < MAX_NODE; i++) peak_usage[i] = 0;

	int node_id, usage;
	int count = 0;
	while (fscanf(f, "%d %d", &node_id, &usage) == 2) {
		if (node_id >= 1 && node_id <= MAX_NODE) {
			peak_usage[node_id] = usage;
			count++;
		}
	}
	fclose(f);

	if (count == 0) {
		printf("[WARN] Peak usage file '%s' is empty or improperly formatted. Falling back to equal distribution.\n", file_name);
		return false;
	}

	return true;
}

void read_Path(path_s PATH[50][50]) {
	int i, s, d, k, z, l;
	char path[100];

	i = 0;
	s = 0;
	d = 0;
	k = 0;

	FILE* fp;
	char file_name[10] = "path.txt";

	if ((fp = fopen(file_name, "r")) == NULL) {
		fprintf(stderr, "%s\n", "error: can't read path file.");
		exit(1);
	}

	while (fgets(path, 100, fp) != NULL) {
		z = 0;
		l = 0;

		if (path[z + 1] != ' ') {
			if (path[z + 2] != ' ') {
				if (path[z + 3] != ' ') {
					i = (path[z] - '0') * 1000;
					i += (path[z + 1] - '0') * 100;
					i += (path[z + 2] - '0') * 10;
					i += (path[z + 3] - '0');
					z += 5;
				}
				else {
					i = (path[z] - '0') * 100;
					i += (path[z + 1] - '0') * 10;
					i += (path[z + 2] - '0');
					z += 4;
				}
			}
			else {
				i = (path[z] - '0') * 10;
				i += (path[z + 1] - '0');
				z += 3;
			}
		}
		else {
			i = path[z] - '0';
			z += 2;
		}


		if (path[z + 1] != ' ') {
			s = (path[z] - '0') * 10;
			s += (path[z + 1] - '0');
			z += 3;
		}
		else {
			s = path[z] - '0';
		z += 2;
		}

		if (path[z + 1] != ' ') {
			d = (path[z] - '0') * 10;
			d += (path[z + 1] - '0');
			z += 3;
		}
		else {
			d = path[z] - '0';
			z += 2;
		}

		if (path[z + 1] != ' ') {
			k = (path[z] - '0') * 10;
			k += (path[z + 1] - '0');
			z += 4;
		}
		else {
			k = path[z] - '0';
			z += 3;
		}

		k--;
		//s++;
		//d++;

		while (path[z] != '\0') {
			if (path[z + 1] != ',' && path[z + 1] != ']') {
				PATH[s][d].path[k][l] = 10 * (path[z] - '0');
				PATH[s][d].path[k][l] += (path[z + 1] - '0');
				z += 4;
			}
			else {
				PATH[s][d].path[k][l] = (path[z] - '0');
				z += 3;
			}
			//PATH[s][d].path[k][l]++;
			l++;
		}

		for (int docomo = l; docomo < MAX_NODE; docomo++) {
			PATH[s][d].path[k][docomo] = 0;
		}
	}

	fclose(fp);
}

request* new_request(int size, int start, int end, int source, int distination, request* before_Node) {
    request* new_req;
    new_req = (request*)malloc(sizeof(request));

    new_req->request_Size = size;
    new_req->starting_Time = start;
    new_req->ending_Time = end;
    new_req->next = NULL;
    new_req->before = before_Node;
    new_req->source = source;
    new_req->distination = distination;
    
    // Khởi tạo các field mới
    new_req->allocated_start_slot = 0;
    new_req->allocated_slots = 0;
    new_req->algorithm_used = 0;

    for (int i = 0; i < MAX_NODE; i++) new_req->route[i] = 0;
    for (int i = 0; i < 10; i++) new_req->A[i] = NULL;
    if (before_Node != NULL) before_Node->next = new_req;

    return new_req;
}

int dijkstra(int start, int destination, int** Topology)
{
	int shortest_Path[MAX_NODE][3];
	int min = 999999, min_node, i;
	min_node = 0;


	for (i = 0; i < MAX_NODE; i++) {
		shortest_Path[i][0] = 999999;	//総コスト
		shortest_Path[i][1] = 0;	//確定状況。0:未確定1:訪問中2:確定
		shortest_Path[i][2] = NULL;	//前ノード
	}

	shortest_Path[start][0] = 0;
	shortest_Path[start][1] = 2;

	while (shortest_Path[destination][1] != 2) {
		for (int n = 1; n <= Topology[0][0]; n++) {
			Topology[0][n] = 0;
			if (shortest_Path[n][1] == 2) {
				for (int m = 1; m <= Topology[0][0]; m++) {
					if (shortest_Path[m][0] > shortest_Path[n][0] + Topology[n][m] && Topology[n][m] != 0 && shortest_Path[m][1] != 2) {
						shortest_Path[m][0] = shortest_Path[n][0] + Topology[n][m];
						shortest_Path[m][1] = 1;
						shortest_Path[m][2] = n;
					}
				}
			}
		}

		int found = 0;
		for (i = 1; i <= Topology[0][0]; i++) {
			if (min > shortest_Path[i][0] && shortest_Path[i][1] == 1) {
				min = shortest_Path[i][0];
				min_node = i;
				found = 1;
			}
		}

		// 到達可能なノードが残っていない -> destination is unreachable in this (pruned) graph.
		// Without this guard the loop below never terminates (simulation hangs).
		if (found == 0) return -1;

		shortest_Path[min_node][1] = 2;
		min = 999999;
	}

	Topology[0][1] = destination;
	for (i = 2; destination != start; i++) {
		Topology[0][i] = shortest_Path[destination][2];
		destination = Topology[0][i];
	}

	return i;
}

int Yens(int start, int destination, int** Topology, int K, int A[MAX_K][MAX_NODE]) {
	int i;
	int B[100][MAX_NODE] = {};

	int k;
	int c;
	int v;
	int size, size2;
	int spurNode;
	int rootPath[MAX_NODE] = {};
	int min;
	int check = 0;

	int** Topo;
	Topo = (int**)malloc(sizeof(int*) * MAX_NODE);
	for (int hoge = 0; hoge < MAX_NODE; hoge++) {
		Topo[hoge] = (int*)calloc(MAX_NODE, sizeof(int));
	}


	for (int s = 0; s < MAX_K; s++) {
		for (int i = 0; i < MAX_NODE; i++) {
			A[s][i] = 0;
		}
	}

	for (int s = 0; s < MAX_NODE; s++) {
		for (int p = 0; p < MAX_NODE; p++) {
			Topo[s][p] = Topology[s][p];
		}
	}


	size = dijkstra(start, destination, Topo);
	if (size < 0) {	// source and destination are not connected at all
		for (int hoge = 0; hoge < MAX_NODE; hoge++) {
			free(Topo[hoge]);
		}
		free(Topo);
		return 0;
	}
	for (int i = size - 1; i > 0; i--) {
		A[0][size - i - 1] = Topo[0][i];
	}

	c = 0;

	for (k = 1; k < K; k++) {

		for (i = 0; i <= size - 3; i++) {
			// Spur node is retrieved from the previous k-shortest path, k − 1.
			spurNode = A[k - 1][i];

			// rootPath must be cleared completely: the copy-out loop below stops at the
			// first 0, so a longer previous rootPath would leave stale nodes behind and
			// produce a disconnected candidate path.
			for (int s = 0; s < MAX_NODE; s++) {
				rootPath[s] = 0;
			}
			for (int s = 0; s <= i; s++) {
				rootPath[s] = A[k - 1][s];
			}

			for (v = 0; A[k - 1][v] == rootPath[v] && A[k - 1][v] != 0; v++);
			for (int p = 0; p < k; p++) {
				for (int s = 0; s < v; s++) {
					if (A[p][s] == rootPath[s]) check++;
				}
				if (check == v) {
					if (rootPath[v] == 0) {
						Topo[A[p][v - 1]][A[p][v]] = 0;
						Topo[A[p][v]][A[p][v - 1]] = 0;
					}
				}

				check = 0;
			}

			for (int s = 0; rootPath[s + 1] != 0; s++) {
				Topo[rootPath[s]][rootPath[s + 1]] = 0;
				Topo[rootPath[s + 1]][rootPath[s]] = 0;
			}

			for (int s = 0; s < MAX_NODE; s++) {
				if (Topo[rootPath[v - 1]][s] == 0) {
					check++;
				}
			}

			if (check != MAX_NODE) {
				check = 0;
				size2 = dijkstra(spurNode, destination, Topo);
				if (size2 < 0) {
					// The spur node can no longer reach the destination in the pruned
					// graph -> no candidate from this spur node. Restore and move on.
					for (int s = 0; s < MAX_NODE; s++) {
						for (int p = 0; p < MAX_NODE; p++) {
							Topo[s][p] = Topology[s][p];
						}
					}
					for (int s = 0; s < MAX_NODE; s++) {
						rootPath[s] = 0;
					}
					continue;
				}
				for (int s = size2 - 1; s > 0; s--) {
					rootPath[i + (size2 - 1) - s] = Topo[0][s];
				}

				for (int s = 0; s < MAX_NODE; s++) {
					for (int p = 0; p < MAX_NODE; p++) {
						Topo[s][p] = Topology[s][p];
					}
				}

				for (int s = 0; rootPath[s] != 0; s++) {
					B[c][s + 1] = rootPath[s];
					rootPath[s] = 0;
				}

				for (int s = 1; B[c][s + 1] != 0; s++) {
					B[c][0] += Topo[B[c][s]][B[c][s + 1]];
				}

				for (int s = 0; s < c; s++) {
					if (B[s][0] == B[c][0]) {
						for (int p = 1; B[c][p] != 0; p++) {
							if (B[c][p] != B[s][p]) {
								check = 1;
							}
						}

						if (check == 0) {
							B[c][0] = 0;
						}
					}
				}

				check = 0;

				for (int s = 0; s < k; s++) {
					for (int p = 1; B[c][p] != 0; p++) {
						if (B[c][p] != A[s][p - 1]) {
							check = 1;
						}
					}

					if (check == 0) {
						B[c][0] = 0;
					}
					check = 0;
				}

				c++;
			}

			check = 0;

		}

		min = 1000000;
		for (int s = 0; s <= c; s++) {
			if (min > B[s][0] && B[s][0] != 0) {
				min = B[s][0];
			}
		}

		if (min == 1000000) {
			break;
		}
		else {
			for (i = 0; min != B[i][0]; i++);
			for (int s = 1; B[i][s] != 0; s++) {
				A[k][s - 1] = B[i][s];
				size = s + 1;
			}
			B[i][0] = 0;
		}

	}

	if (k - 1 == K) {
		for (int hoge = 0; hoge < MAX_NODE; hoge++) {
			free(Topo[hoge]);
		}
		free(Topo);
		return k - 1;
	}
	else {
		for (int hoge = 0; hoge < MAX_NODE; hoge++) {
			free(Topo[hoge]);
		}
		free(Topo);
		return k;
	}

}

void finish_request(int*** slot_Table, int* slicer_Cost, request_List* requests, int t, int MAX_SLICER, int* current_slicer_usage) {
	// Giải phóng các request đã hoàn thành
	request* now, * cash;
	L* lmax, * ca;
	lmax = NULL;
	now = NULL;
	cash = NULL;
	ca = NULL;

	now = requests->top;
	cash = NULL;
	while (now != NULL) {
		if (now->ending_Time -1 == t) {	//リクエストの終了判断				
			lmax = now->A[now->max_s2];
			while (lmax != NULL) {
				for (int docomo = lmax->lf; docomo < now->route_Size; docomo++) {
					if (lmax->ls == 0) {
						if (docomo < lmax->lp) {
							for (int au = lmax->lb; au < lmax->lb + lmax->lm + lmax->lt; au++) {
								slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
							}
						}
						else {
							for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
								slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
							}
						}
					}
					else {
						if (docomo < lmax->lp) {
							for (int au = lmax->lb - lmax->lt; au < lmax->lb + lmax->lm; au++) {
								slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
							}
						}
						else {
							for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
								slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
							}
						}
					}
				}
				lmax = lmax->next;
			}

			for (int au = 0; au < MAX_NODE; au++) {
				slicer_Cost[now->route_k[au][now->max_s2]] += now->slicer[au][now->max_s2];
				current_slicer_usage[now->route_k[au][now->max_s2]] -= now->slicer[au][now->max_s2];
			}

			for (int j = 0; now->A[j] != NULL; j++) {
				lmax = now->A[j];
				while (lmax != NULL) {
					ca = lmax->next;
					free(lmax);
					lmax = ca;
				}
			}


			cash = now;

			if (now == requests->top) {
				requests->top = now->next;
				if (requests->top != NULL) {
					requests->top->before = NULL;
				}
				else {
					requests->last = NULL;
				}

				now = requests->top;
			}
			else {
				now->before->next = now->next;
				if (now->next != NULL) {
					now->next->before = now->before;
				}
				else {
					requests->last = now->before;
				}
				now = now->next;
			}

			free(cash);
		}
		else {
			now = now->next;
		}
	}
}

L* new_L(int i, int lb, int lm, int lp, int ls, int r, L* bf) {
	L* n;
	n = (L*)malloc(sizeof(L));

	n->lf = i;
	n->lb = lb;
	if (r < lm) { n->lm = r; }
	else { n->lm = lm; }
	n->lp = lp;
	n->lt = 0;
	n->ls = ls;
	n->next = NULL;

	if (bf != NULL) bf->next = n;

	return n;
}

static void free_master_temps(int** Topology, int*** slot_Table2, int slot_max,
                              int** slots_Status, R* R_sk[MAX_NODE + 1],
                              L* A, int free_A) {
	for (int docomo = 1; docomo <= Topology[0][0]; docomo++) {
		for (int au = 1; au <= Topology[0][0]; au++) {
			if (Topology[docomo][au] != 0) {
				free(slot_Table2[docomo][au]);
				slot_Table2[docomo][au] = NULL;
			}
		}
	}
	for (int hoge = 0; hoge < slot_max; hoge++) {
		free(slot_Table2[hoge]);
	}
	free(slot_Table2);
	for (int hoge = 0; hoge < 2; hoge++) {
		free(slots_Status[hoge]);
	}
	free(slots_Status);
	for (int docomo = 0; docomo < MAX_NODE + 1; docomo++) {
		while (R_sk[docomo] != NULL) {
			R* ca = R_sk[docomo]->next;
			free(R_sk[docomo]);
			R_sk[docomo] = ca;
		}
	}
	if (free_A) {
		while (A != NULL) {
			L* ca = A->next;
			free(A);
			A = ca;
		}
	}
}

/*
 * mode = 0 : original L-shape -> among all candidate L shapes keep the one with
 *            the LARGEST area (maximum number of allocated slot*hop cells).
 * mode = 2 : source-only L-shape -> slicing is allowed at the source node only,
 *            so no candidate may have a foot ending at an intermediate node
 *            (lt is forced to 0).  Every candidate is then a plain rectangle
 *            spanning the whole remaining route and the selection falls back to
 *            the max-area rule, i.e. the widest usable free block.
 * mode = 1 : best-fit L-shape -> keep the L (or the plain rectangle when the free
 *            block is wide enough, i.e. no cut is needed) whose number of usable
 *            slots is the CLOSEST match to the number of slots the request asks
 *            for.  A block that hosts the whole request without cutting always
 *            beats a block that forces a split; among those the one leaving the
 *            fewest unused slots wins.
 *
 * sigma_max : maximum number of slices allowed per connection (0 = unlimited).
 * failed_node_out : if non-NULL and return value is MASTER_ERR_NO_SLICER, set to
 *                   the node ID that ran out of slicers.
 */
int master(int* slicer_Cost, int** Topology, int*** slot_Table, int k, int g, request* req, int mode, int sigma_max, int* failed_node_out) {
	if (failed_node_out != NULL) *failed_node_out = 0;

	int** slots_Status;
	slots_Status = (int**)malloc(sizeof(int*) * 2);
	for (int hoge = 0; hoge < 2; hoge++) {
		slots_Status[hoge] = (int*)calloc(200, sizeof(int));
	}


	int slot_max = Topology[0][0] + 1;
	//int* slot_Table2[MAX_NODE][MAX_NODE];
	int*** slot_Table2;
	slot_Table2 = (int***)malloc(sizeof(int**) * slot_max);
	for (int hoge = 0; hoge < slot_max; hoge++) {
		slot_Table2[hoge] = (int**)malloc(sizeof(int*) * slot_max);
	}
	for (int docomo = 0; docomo < slot_max; docomo++) {
		for (int au = 0; au < slot_max; au++) {
			slot_Table2[docomo][au] = NULL;
		}
	}
	generate_Slots(Topology, slot_Table2);

	for (int docomo = 1; docomo <= Topology[0][0]; docomo++) {
		for (int au = 1; au <= Topology[0][0]; au++) {
			for (int softbank = 1; softbank <= MAX_SLOTS; softbank++) {
				if (Topology[docomo][au] != 0) {
					slot_Table2[docomo][au][softbank] = slot_Table[docomo][au][softbank];
				}
			}
		}
	}


	R* R_sk[MAX_NODE + 1] = { NULL };
	int i = 0;
	int d_i[MAX_NODE + 1] = { 0 };
	int pending_slicers[MAX_NODE + 1] = { 0 };
	int total_slices = 1;	// |X| in Algorithm 1: starts at 1 unsliced lightpath
	d_i[i] = -1;
	int hoge = 0;
	int r;
	int flag = 0; int  count = 0; int max = 0;
	L* now = NULL;
	L* top = NULL;
	int OLi, Li, OLic;
	L* lmax;
	L* A = NULL;
	int a = 0;
	R_sk[i] = (R*)malloc(sizeof(R));
	R_sk[i]->r = req->request_Size + g;
	R_sk[i]->next = NULL;
	R* ca;
	L* cb;
	int abc;
	int t_max;
	int abcd;


	while (i != req->route_Size) {
		while (R_sk[i] != NULL) {
			d_i[i] += 1;
			r = R_sk[i]->r;
			ca = R_sk[i];
			R_sk[i] = R_sk[i]->next;
			free(ca);
			ca = NULL;


			flag = 0; count = 0; max = 0;
			for (int n = 0; n < 2; n++) {
				for (int m = 0; m < 200; m++) {
					slots_Status[n][m] = 0;
				}
			}

			for (int s = 1; s <= MAX_SLOTS; s++) {
				for (int v = i; v < req->route_Size; v++) {
					if (slot_Table2[req->route[v]][req->route[v + 1]][s] != 0) {
						if (flag == 1) count++;
						flag = 0;
						break;
					}
					if (v + 1 == req->route_Size) {
						if (flag == 0) {
							slots_Status[0][count] = s;	//開始slots番号
							slots_Status[1][count] = 1;	//空きの個数
							flag = 1;
						}
						else {
							slots_Status[1][count]++;
						}
						max++;
					}
				}
			}
			if (slots_Status[1][0] == 0) {
				free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
				return MASTER_ERR_NO_SPECTRUM;
			}

			now = NULL;
			top = NULL;
			for (int v = 0; slots_Status[1][v] != 0; v++) {
				t_max = 0;
				abc = 0;
				now = new_L(i, slots_Status[0][v], slots_Status[1][v], req->route_Size, 0, r, now);
				if (top == NULL) top = now;
				// source-only slicing: the foot of an L always ends at an
				// intermediate node and forces a slicer there, so keep the plain
				// rectangle (lt = 0, lp = route_Size) as the only candidate
				if (mode == 2) continue;
				abcd = now->lp;
				for (int s = 1; slots_Status[1][v] + s <= r && slots_Status[0][v] + slots_Status[1][v] - 1 + s <= MAX_SLOTS; s++) {
					for (int x = i; x < abcd; x++) {
						if (slot_Table2[req->route[x]][req->route[x + 1]][(slots_Status[0][v] + slots_Status[1][v] - 1) + s] != 0) {
							if (x == i) {
								abc = 1;
								break;
							}
							if (t_max < (x - i) * s) {
								now->lp = x;
								abcd = x;
								t_max = (x - i) * s;
								now->lt = s;
								break;
							}
							abcd = x;
							break;
						}
						if (x == abcd - 1) {
							if (t_max < (x - i + 1)* s) {
								now->lp = abcd;
								t_max = (x - i + 1) * s;
								now->lt = s;
								break;
							}
						}
					}
					if (abc == 1) break;
				}

				abc = 0;
				t_max = 0;
				now = new_L(i, slots_Status[0][v], slots_Status[1][v], req->route_Size, 1, r, now);
				abcd = now->lp;
				for (int s = 1; slots_Status[1][v] + s <= r && slots_Status[0][v] - s > 0; s++) {
					for (int x = i; x < abcd; x++) {
						if (slot_Table2[req->route[x]][req->route[x + 1]][slots_Status[0][v] - s] != 0) {
							if (x == i) {
								abc = 1;
								break;
							}
							if (t_max < (x - i) * s) {
								now->lp = x;
								abcd = x;
								t_max = (x - i) * s;
								now->lt = s;
								break;
							}
							abcd = x;
							break;
						}
						if (x == abcd - 1) {
							if (t_max < (x - i + 1) * s) {
								now->lp = abcd;
								t_max = (x - i + 1) * s;
								now->lt = s;
								break;
							}
						}
					}
					if (abc == 1) break;
				}
			}

			now = top;
			OLi = MAX_SLICE; Li = 0; OLic = 0;
			lmax = top;
			if (mode == 1) {
				// ---- best-fit selection ----
				int best_fits = -1;		// 1: the free block alone holds the whole request (no cut needed)
				int best_def = 0;		// slots still missing after this L (0 when it fits)
				int best_left = 0;		// slots of the block left unused (0 when it does not fit)
				int best_area = -1;

				while (now != NULL) {
					// width of the contiguous free block this candidate starts from
					int width = now->lm;
					for (int ho = 0; slots_Status[1][ho] != 0; ho++) {
						if (slots_Status[0][ho] == now->lb) {
							width = slots_Status[1][ho];
							break;
						}
					}

					int fits = (width >= r) ? 1 : 0;
					int def = fits ? 0 : (r - (now->lm + now->lt));
					int left = fits ? (width - r) : 0;
					int area = (req->route_Size - now->lf) * now->lm + (now->lp - now->lf) * now->lt;

					// same fragmentation penalty as the max-area version: number of free
					// slots of the other blocks that the foot of this L would cover
					OLic = 0;
					for (int ho = 0; slots_Status[1][ho] != 0; ho++) {
						for (int ho2 = 0; slots_Status[1][ho] > ho2; ho2++) {
							if (now->ls == 0) {
								if (now->lb + now->lm <= slots_Status[0][ho] + ho2 && now->lb + now->lm + now->lt > slots_Status[0][ho] + ho2) {
									OLic++;
								}
							}
							else {
								if (now->lb - now->lt <= slots_Status[0][ho] + ho2 && now->lb > slots_Status[0][ho] + ho2) {
									OLic++;
								}
							}
						}
					}

					int better;
					if (best_fits < 0) better = 1;					// first candidate
					else if (fits != best_fits) better = (fits > best_fits);	// no cut wins
					else if (def != best_def) better = (def < best_def);		// closest to r from below
					else if (left != best_left) better = (left < best_left);	// tightest block
					else if (OLic != OLi) better = (OLic < OLi);			// least fragmenting
					else better = (area > best_area);

					if (better) {
						best_fits = fits;
						best_def = def;
						best_left = left;
						best_area = area;
						OLi = OLic;
						lmax = now;
					}
					now = now->next;
				}
			}
			while (now != NULL) {
				if (Li < (req->route_Size - now->lf)* now->lm + (now->lp - now->lf) * now->lt) {
					Li = (req->route_Size - now->lf) * now->lm + (now->lp - now->lf) * now->lt;
					OLi = 0;
					for (int ho = 0; slots_Status[1][ho] != 0; ho++) {
						for (int ho2 = 0; slots_Status[1][ho] > ho2; ho2++) {
							if (now->ls == 0) {
								if (now->lb + now->lm <= slots_Status[0][ho] + ho2 && now->lb + now->lm + now->lt > slots_Status[0][ho] + ho2) {
									OLi++;
								}
							}
							else {
								if (now->lb - now->lt <= slots_Status[0][ho] + ho2 && now->lb > slots_Status[0][ho] + ho2) {
									OLi++;
								}
							}
						}
					}
					lmax = now;
				}
				else if (Li == (req->route_Size - now->lf) * now->lm + (now->lp - now->lf) * now->lt) {
					OLic = 0;
					for (int ho = 0; slots_Status[1][ho] != 0; ho++) {
						for (int ho2 = 0; slots_Status[1][ho] > ho2; ho2++) {
							if (now->ls == 0) {
								if (now->lb + now->lm <= slots_Status[0][ho] + ho2 && now->lb + now->lm + now->lt > slots_Status[0][ho] + ho2) {
									OLic++;
								}
							}
							else {
								if (now->lb - now->lt <= slots_Status[0][ho] + ho2 && now->lb > slots_Status[0][ho] + ho2) {
									OLic++;
								}
							}
						}
					}
					if (OLic < OLi) {
						OLi = OLic;
						lmax = now;
					}
				}
				now = now->next;
			}

			now = top;
			while (now != NULL) {
				if (now != lmax) {
					cb = now->next;
					free(now);
					now = cb;
				}
				else {
					now = now->next;
				}
			}

			if (A == NULL) {
				A = lmax;
				A->next = NULL;
			}
			else {
				cb = A;
				while (cb->next != NULL) cb = cb->next;
				cb->next = lmax;
				cb->next->next = NULL;
			}


			for (int docomo = i; docomo < req->route_Size; docomo++) {
				if (lmax->ls == 0) {
					if (docomo < lmax->lp) {
						for (int au = lmax->lb; au < lmax->lb + lmax->lm + lmax->lt; au++) {
							slot_Table2[req->route[docomo]][req->route[docomo + 1]][au] = 1;
						}
					}
					else {
						for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
							slot_Table2[req->route[docomo]][req->route[docomo + 1]][au] = 1;
						}
					}
				}
				else {
					if (docomo < lmax->lp) {
						for (int au = lmax->lb - lmax->lt; au < lmax->lb + lmax->lm; au++) {
							slot_Table2[req->route[docomo]][req->route[docomo + 1]][au] = 1;
						}
					}
					else {
						for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
							slot_Table2[req->route[docomo]][req->route[docomo + 1]][au] = 1;
						}
					}
				}
			}

			if (r > lmax->lm + lmax->lt) {
				total_slices++;
				pending_slicers[i]++;
				if (sigma_max > 0 && total_slices > sigma_max) {
					free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
					return MASTER_ERR_SLICE_LIMIT;
				}
				if (slicer_Cost[req->route[i]] - pending_slicers[i] < 0) {
					if (failed_node_out != NULL) *failed_node_out = req->route[i];
					free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
					return MASTER_ERR_NO_SLICER;
				}
				ca = R_sk[i];
				if (ca == NULL) {
					ca = (R*)malloc(sizeof(R));
					ca->r = r - (lmax->lm + lmax->lt) + g;
					ca->next = NULL;
					R_sk[i] = ca;
				}
				else {
					while (ca->next != NULL) ca = ca->next;
					ca->next = (R*)malloc(sizeof(R));
					ca->next->r = r - (lmax->lm + lmax->lt) + g;
					ca->next->next = NULL;
				}
			}

			if (lmax->lt > 0 && lmax->lp < req->route_Size) {
				total_slices++;
				pending_slicers[lmax->lp]++;
				if (sigma_max > 0 && total_slices > sigma_max) {
					free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
					return MASTER_ERR_SLICE_LIMIT;
				}
				if (slicer_Cost[req->route[lmax->lp]] - pending_slicers[lmax->lp] < 0) {
					if (failed_node_out != NULL) *failed_node_out = req->route[lmax->lp];
					free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
					return MASTER_ERR_NO_SLICER;
				}
				ca = R_sk[lmax->lp];
				if (ca == NULL) {
					ca = (R*)malloc(sizeof(R));
					ca->r = lmax->lt + g;
					ca->next = NULL;
					R_sk[lmax->lp] = ca;
				}
				else {
					while (ca->next != NULL) ca = ca->next;
					ca->next = (R*)malloc(sizeof(R));
					ca->next->r = lmax->lt + g;
					ca->next->next = NULL;
				}
			}
		}

		if (slicer_Cost[req->route[i]] - d_i[i] < 0) {
			if (failed_node_out != NULL) *failed_node_out = req->route[i];
			free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 1);
			return MASTER_ERR_NO_SLICER;
		}

		i++;
		d_i[i] = 0;

	}

	/*
	for (int docomo = 0; docomo < Topology[0][0]; docomo++) {
		for (int au = 0; au < Topology[0][0]; au++) {
			for (int softbank = 0; softbank < MAX_SLOTS + 1; softbank++) {
				slot_Table[docomo][au][softbank] = slot_Table2[docomo][au][softbank];
			}
			free(slot_Table2[docomo][au]);
		}
	}
	*/

	req->A[k] = A;
	int max2 = 0;

	for (int au = 0; au <= MAX_NODE; au++) {
		req->slicer[au][k] = d_i[au];
		max2 += d_i[au];
	}

	free_master_temps(Topology, slot_Table2, slot_max, slots_Status, R_sk, A, 0);

	return max2;
}

int first_fit_allocation(int** Topology, int*** slot_Table, request* req, int g) {
    int required_slots = req->request_Size + g; // Bao gồm guard band
    
    // Tìm vùng slot trống liên tiếp có index thấp nhất
    for (int start_slot = 1; start_slot <= MAX_SLOTS - required_slots + 1; start_slot++) {
        int available = 1; // Flag để kiểm tra xem vùng slot có khả dụng không
        
        // Kiểm tra tất cả các link trên đường đi
        for (int hop = 0; hop < req->route_Size - 1; hop++) {
            int from_node = req->route[hop];
            int to_node = req->route[hop + 1];
            
            if (from_node == 0 || to_node == 0) break;
            
            // Kiểm tra các slot liên tiếp từ start_slot
            for (int slot = start_slot; slot < start_slot + required_slots; slot++) {
                if (slot_Table[from_node][to_node][slot] != 0) {
                    available = 0;
                    break;
                }
            }
            
            if (!available) break;
        }
        
        // Nếu tìm thấy vùng slot khả dụng
        if (available) {
            // Phân bổ các slot cho request
            for (int hop = 0; hop < req->route_Size - 1; hop++) {
                int from_node = req->route[hop];
                int to_node = req->route[hop + 1];
                
                if (from_node == 0 || to_node == 0) break;
                
                for (int slot = start_slot; slot < start_slot + required_slots; slot++) {
                    slot_Table[from_node][to_node][slot] = 1;
                }
            }
            
            // Lưu thông tin allocation cho request
            req->allocated_start_slot = start_slot;
            req->allocated_slots = required_slots;
            
            return 1; // Thành công
        }
    }
    
    return 0; // Không tìm thấy slot khả dụng (blocked)
}



int first_exact_fit_allocation(int** Topology, int*** slot_Table, request* req, int g) {
    int required_slots = req->request_Size + g; // Bao gồm guard band
    
    // Tìm tất cả các vùng slot khả dụng
    typedef struct available_slot_region {
        int start_slot;
        int length;
    } available_slot_region;
    
    available_slot_region available_regions[MAX_SLOTS];
    int region_count = 0;
    
    // Quét toàn bộ spectrum để tìm các vùng khả dụng
    for (int start_slot = 1; start_slot <= MAX_SLOTS; start_slot++) {
        int available_length = 0;
        int current_slot = start_slot;
        
        // Đếm số slot liên tiếp khả dụng từ start_slot
        while (current_slot <= MAX_SLOTS) {
            int available = 1;
            
            // Kiểm tra tất cả các link trên đường đi
            for (int hop = 0; hop < req->route_Size - 1; hop++) {
                int from_node = req->route[hop];
                int to_node = req->route[hop + 1];
                
                if (from_node == 0 || to_node == 0) break;
                
                if (slot_Table[from_node][to_node][current_slot] != 0) {
                    available = 0;
                    break;
                }
            }
            
            if (available) {
                available_length++;
                current_slot++;
            } else {
                break;
            }
        }
        
        // Nếu tìm thấy vùng đủ lớn, lưu vào danh sách
        if (available_length >= required_slots) {
            available_regions[region_count].start_slot = start_slot;
            available_regions[region_count].length = available_length;
            region_count++;
        }
        
        // Nhảy đến slot tiếp theo sau vùng đã kiểm tra
        start_slot = current_slot;
    }
    
    // Nếu không có vùng nào khả dụng
    if (region_count == 0) {
        return 0; // Blocked
    }
    
    // Tìm vùng tốt nhất theo First Exact Fit:
    // 1. Ưu tiên vùng có kích thước chính xác bằng required_slots
    // 2. Nếu không có, chọn vùng có start_slot thấp nhất
    int best_region = -1;
    int exact_match_found = 0;
    
    for (int i = 0; i < region_count; i++) {
        if (available_regions[i].length == required_slots) {
            // Tìm thấy exact match
            if (!exact_match_found || available_regions[i].start_slot < available_regions[best_region].start_slot) {
                best_region = i;
                exact_match_found = 1;
            }
        } else if (!exact_match_found) {
            // Chưa có exact match, chọn theo first fit (start_slot thấp nhất)
            if (best_region == -1 || available_regions[i].start_slot < available_regions[best_region].start_slot) {
                best_region = i;
            }
        }
    }
    
    // Phân bổ slot cho vùng tốt nhất
    if (best_region != -1) {
        int start_slot = available_regions[best_region].start_slot;
        
        // Allocate slots
        for (int hop = 0; hop < req->route_Size - 1; hop++) {
            int from_node = req->route[hop];
            int to_node = req->route[hop + 1];
            
            if (from_node == 0 || to_node == 0) break;
            
            for (int slot = start_slot; slot < start_slot + required_slots; slot++) {
                slot_Table[from_node][to_node][slot] = 1;
            }
        }
        
        // Lưu thông tin allocation cho request
        req->allocated_start_slot = start_slot;
        req->allocated_slots = required_slots;
        
        return 1; // Thành công
    }
    
    return 0; // Blocked
}



int best_fit_allocation(int** Topology, int*** slot_Table, request* req, int g) {
    int required_slots = req->request_Size + g; // Bao gồm guard band
    
    // Tìm tất cả các vùng slot khả dụng
    typedef struct available_slot_region {
        int start_slot;
        int length;
    } available_slot_region;
    
    available_slot_region available_regions[MAX_SLOTS];
    int region_count = 0;
    
    // Quét toàn bộ spectrum để tìm các vùng khả dụng
    for (int start_slot = 1; start_slot <= MAX_SLOTS; start_slot++) {
        int available_length = 0;
        int current_slot = start_slot;
        
        // Đếm số slot liên tiếp khả dụng từ start_slot
        while (current_slot <= MAX_SLOTS) {
            int available = 1;
            
            // Kiểm tra tất cả các link trên đường đi
            for (int hop = 0; hop < req->route_Size - 1; hop++) {
                int from_node = req->route[hop];
                int to_node = req->route[hop + 1];
                
                if (from_node == 0 || to_node == 0) break;
                
                if (slot_Table[from_node][to_node][current_slot] != 0) {
                    available = 0;
                    break;
                }
            }
            
            if (available) {
                available_length++;
                current_slot++;
            } else {
                break;
            }
        }
        
        // Nếu tìm thấy vùng đủ lớn, lưu vào danh sách
        if (available_length >= required_slots) {
            available_regions[region_count].start_slot = start_slot;
            available_regions[region_count].length = available_length;
            region_count++;
        }
        
        // Nhảy đến slot tiếp theo sau vùng đã kiểm tra
        start_slot = current_slot;
    }
    
    // Nếu không có vùng nào khả dụng
    if (region_count == 0) {
        return 0; // Blocked
    }
    
    // Tìm vùng tốt nhất theo First Exact Fit (cải tiến):
    // 1. Ưu tiên vùng có kích thước chính xác bằng required_slots
    // 2. Nếu không có exact match, chọn vùng có số slots khả dụng nhỏ nhất
    int best_region = -1;
    int exact_match_found = 0;
    int smallest_size = MAX_SLOTS + 1; // Khởi tạo với giá trị lớn
    
    for (int i = 0; i < region_count; i++) {
        if (available_regions[i].length == required_slots) {
            // Tìm thấy exact match
            if (!exact_match_found) {
                // Đây là exact match đầu tiên
                best_region = i;
                exact_match_found = 1;
            } else {
                // Nếu có nhiều exact match, chọn vùng có start_slot thấp nhất
                if (available_regions[i].start_slot < available_regions[best_region].start_slot) {
                    best_region = i;
                }
            }
        } else if (!exact_match_found) {
            // Chưa có exact match, tìm vùng có kích thước nhỏ nhất
            if (available_regions[i].length < smallest_size) {
                smallest_size = available_regions[i].length;
                best_region = i;
            } else if (available_regions[i].length == smallest_size) {
                // Nếu cùng kích thước, chọn vùng có start_slot thấp nhất
                if (available_regions[i].start_slot < available_regions[best_region].start_slot) {
                    best_region = i;
                }
            }
        }
    }
    
    // Phân bổ slot cho vùng tốt nhất
    if (best_region != -1) {
        int start_slot = available_regions[best_region].start_slot;
        
        // Allocate slots
        for (int hop = 0; hop < req->route_Size - 1; hop++) {
            int from_node = req->route[hop];
            int to_node = req->route[hop + 1];
            
            if (from_node == 0 || to_node == 0) break;
            
            for (int slot = start_slot; slot < start_slot + required_slots; slot++) {
                slot_Table[from_node][to_node][slot] = 1;
            }
        }
        
        // Lưu thông tin allocation cho request
        req->allocated_start_slot = start_slot;
        req->allocated_slots = required_slots;
        
        return 1; // Thành công
    }
    
    return 0; // Blocked
}

// ...existing code...

void first_fit_release(int*** slot_Table, request* req) {
    // Giải phóng các slot đã được phân bổ
    for (int hop = 0; hop < req->route_Size - 1; hop++) {
        int from_node = req->route[hop];
        int to_node = req->route[hop + 1];
        
        if (from_node == 0 || to_node == 0) break;
        
        for (int slot = req->allocated_start_slot; 
             slot < req->allocated_start_slot + req->allocated_slots; slot++) {
            slot_Table[from_node][to_node][slot] = 0;
        }
    }
}

void finish_request_first_fit(int*** slot_Table, request_List* requests, int t) {
    request* now = requests->top;
    request* cash = NULL;
    
    while (now != NULL) {
        if (now->ending_Time - 1 == t) {
            // Giải phóng slots cho request kết thúc
            first_fit_release(slot_Table, now);
            
            cash = now;
            
            // Xóa request khỏi danh sách
            if (now == requests->top) {
                requests->top = now->next;
                if (requests->top != NULL) {
                    requests->top->before = NULL;
                } else {
                    requests->last = NULL;
                }
                now = requests->top;
            } else {
                now->before->next = now->next;
                if (now->next != NULL) {
                    now->next->before = now->before;
                } else {
                    requests->last = now->before;
                }
                now = now->next;
            }
            
            free(cash);
        } else {
            now = now->next;
        }
    }
}

/*
 * Spectrum Fragmentation Index (SFI)
 *
 * Duyet mot lan qua slot_Table tai thoi diem hien tai va tra ve:
 *   - occupied     : tong so slot dang bi chiem (dung cho spectrum utilization)
 *   - sfi_external : External Fragmentation Ratio, trung binh tren cac link
 *                      F_e  = 1 - C_e^max / C_e^free
 *                      SFI  = (1/|E|) * sum_e F_e   (chi tinh link co C_e^free > 0)
 *                    C_e^free: tong so slot trong tren link e
 *                    C_e^max : khoi slot trong lien tiep (contiguous) lon nhat tren link e
 *                    F_e = 0: pho trong hoan toan lien tiep (khong phan manh)
 *                    F_e -> 1: phan manh nghiem trong
 *   - sfi_entropy  : Shannon-entropy fragmentation, trung binh tren cac link
 *                      H_e = - sum_i (D_i / D) * ln(D_i / D)
 *                    D_i: kich thuoc khoi trong thu i, D: tong so slot trong tren link e
 */
// ---------------------------------------------------------------------------
// Path-level (end-to-end) spectrum metrics.
//
// The SFI above is a per-link index: it cannot say whether a demand is actually
// routable, because a slot is only usable if it is free on EVERY link of the
// route.  These two quantities are defined on the route r instead:
//
//   EEC(r) - End-to-end Contiguity: the largest block of slots that is free on
//            all links of r.  The path-level counterpart of the per-link
//            "largest free block".
//   C3(r)  - the capacity of the THREE largest end-to-end free blocks of r.
//            With the 3-slice limit of this architecture a demand of R slots is
//            feasible on r if and only if C3(r) >= R, so this is a direct
//            feasibility measure rather than a geometric proxy for one.
//
// A path-level external fragmentation index is reported alongside them:
//   PFI(r) = 1 - EEC(r) / (number of end-to-end free slots of r)
//
// The routes are the shortest path of every source-destination pair, built once
// by build_metric_paths().
// ---------------------------------------------------------------------------
#define PATH_TOP_BLOCKS 3	// so slice toi da cho mot demand (C3)

static int g_path_node[MAX_NODE + 1][MAX_NODE + 1][MAX_NODE];	// [s][d][i] = nut thu i
static int g_path_hops[MAX_NODE + 1][MAX_NODE + 1];		// so hop, 0 = khong co tuyen

// Chay mot lan sau khi doc topology. Yens() co sua Topology[0][*] nen ben goi
// phai doc lai topology sau khi goi ham nay.
void build_metric_paths(int** Topology, path_s PATH[50][50], int ff) {
	int tmp[MAX_K][MAX_NODE];
	int N = Topology[0][0];

	for (int sdi = 1; sdi <= N; sdi++) {
		for (int ddi = 1; ddi <= N; ddi++) {
			g_path_hops[sdi][ddi] = 0;
			if (sdi == ddi) continue;

			int* src = NULL;
			if (ff == 1) {
				src = PATH[sdi][ddi].path[0];		// duong di doc tu file
			}
			else {
				if (Yens(sdi, ddi, Topology, 1, tmp) < 1) continue;
				src = tmp[0];
			}

			int len = 0;
			while (len < MAX_NODE && src[len] != 0) {
				g_path_node[sdi][ddi][len] = src[len];
				len++;
			}
			g_path_hops[sdi][ddi] = (len >= 2) ? len - 1 : 0;
		}
	}
}

// Trung binh EEC, C3 va PFI tren tat ca cac tuyen tai thoi diem hien tai.
void measure_path_state(int** Topology, int*** slot_Table,
                        double* eec, double* c3, double* pfi) {
	double sum_eec = 0.0, sum_c3 = 0.0, sum_pfi = 0.0;
	int counted = 0;
	int N = Topology[0][0];

	for (int sdi = 1; sdi <= N; sdi++) {
		for (int ddi = 1; ddi <= N; ddi++) {
			int hops = g_path_hops[sdi][ddi];
			if (hops <= 0) continue;

			int free_slots = 0;	// so slot trong suot tuyen
			int run = 0;
			int top[PATH_TOP_BLOCKS] = { 0 };	// 3 khoi lon nhat

			for (int slot = 1; slot <= MAX_SLOTS + 1; slot++) {
				int busy = (slot > MAX_SLOTS);
				if (!busy) {
					// slot chi dung duoc neu trong tren MOI link cua tuyen
					for (int h = 0; h < hops; h++) {
						if (slot_Table[g_path_node[sdi][ddi][h]][g_path_node[sdi][ddi][h + 1]][slot] != 0) {
							busy = 1;
							break;
						}
					}
				}
				if (!busy) {
					free_slots++;
					run++;
				}
				else if (run > 0) {
					// chen run vao top 3
					for (int i = 0; i < PATH_TOP_BLOCKS; i++) {
						if (run > top[i]) {
							for (int j = PATH_TOP_BLOCKS - 1; j > i; j--) top[j] = top[j - 1];
							top[i] = run;
							break;
						}
					}
					run = 0;
				}
			}

			if (free_slots == 0) continue;	// tuyen day: khong tinh vao trung binh

			int c3_route = 0;
			for (int i = 0; i < PATH_TOP_BLOCKS; i++) c3_route += top[i];

			sum_eec += top[0];
			sum_c3 += c3_route;
			sum_pfi += 1.0 - (double)top[0] / (double)free_slots;
			counted++;
		}
	}

	*eec = (counted > 0) ? sum_eec / counted : 0.0;
	*c3 = (counted > 0) ? sum_c3 / counted : 0.0;
	*pfi = (counted > 0) ? sum_pfi / counted : 0.0;
}

void measure_spectrum_state(int** Topology, int*** slot_Table,
                            long long* occupied, double* sfi_external, double* sfi_entropy) {
    long long occupied_slots = 0;
    double sum_external = 0.0;
    double sum_entropy = 0.0;
    int counted_links = 0;

    for (int n = 1; n <= Topology[0][0]; n++) {
        for (int m = 1; m <= Topology[0][0]; m++) {
            if (Topology[n][m] == 0) continue;

            int free_slots = 0;         // C_e^free
            int largest_free_block = 0; // C_e^max
            int run = 0;                // do dai khoi trong dang duyet
            int block_size[MAX_SLOTS / 2 + 2];  // kich thuoc cac khoi trong D_i
            int num_blocks = 0;

            for (int slot = 1; slot <= MAX_SLOTS + 1; slot++) {
                int busy = (slot > MAX_SLOTS) ? 1 : (slot_Table[n][m][slot] != 0);
                if (!busy) {
                    free_slots++;
                    run++;
                } else {
                    if (slot <= MAX_SLOTS) occupied_slots++;
                    if (run > 0) {
                        if (run > largest_free_block) largest_free_block = run;
                        block_size[num_blocks++] = run;
                        run = 0;
                    }
                }
            }

            if (free_slots == 0) continue; // link day: khong tinh vao SFI

            sum_external += 1.0 - (double)largest_free_block / (double)free_slots;

            double entropy = 0.0;
            for (int i = 0; i < num_blocks; i++) {
                double p = (double)block_size[i] / (double)free_slots;
                entropy -= p * log(p);
            }
            sum_entropy += entropy;

            counted_links++;
        }
    }

    *occupied = occupied_slots;
    *sfi_external = (counted_links > 0) ? sum_external / counted_links : 0.0;
    *sfi_entropy = (counted_links > 0) ? sum_entropy / counted_links : 0.0;
}

all_Request_List* read_Requests(int A, int N) {
    printf("%d [Erl]\n", A);
    FILE* fp2;
    char FILE_NAME2[50];

	all_Request_List* top, * now, * cash;
	cash = NULL;
	top = NULL;
	now = NULL;

    int lp_size, source, dest;
    int t_req, t_hold;
    int request_id;
    int i = 0;

    sprintf(FILE_NAME2, "Traffic/traffic_generated_%d_erl.txt", A);

    if ((fp2 = fopen(FILE_NAME2, "r")) == NULL) {
        fprintf(stderr, "error: can't read traffic file '%s'.\n", FILE_NAME2);
        exit(1);
    }

    // Đọc theo format: request_id: source dest size start end
    while (fscanf(fp2, "%d: %d %d %d %d %d", &request_id, &source, &dest, &lp_size, &t_req, &t_hold) != EOF) {
        now = (all_Request_List*)malloc(sizeof(all_Request_List));
        if (cash != NULL) cash->next = now;
        if (i == 0) top = now;
        i++;

        // Lưu thông tin request
        now->source = source + 1;      // Convert to 1-indexed
        now->distination = dest + 1;   // Convert to 1-indexed  
        now->size = lp_size;
        now->start = t_req;
        now->end = t_hold;
        cash = now;
    }
    
    if (now != NULL) {
        now->next = NULL;
    }

	fclose(fp2);

    printf("Successfully read %d requests from '%s'\n", i, FILE_NAME2);
    return top;
}

int main(int argc, char* argv[])
{
	//int* slot_Table[MAX_NODE][MAX_NODE] = { NULL };

	int*** slot_Table;
	slot_Table = (int***)malloc(sizeof(int**) * MAX_NODE);
	for (int hoge = 0; hoge < MAX_NODE; hoge++) {
		slot_Table[hoge] = (int**)malloc(sizeof(int*) * MAX_NODE);
	}
	for (int docomo = 0; docomo < MAX_NODE; docomo++) {
		for (int au = 0; au < MAX_NODE; au++) {
			slot_Table[docomo][au] = NULL;
		}
	}

	int** Topology;
	Topology = (int**)malloc(sizeof(int*) * MAX_NODE);
	for (int hoge = 0; hoge < MAX_NODE; hoge++) {
		Topology[hoge] = (int*)calloc(MAX_NODE, sizeof(int));
	}


	all_Request_List* first_Request = NULL;
	all_Request_List* next_Request = NULL;

	request_List request_Info;
	request_Info.top = NULL;
	request_Info.last = NULL;

	int slicer_Cost[MAX_NODE];
	int slicer = 0;	//Number of slicers installed in the node
	int K = 1;	//Maximum value of K-shortest paths
	int k;
	int route[MAX_K][MAX_NODE] = {};
	int max2;
	int max_s;
	int max_s2;
	int block = 0;
	int max_slices_overall = 0;
	L* lmax;
	L* lcash, * lcash2;
	int g = 0;
	time_t ti, ti2;
	int select = 0;
	int traffic[1] = { 500 };
	int SLICER_loop_end = MAX_SLICE;
	int SLICER_loop_start = 0;
	char FILE_NAME[256];
	//char FILE_NAME2[80];
	double block1, block2, time_tv;
	int bb_t, bb_s;
	double bbp;
	int ff = 2;
	struct timeval tv;
	struct timeval tv2;
	int tvn, tvn2, tvs, tvs2;
	path_s PATH[50][50];
	int M = 100000;

	int BC[50] = {1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50};
	int bc = 50;

	int slicer_Cost_count[MAX_NODE] = { 0 };
	int current_slicer_usage[MAX_NODE] = { 0 };
	int max_slicer_usage[MAX_NODE] = { 0 };
	int peak_usage[MAX_NODE] = { 0 };

	int pg_c = 0;
	int pg = 0;
	int pg_p = 0;
	int cent = 0;
    
    int bc_set = 0;
    int opt;
    int opt_c = 0;
    int fr = 0;
	char usage_file[100] = "";
	
    int algorithm = 0; // 0: First Fit, 1: L-shape, 2: Best Fit, 3: Hybrid, 4: Best-Fit L-shape, 5: L-shape source-only (default is First Fit)
    int traffic_seed = 0;     // -S: traffic seed offset (0 = original fixed seeds)
    int num_runs = 1;         // -R: number of runs per configuration, one traffic seed each
    char result_file[256] = "";	// -o: result file (empty -> the default below)
    int path_metric = -1;	// -P: -1 = chua chi dinh, 1 = tinh chi so path-level, 0 = tat (mac dinh)
    int path_interval = -1;	// -F: chu ky lay mau chi so path-level (-1 = tu dong, 0 = tat)
    int slot_links_metric = 0;	// -C: 1 = tinh slot-links reserved per accepted connection , 0 = tat(mac dinh)
    int sigma_max = 0;	// -X: gioi han so slice toi da moi ket noi (0 = khong gioi han, mac dinh)
    int traffic_type = 1; // 1: uniform (generate_Requests), 2: gen_traffic_unbalance, 3: PO2 (Power-of-2), 4: diagonal
    double alpha_param = 0.7; // Default alpha value for non-uniform traffic
	double d_param = 0.7;     // Default d value for diagonal traffic
    int beta_param = 2;       // Default beta value for diagonal traffic
    
    // while ((opt = getopt(argc, argv, "t:m:s:k:g:b:a:T:A:ipcrlfh")) != -1) {
	// the whole command line is written into every result row, so a row can always
	// be traced back to the exact invocation that produced it.  It has to be built
	// before the "-ls" filtering below rewrites argv.
	char cmd_line[1024] = "";
	for (int i = 0; i < argc; i++) {
		if (strlen(cmd_line) + strlen(argv[i]) + 2 >= sizeof(cmd_line)) break;
		if (i > 0) strcat(cmd_line, " ");
		strcat(cmd_line, argv[i]);
	}

	// "-ls" (L-shape, slicing at the source node only) cannot be a getopt short
	// option: getopt would read it as "-l -s" and steal the slicer argument, so it
	// is detected and removed from argv before the option loop runs.
	int source_only_lshape = 0;
	for (int i = 1; i < argc; i++) {
		if (strcmp(argv[i], "-ls") == 0) {
			source_only_lshape = 1;
			for (int j = i; j < argc - 1; j++) argv[j] = argv[j + 1];
			argc--;
			i--;
		}
	}

	while ((opt = getopt(argc, argv, "t:m:s:k:g:b:a:T:A:D:B:u:S:R:o:F:P:C:X:ipcrlfhL")) != -1) {
        switch (opt) {
			case 'u':
				sprintf(usage_file, "%s", optarg);
				break;
			case 'a':
				M = strtol(optarg, NULL, 10);
				break;
			case 't':
				traffic[0] = strtol(optarg, NULL, 10);
				break;
			case 'm':
				select = strtol(optarg, NULL, 10);
				//opt_c++;
				break;
			case 's':
				slicer = strtol(optarg, NULL, 10);
				opt_c++;
				break;
			case 'k':
				K = strtol(optarg, NULL, 10);
				opt_c++;
				break;
			case 'g':
				g = strtol(optarg, NULL, 10);
				opt_c++;
				break;
			case 'b':
				bc = strtol(optarg, NULL, 10);
				bc_set = 1;
				cent = 1;
				break;
			case 'i':
				ff = 1;
				break;
			case 'p':
				pg_p = 1;
				break;
			case 'c':
				cent = 1;
				break;
			case 'r':
				fr = 1;
				break;
			case 'l':
				algorithm = 1; // L-shape algorithm
				break;
			case 'f':
				algorithm = 2; // Best Fit algorithm
				break;
			case 'h':
				algorithm = 3; // Hybrid algorithm (Best Fit priority + L-shape)
				break;
			case 'L':
				algorithm = 4; // Best-Fit L-shape algorithm
				break;
			case 'S': // which seed
				traffic_seed = strtol(optarg, NULL, 10);
				break;
			case 'R': // number of seeds
				num_runs = strtol(optarg, NULL, 10);
				break;
			case 'o': // result file
				snprintf(result_file, sizeof(result_file), "%s", optarg);
				break;
			case 'F': // chu ky lay mau EEC/C3, tinh theo buoc thoi gian (0 = tat)
				path_interval = strtol(optarg, NULL, 10);
				if (path_interval < 0) path_interval = 0;
				break;
			case 'P': // 1 = tinh chi so path-level, 0 = tat (mac dinh)
				path_metric = (strtol(optarg, NULL, 10) != 0);
				break;
			case 'C': // 1 = tinh slot-links/request (mac dinh), 0 = tat
				slot_links_metric = (strtol(optarg, NULL, 10) != 0);
				break;
			case 'X': // gioi han so slice toi da moi ket noi (0 = khong gioi han, mac dinh)
				sigma_max = strtol(optarg, NULL, 10);
				if (sigma_max < 0) sigma_max = 0;
				break;
			case 'T':
				traffic_type = strtol(optarg, NULL, 10);
				break;
			case 'A': // Alpha parameter for non-uniform traffic
				alpha_param = strtod(optarg, NULL);
				break;
			case 'D': // D parameter for diagonal traffic
                d_param = strtod(optarg, NULL);
                break;
            case 'B': // Beta parameter for diagonal traffic
                beta_param = strtol(optarg, NULL, 10);
                break;
			default:
				printf("error! \'%c\' \'%c\'\n", opt, optopt);
				return 1;
		}
	}

	if (source_only_lshape) algorithm = 5; // L-shape, slicing at the source node only

	// Chi so path-level mac dinh TAT (ton them 2-19% thoi gian chay tuy topology).
	// "-P 1" de bat; "-F n" voi n > 0 cung tu bat vi chi truyen chu ky lay mau
	// ma khong bat thi khong co nghia gi.  "-P 0" tuong minh luon thang.
	if (path_metric < 0) path_metric = (path_interval > 0) ? 1 : 0;

	if (num_runs < 1) num_runs = 1;
	if (num_runs > MAX_SEED_RUNS) {
		printf("[WARN] -R %d is above the limit, using %d.\n", num_runs, MAX_SEED_RUNS);
		num_runs = MAX_SEED_RUNS;
	}
	if (num_runs > 1 && fr == 1) {
		printf("[WARN] -r reads the traffic from a file, so every run of -R %d would be identical.\n", num_runs);
	}

	// 0 keeps the original fixed seeds; other values give an independent
	// traffic realisation (used for multi-seed / confidence-interval runs)
	set_traffic_seed((unsigned)traffic_seed);
	if (num_runs == 1) {
		printf("Traffic seed offset: %d\n", traffic_seed);
	}
	else {
		// the seeds are traffic_seed .. traffic_seed + num_runs - 1, so repeating
		// the same command always replays exactly the same set of traffic samples
		printf("Running %d simulations, traffic seed offsets %d..%d (95%% confidence interval on BBR).\n",
			num_runs, traffic_seed, traffic_seed + num_runs - 1);
	}

	if (algorithm == 0) {
		printf("Using First Fit algorithm.\n");
	}
	else if (algorithm == 1) {
		printf("Using L-shape algorithm.\n");
		
	}
	else if (algorithm == 2) {
		printf("Using Best Fit algorithm.\n");
	}
	else if (algorithm == 3) {
		printf("Using Hybrid algorithm (Best Fit priority + L-shape).\n");
	}
	else if (algorithm == 4) {
		printf("Using Best-Fit L-shape algorithm.\n");
	}
	else if (algorithm == 5) {
		printf("Using L-shape algorithm with slicing at the source node only.\n");
	}

    // Print traffic type being used
    if (traffic_type == 1) {
        printf("Using uniform traffic generator.\n");
    } else if (traffic_type == 2) {
        printf("Using non-uniform UNBALANCED traffic generator (alpha=%.2f).\n", alpha_param);
    } else if (traffic_type == 3) {
        printf("Using PO2 (Power-of-2) traffic generator.\n");
    } else if (traffic_type == 4) {
        printf("Using Diagonal traffic generator (d=%.2f, beta=%d).\n", d_param, beta_param);
    }

	read_Topology(Topology, select);
	// Print topology file name after reading topology
	const char* topo_file = NULL;
	if (select == 1) topo_file = "topologies/Cost239.txt";
	else if (select == 2) topo_file = "topologies/NSFNet.txt";
	else if (select == 3) topo_file = "topologies/JPN48.txt";
	else if (select == 4) topo_file = "topologies/JPN12.txt";
	else if (select == 5) topo_file = "topologies/TMN23.txt";
	else topo_file = "topologies/topology.txt";
	printf("[INFO] Using topology file: %s\n", topo_file);
    
	// Validate parameters
    if (traffic_type == 2) {
        if (alpha_param < 0.0 || alpha_param > 1.0) {
            fprintf(stderr, "Error: Alpha parameter must be between 0.0 and 1.0\n");
            return 1;
        }
    }

    if (traffic_type == 4) {
        if (d_param < 0.0 || d_param > 1.0) {
            fprintf(stderr, "Error: D parameter must be between 0.0 and 1.0\n");
            return 1;
        }
        if (beta_param < 1 || beta_param >= Topology[0][0]) {
            fprintf(stderr, "Error: Beta parameter must be between 1 and %d\n", Topology[0][0] - 1);
            return 1;
        }
    }

	if (opt_c != 3) {
		//printf("1:cost239 2:German17 3:JPN48 4:JPN12 5:BA\n");
		//scanf("%d", &select);
		printf("Enter the number of slicers:\n");
		scanf("%d", &slicer);
		printf("Enter K\n");
		scanf("%d", &K);
		printf("Enter g\n");
		scanf("%d", &g);
		//printf("bcを入力してください\n");
		//scanf("%d", &bc);
		printf("Read path from file？y:1 n:2\n");
		scanf("%d", &ff);
	}

	FILE* fp;

	read_Topology(Topology, select);
	if (ff == 1) {
		read_Path(PATH);
	}

	if (!bc_set && cent == 0) {
		bc = Topology[0][0];
	}

	if(cent==1) read_centrality(BC);

	time(&ti);
	request* cash;

	//sprintf(FILE_NAME, "alg=3_Topo=%d_slicer=%d_k=%d_g=%d_bc=%d_data.csv", select, slicer, K, g, bc);
	if (result_file[0] != '\0') {
		snprintf(FILE_NAME, sizeof(FILE_NAME), "%s", result_file);
	}
	else {
		sprintf(FILE_NAME, "result-round2-1.csv");
	}
	// the aggregated (confidence interval) rows go next to the per-run rows:
	// <result file without .csv>-ci.csv
	char CI_FILE_NAME[300];
	snprintf(CI_FILE_NAME, sizeof(CI_FILE_NAME), "%s", FILE_NAME);
	{
		size_t n = strlen(CI_FILE_NAME);
		if (n > 4 && strcmp(CI_FILE_NAME + n - 4, ".csv") == 0) CI_FILE_NAME[n - 4] = '\0';
		strncat(CI_FILE_NAME, "-ci.csv", sizeof(CI_FILE_NAME) - strlen(CI_FILE_NAME) - 1);
	}
	// per-node slicer occupancy distribution goes next to the result file:
	// <result file without .csv>-slicer-occ.csv
	char SLICER_OCC_FILE_NAME[300];
	snprintf(SLICER_OCC_FILE_NAME, sizeof(SLICER_OCC_FILE_NAME), "%s", FILE_NAME);
	{
		size_t n = strlen(SLICER_OCC_FILE_NAME);
		if (n > 4 && strcmp(SLICER_OCC_FILE_NAME + n - 4, ".csv") == 0) SLICER_OCC_FILE_NAME[n - 4] = '\0';
		strncat(SLICER_OCC_FILE_NAME, "-slicer-occ.csv", sizeof(SLICER_OCC_FILE_NAME) - strlen(SLICER_OCC_FILE_NAME) - 1);
	}
	printf("Result file: %s\n", FILE_NAME);
	if (!path_metric || path_interval == 0) {
		printf("Path-level metrics (EEC/C3/SFI path): OFF (dung -P 1 de bat)\n");
	}
	else if (path_interval > 0) {
		printf("Path-level metrics (EEC/C3/SFI path): ON, lay mau moi %d buoc\n", path_interval);
	}
	else {
		printf("Path-level metrics (EEC/C3/SFI path): ON, chu ky lay mau tu dong (~1000 mau)\n");
	}
	if (slot_links_metric) {
		printf("Slot-links/request metric: ON (dung -C 0 de tat)\n");
	}
	else {
		printf("Slot-links/request metric: OFF (dung -C 1 de bat)\n");
	}
	if (sigma_max > 0) {
		printf("Max slices per connection (sigma_max): %d\n", sigma_max);
	}
	else {
		printf("Max slices per connection (sigma_max): unlimited (0, dung -X <n> de gioi han)\n");
	}
	long result_file_size = -1;
	if ((fp = fopen(FILE_NAME, "r")) != NULL) {
		fseek(fp, 0, SEEK_END);
		result_file_size = ftell(fp);
		fclose(fp);
	}
	if (result_file_size <= 0) {	// khong co file, hoac file rong
		printf("Generate new result file.\n");
		if ((fp = fopen(FILE_NAME, "a")) == NULL) {
			fprintf(stderr, "%s\n", "error: can't read file.");
			exit(1);
		}
		//fprintf(fp, "Traffic:%d[Erl]\n", traffic[l]);
		// parameters first, then the results, then the command; the per-node
		// slicer block is variable length so it stays at the very end
		fprintf(fp, "Traffic load [Erl],Request,Topology,K,Slicer/Node,Gurd Band,BC,Read file option,Algorithm");
		fprintf(fp, ",Traffic type,Alpha,D,Beta,Usage file,Runs,Seed");
		fprintf(fp, ",RBP,Blocked requests,Total Bandwidth,Blocked Bandwidth,BBR,slimulation time");
		fprintf(fp, ",Average Spectrum Utilization,SFI (external),SFI (entropy)");
		fprintf(fp, ",EEC (path),C3 (path),SFI path (external)");
		fprintf(fp, ",Avg slices/request,Max split slices,Avg slot-links/request");
		fprintf(fp, ",Sigma max,Blocked (no spectrum),Blocked (no slicer),Blocked (slice limit)");
		fprintf(fp, ",Command,||--Used slicers/Node-->>");
		fprintf(fp, "\n");
		fclose(fp);
	}

	// one sample per run, used for the mean and the 95% confidence interval
	double bbr_sample[MAX_SEED_RUNS] = { 0.0 };
	double rbp_sample[MAX_SEED_RUNS] = { 0.0 };
	double util_sample[MAX_SEED_RUNS] = { 0.0 };
	double sfi_sample[MAX_SEED_RUNS] = { 0.0 };
	double slice_sample[MAX_SEED_RUNS] = { 0.0 };
	double slot_links_sample[MAX_SEED_RUNS] = { 0.0 };
	double eec_sample[MAX_SEED_RUNS] = { 0.0 };
	double c3_sample[MAX_SEED_RUNS] = { 0.0 };
	double pfi_sample[MAX_SEED_RUNS] = { 0.0 };
	double blk_no_spec_sample[MAX_SEED_RUNS] = { 0.0 };
	double blk_no_slicer_sample[MAX_SEED_RUNS] = { 0.0 };
	double blk_slice_lim_sample[MAX_SEED_RUNS] = { 0.0 };

	// per-node slicer occupancy accumulators across runs (indexed 1..N)
	int initial_slicer_cap[MAX_NODE + 1] = { 0 };
	double node_mean_occ_sum[MAX_NODE + 1] = { 0.0 };
	double node_util_occ_sum[MAX_NODE + 1] = { 0.0 };
	double node_sat_prob_sum[MAX_NODE + 1] = { 0.0 };
	double node_peak_occ_sum[MAX_NODE + 1] = { 0.0 };
	int node_peak_occ_max[MAX_NODE + 1] = { 0 };
	double node_activations_sum[MAX_NODE + 1] = { 0.0 };
	double node_no_slicer_blk_sum[MAX_NODE + 1] = { 0.0 };
	double node_pmf_sum[MAX_NODE + 1][MAX_SLICER_HIST + 1] = { { 0.0 } };

	for (int rep = 0; rep < num_runs; rep++) {

	if (num_runs > 1) {
		set_traffic_seed((unsigned)(traffic_seed + rep));
		printf("\n===== Run %d/%d (traffic seed offset %d) =====\n", rep + 1, num_runs, traffic_seed + rep);
	}

	for (int l = 0; l < sizeof(traffic) / sizeof(traffic[0]); l++) {
		/*
		if ((fp = fopen(FILE_NAME, "a")) == NULL) {
			fprintf(stderr, "%s\n", "error: can't read file.");
			exit(1);
		}
		*/
		read_Topology(Topology, select);
		if (fr == 1) {
			first_Request = read_Requests(traffic[l], Topology[0][0]);
		}
        else {
            // Choose traffic generator based on traffic_type
            if (traffic_type == 2) {
                first_Request = generate_Requests_unbalanced(traffic[l], Topology[0][0], M, alpha_param);
            } else if (traffic_type == 3) {
                first_Request = generate_Requests_PO2(traffic[l], Topology[0][0], M);
            } else if (traffic_type == 4) {
                first_Request = generate_Requests_diagonal(traffic[l], Topology[0][0], M, d_param, beta_param);
            } else {
                first_Request = generate_Requests(traffic[l], Topology[0][0], M);
            }
        }

		/*
		fprintf(fp, "Traffic:%d[Erl]\n", traffic[l]);
		fprintf(fp, "Slicer,BER,Block,Time");
		fprintf(fp, "\n");
		fclose(fp);
		*/


		/*
		sprintf(FILE_NAME2, "alg=3_Topo=%d_%d-%d_k=%d_g=%d_traffic_%dErl_slicer_%d_data.csv", select, SLICER_loop_start, SLICER_loop_end, K, g,traffic[l],slicer);
		if ((fp = fopen(FILE_NAME2, "w")) == NULL) {
			fprintf(stderr, "%s\n", "error: can't read file.");
			exit(1);
		}
		fclose(fp);
		*/

		bool proportional_used = false;
		max_slices_overall = 0;
		block = 0;
		int block_no_spectrum = 0;
		int block_no_slicer = 0;
		int block_slice_limit = 0;
		long long total_slices_accumulated = 0;	// sum of the slice count of every accepted request
		long long total_slot_links_accumulated = 0;	// sum of slot-links reserved by every accepted request
		long long accepted_requests = 0;
		double total_eec_accumulated = 0.0;	// chi so path-level
		double total_c3_accumulated = 0.0;
		double total_pfi_accumulated = 0.0;
		long long path_samples = 0;
		long long total_occupied_slots_accumulated = 0;
		double total_sfi_external_accumulated = 0.0;
		double total_sfi_entropy_accumulated = 0.0;
		long long total_slicer_occ_accumulated[MAX_NODE + 1] = { 0 };
		long long slicer_sat_steps[MAX_NODE + 1] = { 0 };
		long long slicer_occ_hist[MAX_NODE + 1][MAX_SLICER_HIST + 1] = { { 0 } };
		long long no_slicer_block_node[MAX_NODE + 1] = { 0 };
		int sim_steps = 0;
		int num_links = 0;
		for (int n = 1; n <= Topology[0][0]; n++) {
			for (int m = 1; m <= Topology[0][0]; m++) {
				if (Topology[n][m] != 0) {
					num_links++;
				}
			}
		}
		long long total_slots_capacity = (long long)num_links * MAX_SLOTS;

		for (int i = 0; i < MAX_NODE; i++) {
			slicer_Cost[i] = 0;
			slicer_Cost_count[i] = 0;
			current_slicer_usage[i] = 0;
			max_slicer_usage[i] = 0;
		}

		if (strcmp(usage_file, "0") != 0 && read_peak_usage(peak_usage, Topology[0][0], select, usage_file)) {
			proportional_used = true;
			printf("[INFO] Using proportional slicer allocation.\n");
			double total_peak = 0;
			for (int i = 1; i <= Topology[0][0]; i++) {
				total_peak += peak_usage[i];
			}

			int sum_allocated = 0;
			if (total_peak > 0) {
				for (int i = 1; i <= Topology[0][0]; i++) {
					slicer_Cost[i] = (int)std::floor(((double)peak_usage[i] / total_peak) * slicer + 0.5);
					sum_allocated += slicer_Cost[i];
				}
			}

			int remainder = slicer - sum_allocated;
			if (remainder > 0) {
				// Priority 1: nodes with s_i = 0, sorted by peak_usage ratio
				std::vector<int> zero_nodes;
				for (int i = 1; i <= Topology[0][0]; i++) {
					if (slicer_Cost[i] == 0) zero_nodes.push_back(i);
				}
				std::sort(zero_nodes.begin(), zero_nodes.end(), [&](int a, int b) {
					return peak_usage[a] > peak_usage[b];
				});

				for (size_t i = 0; i < zero_nodes.size() && remainder > 0; i++) {
					slicer_Cost[zero_nodes[i]]++;
					remainder--;
				}

				// Priority 2: distribute remaining based on BC rank
				if (remainder > 0) {
					for (int i = 0; i < bc && remainder > 0; i++) {
						slicer_Cost[BC[i]]++;
						remainder--;
					}
				}
			} else if (remainder < 0) {
				// Priority 1: nodes with s_i > 0, remove one from those with largest allocation
				while (remainder < 0) {
					int best_to_trim = -1;
					int max_val = -1;
					for (int i = 1; i <= Topology[0][0]; i++) {
						if (slicer_Cost[i] > max_val) {
							max_val = slicer_Cost[i];
							best_to_trim = i;
						}
					}
					if (best_to_trim != -1 && slicer_Cost[best_to_trim] > 0) {
						slicer_Cost[best_to_trim]--;
						remainder++;
					} else break;
				}
			}
		} else {
			printf("[INFO] Falling back to equal slicer distribution.\n");
			for (int i = 0; i < bc; i++) {
				slicer_Cost[BC[i]] = slicer;
			}

			// printf("\nInitial Slicer Allocation (Capacity) per Node:\n");
			// for (int i = 1; i <= Topology[0][0]; i++) {
			// 	printf("Node %d: %d\n", i, slicer_Cost[i]);
			// }
			// printf("\n");
		}

		for (int i = 1; i <= Topology[0][0]; i++) {
			initial_slicer_cap[i] = slicer_Cost[i];
		}

		next_Request = first_Request;
		generate_Slots(Topology, slot_Table);
		read_Topology(Topology, select);

		// Chu ky lay mau chi so path-level. Chi so nay dat hon per-link (phai AND
		// tat ca cac link cua tung tuyen) nen khong do moi buoc thoi gian.
		//   -P 0        -> tat han, khong dung tuyen, khong lay mau nao
		//   -F n (n>0)  -> do moi n buoc
		//   mac dinh    -> tu dong, nham ~PATH_TARGET_SAMPLES mau trai deu ca lan chay
		int path_sample_every = 0;
		if (path_metric && path_interval != 0) {
			path_sample_every = path_interval;
			if (path_interval < 0) {		// tu dong
				const int PATH_TARGET_SAMPLES = 1000;
				long long span = 0;
				for (all_Request_List* q = first_Request; q != NULL; q = q->next) span = q->start;
				path_sample_every = (int)(span / PATH_TARGET_SAMPLES);
				if (path_sample_every < 1) path_sample_every = 1;
			}

			// tuyen dung cho EEC/C3: duong ngan nhat cua moi cap nguon-dich.
			// Yens() sua Topology[0][*] nen phai doc lai topology ngay sau do.
			build_metric_paths(Topology, PATH, ff);
			read_Topology(Topology, select);
		}
		time(&ti2);
		gettimeofday(&tv, NULL);
		request_Info.top = NULL;
		request_Info.last = NULL;
		bb_t = 0;
		bb_s = 0;

		for (int t = next_Request->start;; t++) {
			if (next_Request != NULL && next_Request->start == t) {
				while (next_Request != NULL && next_Request->start == t) {

					if (pg_p == 1) {
						pg_c++;
						if ((double)pg_c / M > (double)pg / 100) {
							// fflush is required: when stdout is redirected to a file or a
							// pipe it is fully buffered, so without it no progress shows up
							// until the run finishes.
							printf("%d%%\n", pg);
							fflush(stdout);
							pg++;
						}
					}

					cash = request_Info.last;
					request_Info.last = new_request(next_Request->size, next_Request->start, 
						next_Request->start + next_Request->end, next_Request->source, 
						next_Request->distination, request_Info.last);
					bb_t += request_Info.last->request_Size;
					next_Request = next_Request->next;
					
					// Tính đường đi
					if (ff == 2) {
						k = Yens(request_Info.last->source, request_Info.last->distination, Topology, K, route);
					} else {
						k = K;
						for (int docomo = 0; docomo < K; docomo++) {
							for (int au = 0; au < MAX_NODE; au++) {
								route[docomo][au] = PATH[request_Info.last->source][request_Info.last->distination].path[docomo][au];
							}
						}
					}
					
					int allocation_success = 0;
					int block_reason = MASTER_ERR_NO_SPECTRUM;
					int block_failed_node = 0;
					
					if (algorithm == 0) {
                        
						// Sử dụng First Fit Algorithm
						for (int s = 0; s < k && !allocation_success; s++) {
							// Copy route information
							for (int j = 0; j < MAX_NODE; j++) {
								request_Info.last->route[j] = route[s][j];
								if (route[s][j] != 0) request_Info.last->route_Size = j + 1;
							}
							
							if (first_fit_allocation(Topology, slot_Table, request_Info.last, g)) {
								allocation_success = 1;
								request_Info.last->algorithm_used = 0;
								break;
							}
						}
					} else if (algorithm == 2) {
                        
						// Sử dụng Best Fit Algorithm
						for (int s = 0; s < k && !allocation_success; s++) {
							// Copy route information
							for (int j = 0; j < MAX_NODE; j++) {
								request_Info.last->route[j] = route[s][j];
								if (route[s][j] != 0) request_Info.last->route_Size = j + 1;
							}
							
							if (best_fit_allocation(Topology, slot_Table, request_Info.last, g)) {
								allocation_success = 1;
								request_Info.last->algorithm_used = 2;
								break;
							}
						}
					} else if (algorithm == 1 || algorithm == 4 || algorithm == 5) {

						// Sử dụng L-shape Algorithm (1: L lớn nhất, 4: best-fit, 5: chỉ slice tại source)
						int l_mode = (algorithm == 4) ? 1 : ((algorithm == 5) ? 2 : 0);
						max_s = MAX_NODE * MAX_SLICE;
						for (int s = 0; s < k; s++) {
							for (int j = 0; j < MAX_NODE; j++) {
								request_Info.last->route[j] = route[s][j];
								request_Info.last->route_k[j][s] = route[s][j];
								if (route[s][j] != 0) request_Info.last->route_Size = j;
							}

							int failed_node = 0;
							max2 = master(slicer_Cost, Topology, slot_Table, s, g, request_Info.last, l_mode, sigma_max, &failed_node);
							if (max2 < max_s && max2 >= 0) {
								max_s = max2;
								max_s2 = s;
							} else if (max2 < 0) {
								if (block_reason == MASTER_ERR_NO_SPECTRUM && max2 != MASTER_ERR_NO_SPECTRUM) {
									block_reason = max2;
									block_failed_node = failed_node;
								}
							}
						}
						
						if (max_s == MAX_NODE * MAX_SLICE) {
							// Request bị block trong L-shape
							allocation_success = 0;
						} else {
							allocation_success = 1;
							request_Info.last->algorithm_used = 1;
							
							// Cập nhật route với path tốt nhất
							for (int j = 0; j < MAX_NODE; j++) {
								request_Info.last->route[j] = route[max_s2][j];
								if (route[max_s2][j] != 0) request_Info.last->route_Size = j;
							}

							request_Info.last->max_s2 = max_s2;
							lmax = request_Info.last->A[max_s2];

							// Allocate slots theo L-shape algorithm
							while (lmax != NULL) {
								for (int docomo = lmax->lf; docomo < request_Info.last->route_Size; docomo++) {
									if (lmax->ls == 0) {
										if (docomo < lmax->lp) {
											for (int au = lmax->lb; au < lmax->lb + lmax->lm + lmax->lt; au++) {
												slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
											}
										} else {
											for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
												slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
											}
										}
									} else {
										if (docomo < lmax->lp) {
											for (int au = lmax->lb - lmax->lt; au < lmax->lb + lmax->lm; au++) {
												slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
											}
										} else {
											for (int au = lmax->lb; au < (lmax->lb + lmax->lm); au++) {
												slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
											}
										}
									}
								}
								lmax = lmax->next;
							}

							// Cập nhật slicer cost
							for (int au = 0; au < MAX_NODE; au++) {
								int node_idx = request_Info.last->route_k[au][max_s2];
								slicer_Cost[node_idx] -= request_Info.last->slicer[au][max_s2];
								slicer_Cost_count[node_idx] += request_Info.last->slicer[au][max_s2];
								current_slicer_usage[node_idx] += request_Info.last->slicer[au][max_s2];
								if (current_slicer_usage[node_idx] > max_slicer_usage[node_idx]) {
									max_slicer_usage[node_idx] = current_slicer_usage[node_idx];
								}
							}
						}
					}
					
					else {
                        
						// Sử dụng L-shape Algorithm with Best Fit priority
						max_s = MAX_NODE * MAX_SLICE;
						int best_fit_tried = 0;

						// First, try Best Fit on all paths to see if there are enough slots
						for (int s = 0; s < k && !allocation_success; s++) {
							// Copy route information for Best Fit
							for (int j = 0; j < MAX_NODE; j++) {
								request_Info.last->route[j] = route[s][j];
								if (route[s][j] != 0) request_Info.last->route_Size = j + 1;
							}
							
							if (best_fit_allocation(Topology, slot_Table, request_Info.last, g)) {
								allocation_success = 1;
								request_Info.last->algorithm_used = 2; // Best Fit successful
								best_fit_tried = 1;
								//printf("Best Fit successful - sufficient slots available\n");
								break;
							}
						}
						// If Best Fit failed on all paths, try L-shape algorithm
						if (!allocation_success) {
							//printf("Best Fit failed - trying L-shape algorithm\n");
							
							for (int s = 0; s < k; s++) {
								for (int j = 0; j < MAX_NODE; j++) {
									request_Info.last->route[j] = route[s][j];
									request_Info.last->route_k[j][s] = route[s][j];
									if (route[s][j] != 0) request_Info.last->route_Size = j;
								}
								
								int failed_node = 0;
								max2 = master(slicer_Cost, Topology, slot_Table, s, g, request_Info.last, 0, sigma_max, &failed_node);
								if (max2 < max_s && max2 >= 0) {
									max_s = max2;
									max_s2 = s;
								} else if (max2 < 0) {
									if (block_reason == MASTER_ERR_NO_SPECTRUM && max2 != MASTER_ERR_NO_SPECTRUM) {
										block_reason = max2;
										block_failed_node = failed_node;
									}
								}
							}
							
							if (max_s == MAX_NODE * MAX_SLICE) {
								// L-shape algorithm also failed
								allocation_success = 0;
								//printf("L-shape algorithm also failed - request blocked\n");
							} else {
								// L-shape algorithm succeeded
								allocation_success = 1;
								request_Info.last->algorithm_used = 1;
								//printf("L-shape algorithm successful\n");
								
								// Cập nhật route với path tốt nhất
								for (int j = 0; j < MAX_NODE; j++) {
									request_Info.last->route[j] = route[max_s2][j];
									if (route[max_s2][j] != 0) request_Info.last->route_Size = j;
								}

								request_Info.last->max_s2 = max_s2;
								lmax = request_Info.last->A[max_s2];

								// Allocate slots theo L-shape algorithm
								while (lmax != NULL) {
									for (int docomo = lmax->lf; docomo < request_Info.last->route_Size; docomo++) {
										if (lmax->ls == 0) {
											if (docomo < lmax->lp) {
												for (int au = lmax->lb; au < lmax->lb + lmax->lm + lmax->lt; au++) {
													slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
												}
											} else {
												for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
													slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
												}
											}
										} else {
											if (docomo < lmax->lp) {
												for (int au = (lmax->lb - lmax->lt); au < lmax->lb + lmax->lm; au++) {
													slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
												}
											} else {
												for (int au = lmax->lb; au < (lmax->lb + lmax->lm); au++) {
													slot_Table[request_Info.last->route[docomo]][request_Info.last->route[docomo + 1]][au] = 1;
												}
											}
										}
									}
									lmax = lmax->next;
								}

								// Cập nhật slicer cost
								for (int au = 0; au < MAX_NODE; au++) {
									int node_idx = request_Info.last->route_k[au][max_s2];
									slicer_Cost[node_idx] -= request_Info.last->slicer[au][max_s2];
									slicer_Cost_count[node_idx] += request_Info.last->slicer[au][max_s2];
									current_slicer_usage[node_idx] += request_Info.last->slicer[au][max_s2];
									if (current_slicer_usage[node_idx] > max_slicer_usage[node_idx]) {
										max_slicer_usage[node_idx] = current_slicer_usage[node_idx];
									}
								}
							}
						}
					} 

                    // Xử lý kết quả allocation
                    if (!allocation_success) {
                        // Request bị block
                        bb_s += request_Info.last->request_Size;
                        if (request_Info.last->before != NULL) request_Info.last->before->next = NULL;
                        // Cleanup L structures nếu có
                        if (algorithm == 1 || algorithm == 4 || algorithm == 5) {
                            for (int j = 0; request_Info.last->A[j] != NULL; j++) {
                                lcash = request_Info.last->A[j];
                                while (lcash != NULL) {
                                    lcash2 = lcash->next;
                                    free(lcash);
                                    lcash = lcash2;
                                }
                            }
                        }
                        free(request_Info.last);
                        request_Info.last = cash;
                        block++;
                        if (block_reason == MASTER_ERR_NO_SLICER) {
                            block_no_slicer++;
                            if (block_failed_node >= 1 && block_failed_node <= Topology[0][0]) {
                                no_slicer_block_node[block_failed_node]++;
                            }
                        } else if (block_reason == MASTER_ERR_SLICE_LIMIT) {
                            block_slice_limit++;
                        } else {
                            block_no_spectrum++;
                        }
                    } else {
                        // Request được accept
                        if (request_Info.top == NULL) request_Info.top = request_Info.last;
                        int current_req_slices = 1;
                        if (request_Info.last->algorithm_used == 1) { // L-shape
                            current_req_slices = max_s + 1;
                        }
                        if (slot_links_metric) {
                            long long current_req_slot_links = 0;
                            if (request_Info.last->algorithm_used == 1) { // L-shape
                                for (L* lnode = request_Info.last->A[request_Info.last->max_s2]; lnode != NULL; lnode = lnode->next) {
                                    current_req_slot_links += (long long)(request_Info.last->route_Size - lnode->lf) * lnode->lm
                                                            + (long long)(lnode->lp - lnode->lf) * lnode->lt;
                                }
                            } else { // First Fit or Best Fit (contiguous block across all hops)
                                int hops = 0;
                                for (int hop = 0; hop < request_Info.last->route_Size - 1; hop++) {
                                    if (request_Info.last->route[hop] == 0 || request_Info.last->route[hop + 1] == 0) break;
                                    hops++;
                                }
                                current_req_slot_links = (long long)hops * request_Info.last->allocated_slots;
                            }
                            total_slot_links_accumulated += current_req_slot_links;
                        }
                        if (current_req_slices > max_slices_overall) {
                            max_slices_overall = current_req_slices;
                        }
                        // a request that is never cut counts as 1 slice, so the average
                        // is 1.0 when no request is split at all
                        total_slices_accumulated += current_req_slices;
                        accepted_requests++;
                    }
                }
            } 
            else if (next_Request == NULL && request_Info.top == NULL) {
                // All requests have been injected AND every active request has been
                // released -> the simulation is really finished. Breaking as soon as the
                // last request was injected would leave the still-running requests
                // unaccounted for in the spectrum/fragmentation statistics.
                break;
            }
		
            // Sử dụng hàm finish request phù hợp
			if (algorithm == 0 || algorithm == 2) {
				finish_request_first_fit(slot_Table, &request_Info, t);
			} else {
				// Cho cả L-shape và Best Fit priority
				request* temp_req = request_Info.top;
				int has_mixed_algorithms = 0;
				
				// Check if we have mixed algorithm usage
				while (temp_req != NULL) {
					if (temp_req->ending_Time - 1 == t) {
						if (temp_req->algorithm_used == 2) { // Best Fit was used
							has_mixed_algorithms = 1;
							break;
						}
					}
					temp_req = temp_req->next;
				}
				
				if (has_mixed_algorithms) {
					// Xử lý mixed: một số request dùng Best Fit, một số dùng L-shape
					request* now = request_Info.top;
					request* cash_finish = NULL;
					
					while (now != NULL) {
						if (now->ending_Time - 1 == t) {
							if (now->algorithm_used == 2) {
								// Best Fit - giải phóng theo first fit
								first_fit_release(slot_Table, now);
							} else {
								// L-shape - giải phóng theo L-shape
								lmax = now->A[now->max_s2];
								while (lmax != NULL) {
									for (int docomo = lmax->lf; docomo < now->route_Size; docomo++) {
										if (lmax->ls == 0) {
											if (docomo < lmax->lp) {
												for (int au = lmax->lb; au < lmax->lb + lmax->lm + lmax->lt; au++) {
													slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
												}
											} else {
												for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
													slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
												}
											}
										} else {
											if (docomo < lmax->lp) {
												for (int au = lmax->lb - lmax->lt; au < lmax->lb + lmax->lm; au++) {
													slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
												}
											} else {
												for (int au = lmax->lb; au < lmax->lb + lmax->lm; au++) {
													slot_Table[now->route[docomo]][now->route[docomo + 1]][au] = 0;
												}
											}
										}
									}
									lmax = lmax->next;
								}

								// Restore slicer cost cho L-shape
								for (int au = 0; au < MAX_NODE; au++) {
									slicer_Cost[now->route_k[au][now->max_s2]] += now->slicer[au][now->max_s2];
									current_slicer_usage[now->route_k[au][now->max_s2]] -= now->slicer[au][now->max_s2];
								}

								// Free L structures
								for (int j = 0; now->A[j] != NULL; j++) {
									lmax = now->A[j];
									while (lmax != NULL) {
										L* ca = lmax->next;
										free(lmax);
										lmax = ca;
									}
								}
							}

							// Remove request from list
							cash_finish = now;
							if (now == request_Info.top) {
								request_Info.top = now->next;
								if (request_Info.top != NULL) {
									request_Info.top->before = NULL;
								} else {
									request_Info.last = NULL;
								}
								now = request_Info.top;
							} else {
								now->before->next = now->next;
								if (now->next != NULL) {
									now->next->before = now->before;
								} else {
									request_Info.last = now->before;
								}
								now = now->next;
							}
							free(cash_finish);
						} else {
							now = now->next;
						}
					}
				} else {
					finish_request(slot_Table, slicer_Cost, &request_Info, t, slicer, current_slicer_usage);
				}
			}

			// Measure spectrum utilization + fragmentation at the end of time step t
			long long occupied_at_t = 0;
			double sfi_ext_at_t = 0.0;
			double sfi_ent_at_t = 0.0;
			measure_spectrum_state(Topology, slot_Table, &occupied_at_t, &sfi_ext_at_t, &sfi_ent_at_t);
			if (path_sample_every > 0 && (sim_steps % path_sample_every) == 0) {
				double eec_at_t = 0.0, c3_at_t = 0.0, pfi_at_t = 0.0;
				measure_path_state(Topology, slot_Table, &eec_at_t, &c3_at_t, &pfi_at_t);
				total_eec_accumulated += eec_at_t;
				total_c3_accumulated += c3_at_t;
				total_pfi_accumulated += pfi_at_t;
				path_samples++;
			}
			total_occupied_slots_accumulated += occupied_at_t;
			total_sfi_external_accumulated += sfi_ext_at_t;
			total_sfi_entropy_accumulated += sfi_ent_at_t;
			for (int a = 1; a <= Topology[0][0]; a++) {
				int occ = current_slicer_usage[a];
				total_slicer_occ_accumulated[a] += occ;
				if (initial_slicer_cap[a] > 0 && occ >= initial_slicer_cap[a]) {
					slicer_sat_steps[a]++;
				}
				int bin = (occ < 0) ? 0 : (occ > MAX_SLICER_HIST ? MAX_SLICER_HIST : occ);
				slicer_occ_hist[a][bin]++;
			}
			sim_steps++;
	    }
	
	/*
	do {
		Requests_List_Cash = first_Request;
		first_Request = first_Request->next;
		free(Requests_List_Cash);
	} while (first_Request != NULL);
	*/

	block2 = block;
	block1 = block2 / M;
	bbp = (double)bb_s / bb_t;
	double avg_spectrum_utilization = 0.0;
	if (sim_steps > 0 && total_slots_capacity > 0) {
		avg_spectrum_utilization = (double)total_occupied_slots_accumulated / (sim_steps * total_slots_capacity);
	}
	double avg_eec = 0.0, avg_c3 = 0.0, avg_pfi = 0.0;
	if (path_samples > 0) {
		avg_eec = total_eec_accumulated / path_samples;
		avg_c3 = total_c3_accumulated / path_samples;
		avg_pfi = total_pfi_accumulated / path_samples;
	}
	double avg_slices_per_request = 0.0;
	double avg_slot_links_per_request = 0.0;
	if (accepted_requests > 0) {
		avg_slices_per_request = (double)total_slices_accumulated / accepted_requests;
		if (slot_links_metric) {
			avg_slot_links_per_request = (double)total_slot_links_accumulated / accepted_requests;
		}
	}
	double avg_sfi_external = 0.0;
	double avg_sfi_entropy = 0.0;
	if (sim_steps > 0) {
		avg_sfi_external = total_sfi_external_accumulated / sim_steps;
		avg_sfi_entropy = total_sfi_entropy_accumulated / sim_steps;
	}
	if ((fp = fopen(FILE_NAME, "a")) == NULL) {
		fprintf(stderr, "%s\n", "error: can't read file.");
		exit(1);
	}
	gettimeofday(&tv2, NULL);
	tvs2 = tv2.tv_sec;
	tvn2 = tv2.tv_usec;
	tvs = tv.tv_sec;
	tvn = tv.tv_usec;
	time_tv = (double)tvs2 + (double)tvn2 / 1000000;
	time_tv = (double)(time_tv - ((double)tvs + (double)tvn / 1000000));
	int spr = slicer;
	printf("%d %e %d %f %d %d %e\n", spr, block1, block, time_tv, bb_t, bb_s, bbp);
	{
		double blk_denom = (block > 0) ? (double)block : 1.0;
		printf("Blocking causes (total %d): no spectrum = %d (%.2f%%), no slicer = %d (%.2f%%), slice limit = %d (%.2f%%)\n",
			block,
			block_no_spectrum, 100.0 * block_no_spectrum / blk_denom,
			block_no_slicer, 100.0 * block_no_slicer / blk_denom,
			block_slice_limit, 100.0 * block_slice_limit / blk_denom);
	}
	printf("Max split slices: %d\n", max_slices_overall);
	printf("Average slices per request: %f (over %lld accepted requests)\n", avg_slices_per_request, accepted_requests);
	if (slot_links_metric) {
		printf("Average slot-links reserved per accepted connection: %f\n", avg_slot_links_per_request);
	}
	else {
		printf("Average slot-links reserved per accepted connection: khong tinh (-C 0), cot tuong ung ghi 0\n");
	}
	printf("Average Spectrum Utilization: %f\n", avg_spectrum_utilization);
	printf("Spectrum Fragmentation Index (external): %f\n", avg_sfi_external);
	printf("Spectrum Fragmentation Index (entropy): %f\n", avg_sfi_entropy);
	if (path_sample_every > 0) {
		printf("Path-level EEC: %f slots   C3: %f slots   SFI path (external): %f   (%lld mau, moi %d buoc)\n",
			avg_eec, avg_c3, avg_pfi, path_samples, path_sample_every);
	}
	else {
		printf("Path-level EEC/C3/SFI path: khong tinh (mac dinh tat, -P 1 de bat), cac cot tuong ung ghi 0\n");
	}

	// keep this run's figures for the multi-seed statistics
	bbr_sample[rep] = bbp;
	rbp_sample[rep] = block1;
	util_sample[rep] = avg_spectrum_utilization;
	sfi_sample[rep] = avg_sfi_external;
	slice_sample[rep] = avg_slices_per_request;
	slot_links_sample[rep] = avg_slot_links_per_request;
	eec_sample[rep] = avg_eec;
	c3_sample[rep] = avg_c3;
	pfi_sample[rep] = avg_pfi;
	blk_no_spec_sample[rep] = (double)block_no_spectrum;
	blk_no_slicer_sample[rep] = (double)block_no_slicer;
	blk_slice_lim_sample[rep] = (double)block_slice_limit;

	// accumulate per-node slicer occupancy statistics for this run
	for (int a = 1; a <= Topology[0][0]; a++) {
		double mean_occ = (sim_steps > 0) ? (double)total_slicer_occ_accumulated[a] / sim_steps : 0.0;
		double util_occ = (initial_slicer_cap[a] > 0) ? mean_occ / initial_slicer_cap[a] : 0.0;
		double sat_prob = 0.0;
		if (sim_steps > 0) {
			if (initial_slicer_cap[a] > 0) {
				sat_prob = (double)slicer_sat_steps[a] / sim_steps;
			} else {
				sat_prob = (algorithm == 0 || algorithm == 2) ? 0.0 : 1.0;
			}
		}
		node_mean_occ_sum[a] += mean_occ;
		node_util_occ_sum[a] += util_occ;
		node_sat_prob_sum[a] += sat_prob;
		node_peak_occ_sum[a] += (double)max_slicer_usage[a];
		if (max_slicer_usage[a] > node_peak_occ_max[a]) {
			node_peak_occ_max[a] = max_slicer_usage[a];
		}
		node_activations_sum[a] += (double)slicer_Cost_count[a];
		node_no_slicer_blk_sum[a] += (double)no_slicer_block_node[a];
		if (sim_steps > 0) {
			for (int b = 0; b <= MAX_SLICER_HIST; b++) {
				node_pmf_sum[a][b] += (double)slicer_occ_hist[a][b] / sim_steps;
			}
		}
	}
	//fprintf(fp, "%d,%e,%d,%f,%d,%d,%e", slicer, block1, block, time_tv, bb_t, bb_s, bbp);

	fprintf(fp, "%d,%d,%d,%d,%d,%d,%d,%d,%d,", traffic[0], M, select, K, spr, g, bc, ff, algorithm);
	fprintf(fp, "%d,%.3f,%.3f,%d,%s,%d,%d,", traffic_type, alpha_param, d_param, beta_param,
		(usage_file[0] == '\0' ? "-" : usage_file), num_runs, traffic_seed + rep);
	fprintf(fp, "%e,%d,%d,%d,%e,%f,", block1, block, bb_t, bb_s, bbp, time_tv);
	fprintf(fp, "%f,%f,%f,", avg_spectrum_utilization, avg_sfi_external, avg_sfi_entropy);
	fprintf(fp, "%f,%f,%f,", avg_eec, avg_c3, avg_pfi);
	fprintf(fp, "%f,%d,%f,", avg_slices_per_request, max_slices_overall, avg_slot_links_per_request);
	fprintf(fp, "%d,%d,%d,%d,", sigma_max, block_no_spectrum, block_no_slicer, block_slice_limit);
	fprintf(fp, "\"%s\",", cmd_line);

	for (int docomo = 1; docomo <= Topology[0][0]; docomo++) {
		fprintf(fp, "%d,", slicer_Cost_count[docomo]);
	}
	fprintf(fp, "\n");

	fclose(fp);

	// printf("\nPeak Slicer Usage per Node:\n");
	// for (int i = 1; i <= Topology[0][0]; i++) {
	// 	printf("Node %d: %d\n", i, max_slicer_usage[i]);
	// }
	// printf("\n");

	bb_t = 0;
	bb_s = 0;



	while (request_Info.top != NULL) {
		request_Info.last = request_Info.top->next;
		free(request_Info.top);
		request_Info.top = request_Info.last;
	}
	request_Info.last = NULL;

	for (int docomo = 1; docomo <= Topology[0][0]; docomo++) {
		for (int au = 1; au <= Topology[0][0]; au++) {
			if (Topology[docomo][au] != 0) {
				free(slot_Table[docomo][au]);
			}
		}
	}
	if (block == 0) break;
	block = 0;

	next_Request = first_Request;
	for (; next_Request != NULL;) {
		first_Request = next_Request->next;
		free(next_Request);
		next_Request = first_Request;
	}
	next_Request = NULL;
	first_Request = NULL;

	}

	// a run that ends with zero blocking breaks out of the loop above before its
	// own cleanup, so the request list is still allocated here (~40 MB for 1M
	// requests) and has to go before the next seed starts
	next_Request = first_Request;
	while (next_Request != NULL) {
		first_Request = next_Request->next;
		free(next_Request);
		next_Request = first_Request;
	}
	first_Request = NULL;
	next_Request = NULL;

	}	// end of the per-seed run loop

	// Write per-node slicer occupancy distribution (averaged across all num_runs seeds)
	{
		const char* OCC_FILE = SLICER_OCC_FILE_NAME;
		long occ_file_size = -1;
		if ((fp = fopen(OCC_FILE, "r")) != NULL) {
			fseek(fp, 0, SEEK_END);
			occ_file_size = ftell(fp);
			fclose(fp);
		}
		if (occ_file_size <= 0) {
			if ((fp = fopen(OCC_FILE, "a")) != NULL) {
				fprintf(fp, "Traffic load [Erl],Request,Topology,K,Slicer/Node,Gurd Band,BC,Read file option,Algorithm,");
				fprintf(fp, "Traffic type,Alpha,D,Beta,Usage file,Sigma max,Runs,Seed from,Seed to,");
				fprintf(fp, "Node,Slicer capacity,Mean occupancy,Occupancy utilization,Peak occupancy mean,Peak occupancy max,");
				fprintf(fp, "Saturation prob,Total activations mean,No-slicer blocks mean,Occupancy PMF,Command\n");
				fclose(fp);
			}
		}

		printf("\n--- Per-node slicer occupancy (averaged over %d run(s)) ---\n", num_runs);
		printf("%4s %5s %10s %9s %8s %10s %13s %13s\n",
			"Node", "Cap", "MeanOcc", "Util%", "PeakMax", "SatProb%", "Activations", "NoSlicerBlk");
		if ((fp = fopen(OCC_FILE, "a")) != NULL) {
			for (int a = 1; a <= Topology[0][0]; a++) {
				double mean_occ = node_mean_occ_sum[a] / num_runs;
				double util_occ = node_util_occ_sum[a] / num_runs;
				double sat_prob = node_sat_prob_sum[a] / num_runs;
				double peak_mean = node_peak_occ_sum[a] / num_runs;
				double act_mean = node_activations_sum[a] / num_runs;
				double noslic_mean = node_no_slicer_blk_sum[a] / num_runs;

				printf("%4d %5d %10.6f %8.3f%% %8d %9.3f%% %13.1f %13.1f\n",
					a, initial_slicer_cap[a], mean_occ, 100.0 * util_occ,
					node_peak_occ_max[a], 100.0 * sat_prob, act_mean, noslic_mean);

				fprintf(fp, "%d,%d,%d,%d,%d,%d,%d,%d,%d,",
					traffic[0], M, select, K, slicer, g, bc, ff, algorithm);
				fprintf(fp, "%d,%.3f,%.3f,%d,%s,%d,%d,%d,%d,",
					traffic_type, alpha_param, d_param, beta_param,
					(usage_file[0] == '\0' ? "-" : usage_file), sigma_max,
					num_runs, traffic_seed, traffic_seed + num_runs - 1);
				fprintf(fp, "%d,%d,%.6f,%.6f,%.3f,%d,%.6f,%.3f,%.3f,",
					a, initial_slicer_cap[a], mean_occ, util_occ, peak_mean,
					node_peak_occ_max[a], sat_prob, act_mean, noslic_mean);

				int max_bin = initial_slicer_cap[a];
				if (node_peak_occ_max[a] > max_bin) max_bin = node_peak_occ_max[a];
				if (max_bin > MAX_SLICER_HIST) max_bin = MAX_SLICER_HIST;
				for (int b = 0; b <= max_bin; b++) {
					if (b > 0) fprintf(fp, ";");
					fprintf(fp, "%d:%.6f", b, node_pmf_sum[a][b] / num_runs);
				}
				fprintf(fp, ",\"%s\"\n", cmd_line);
			}
			fclose(fp);
		}
		printf("-> per-node slicer occupancy appended to %s\n", OCC_FILE);
	}

	if (num_runs > 1) {
		double bbr_mean = 0.0, rbp_mean = 0.0, util_mean = 0.0, sfi_mean = 0.0, slice_mean = 0.0, slot_links_mean = 0.0;
		double eec_mean = 0.0, c3_mean = 0.0, pfi_mean = 0.0;
		double blk_no_spec_mean = 0.0, blk_no_slicer_mean = 0.0, blk_slice_lim_mean = 0.0;
		for (int i = 0; i < num_runs; i++) {
			bbr_mean += bbr_sample[i];
			rbp_mean += rbp_sample[i];
			util_mean += util_sample[i];
			sfi_mean += sfi_sample[i];
			slice_mean += slice_sample[i];
			slot_links_mean += slot_links_sample[i];
			eec_mean += eec_sample[i];
			c3_mean += c3_sample[i];
			pfi_mean += pfi_sample[i];
			blk_no_spec_mean += blk_no_spec_sample[i];
			blk_no_slicer_mean += blk_no_slicer_sample[i];
			blk_slice_lim_mean += blk_slice_lim_sample[i];
		}
		bbr_mean /= num_runs; rbp_mean /= num_runs;
		util_mean /= num_runs; sfi_mean /= num_runs; slice_mean /= num_runs; slot_links_mean /= num_runs;
		eec_mean /= num_runs; c3_mean /= num_runs; pfi_mean /= num_runs;
		blk_no_spec_mean /= num_runs; blk_no_slicer_mean /= num_runs; blk_slice_lim_mean /= num_runs;
		double rbp_no_spec_mean = blk_no_spec_mean / M;
		double rbp_no_slicer_mean = blk_no_slicer_mean / M;
		double rbp_slice_lim_mean = blk_slice_lim_mean / M;

		double eec_var = 0.0, c3_var = 0.0;
		for (int i = 0; i < num_runs; i++) {
			eec_var += (eec_sample[i] - eec_mean) * (eec_sample[i] - eec_mean);
			c3_var += (c3_sample[i] - c3_mean) * (c3_sample[i] - c3_mean);
		}
		eec_var /= (num_runs - 1);
		c3_var /= (num_runs - 1);

		double bbr_var = 0.0, rbp_var = 0.0, slice_var = 0.0, slot_links_var = 0.0;
		for (int i = 0; i < num_runs; i++) {
			bbr_var += (bbr_sample[i] - bbr_mean) * (bbr_sample[i] - bbr_mean);
			rbp_var += (rbp_sample[i] - rbp_mean) * (rbp_sample[i] - rbp_mean);
			slice_var += (slice_sample[i] - slice_mean) * (slice_sample[i] - slice_mean);
			slot_links_var += (slot_links_sample[i] - slot_links_mean) * (slot_links_sample[i] - slot_links_mean);
		}
		bbr_var /= (num_runs - 1);	// sample variance
		rbp_var /= (num_runs - 1);
		slice_var /= (num_runs - 1);
		slot_links_var /= (num_runs - 1);
		double bbr_sd = sqrt(bbr_var);
		double rbp_sd = sqrt(rbp_var);
		double tc = t_crit_95(num_runs - 1);
		double bbr_ci = tc * bbr_sd / sqrt((double)num_runs);	// half-width
		double rbp_ci = tc * rbp_sd / sqrt((double)num_runs);
		double slice_ci = tc * sqrt(slice_var) / sqrt((double)num_runs);
		double slot_links_ci = tc * sqrt(slot_links_var) / sqrt((double)num_runs);
		double eec_ci = tc * sqrt(eec_var) / sqrt((double)num_runs);
		double c3_ci = tc * sqrt(c3_var) / sqrt((double)num_runs);
		double bbr_lo = bbr_mean - bbr_ci; if (bbr_lo < 0.0) bbr_lo = 0.0;
		double rbp_lo = rbp_mean - rbp_ci; if (rbp_lo < 0.0) rbp_lo = 0.0;

		printf("\n=================== Summary over %d traffic seeds ===================\n", num_runs);
		printf("Traffic %d [Erl], topology %d, algorithm %d, slicer %d, K %d, g %d, sigma_max %d\n",
			traffic[0], select, algorithm, slicer, K, g, sigma_max);
		printf("%5s %6s %16s %16s\n", "run", "seed", "BBR", "RBP");
		for (int i = 0; i < num_runs; i++) {
			printf("%5d %6d %16.6e %16.6e\n", i + 1, traffic_seed + i, bbr_sample[i], rbp_sample[i]);
		}
		printf("--------------------------------------------------------------------\n");
		printf("BBR: mean = %.6e  sd = %.3e  95%% CI = +/- %.3e  [%.6e, %.6e]\n",
			bbr_mean, bbr_sd, bbr_ci, bbr_lo, bbr_mean + bbr_ci);
		printf("RBP: mean = %.6e  sd = %.3e  95%% CI = +/- %.3e  [%.6e, %.6e]\n",
			rbp_mean, rbp_sd, rbp_ci, rbp_lo, rbp_mean + rbp_ci);
		{
			double blk_tot_mean = blk_no_spec_mean + blk_no_slicer_mean + blk_slice_lim_mean;
			double blk_denom = (blk_tot_mean > 0.0) ? blk_tot_mean : 1.0;
			printf("Blocking causes (mean %.1f): no spectrum = %.1f (%.2f%%), no slicer = %.1f (%.2f%%), slice limit = %.1f (%.2f%%)\n",
				blk_tot_mean,
				blk_no_spec_mean, 100.0 * blk_no_spec_mean / blk_denom,
				blk_no_slicer_mean, 100.0 * blk_no_slicer_mean / blk_denom,
				blk_slice_lim_mean, 100.0 * blk_slice_lim_mean / blk_denom);
		}
		printf("Slices/request: mean = %f  95%% CI = +/- %f\n", slice_mean, slice_ci);
		printf("Slot-links/request: mean = %f  95%% CI = +/- %f\n", slot_links_mean, slot_links_ci);
		printf("EEC (path): mean = %f  95%% CI = +/- %f\n", eec_mean, eec_ci);
		printf("C3  (path): mean = %f  95%% CI = +/- %f\n", c3_mean, c3_ci);
		printf("Average Spectrum Utilization: %f     SFI (external): %f     SFI path: %f\n",
			util_mean, sfi_mean, pfi_mean);
		printf("(Student t with %d degrees of freedom, t = %.3f)\n", num_runs - 1, tc);
		printf("====================================================================\n");

		// one aggregated row per configuration, next to the per-run rows in FILE_NAME
		const char* CI_FILE = CI_FILE_NAME;
		long ci_file_size = -1;
		if ((fp = fopen(CI_FILE, "r")) != NULL) {
			fseek(fp, 0, SEEK_END);
			ci_file_size = ftell(fp);
			fclose(fp);
		}
		if (ci_file_size <= 0) {	// khong co file, hoac file rong
			if ((fp = fopen(CI_FILE, "a")) != NULL) {
				fprintf(fp, "Traffic load [Erl],Request,Topology,K,Slicer/Node,Gurd Band,BC,Read file option,Algorithm,");
				fprintf(fp, "Traffic type,Alpha,D,Beta,Usage file,Runs,Seed from,Seed to,");
				fprintf(fp, "BBR mean,BBR sd,BBR CI95 halfwidth,BBR CI95 low,BBR CI95 high,RBP mean,RBP CI95 halfwidth,");
				fprintf(fp, "Utilization mean,SFI (external) mean,");
				fprintf(fp, "EEC (path) mean,EEC CI95 halfwidth,C3 (path) mean,C3 CI95 halfwidth,SFI path (external) mean,");
				fprintf(fp, "Avg slices/request mean,Avg slices/request CI95 halfwidth,Avg slot-links/request mean,Avg slot-links/request CI95 halfwidth,");
				fprintf(fp, "Sigma max,RBP (no spectrum) mean,RBP (no slicer) mean,RBP (slice limit) mean,");
				fprintf(fp, "Blocked (no spectrum) mean,Blocked (no slicer) mean,Blocked (slice limit) mean,Command\n");
				fclose(fp);
			}
		}
		if ((fp = fopen(CI_FILE, "a")) != NULL) {
			fprintf(fp, "%d,%d,%d,%d,%d,%d,%d,%d,%d,",
				traffic[0], M, select, K, slicer, g, bc, ff, algorithm);
			fprintf(fp, "%d,%.3f,%.3f,%d,%s,%d,%d,%d,", traffic_type, alpha_param, d_param, beta_param,
				(usage_file[0] == '\0' ? "-" : usage_file), num_runs, traffic_seed, traffic_seed + num_runs - 1);
			fprintf(fp, "%e,%e,%e,%e,%e,%e,%e,%f,%f,",
				bbr_mean, bbr_sd, bbr_ci, bbr_lo, bbr_mean + bbr_ci, rbp_mean, rbp_ci, util_mean, sfi_mean);
			fprintf(fp, "%f,%f,%f,%f,%f,", eec_mean, eec_ci, c3_mean, c3_ci, pfi_mean);
			fprintf(fp, "%f,%f,%f,%f,", slice_mean, slice_ci, slot_links_mean, slot_links_ci);
			fprintf(fp, "%d,%e,%e,%e,%.3f,%.3f,%.3f,",
				sigma_max, rbp_no_spec_mean, rbp_no_slicer_mean, rbp_slice_lim_mean,
				blk_no_spec_mean, blk_no_slicer_mean, blk_slice_lim_mean);
			fprintf(fp, "\"%s\"\n", cmd_line);
			fclose(fp);
		}
		printf("-> aggregated row appended to %s\n", CI_FILE);
	}

	/*
	if ((fp = fopen(FILE_NAME, "a")) == NULL) {
		fprintf(stderr, "%s\n", "error: can't read file.");
		exit(1);
	}
	printf("%d\n", (int)(time(NULL) - ti));
	fprintf(fp, "\n%d\n", (int)(time(NULL) - ti));
	fclose(fp);
	*/

	/*
	char FILE_NAME3[50];
	sprintf(FILE_NAME3, "route.txt");
	if ((fp = fopen(FILE_NAME3, "w")) == NULL) {
		fprintf(stderr, "%s\n", "error: can't read file.");
		exit(1);
	}

	for (int hoge = 1; hoge <= Topology[0][0]; hoge++) {
		for (int hoge2 = 1; hoge2 <= Topology[0][0]; hoge2++) {
			fprintf(fp, "\n%d to %d\n", hoge, hoge2);
			k = Yens(hoge, hoge2, Topology, K, route);
			for (int hoge3 = 0; hoge3 < k; hoge3++) {
				for (int j = 0; j < MAX_NODE; j++) {
					fprintf(fp, "%d ", route[hoge3][j]);
				}
				fprintf(fp, "\n");
			}
		}
	}
	*/

	for (int hoge = 0; hoge < MAX_NODE; hoge++) {
		free(Topology[hoge]);
	}
	for (int hoge = 0; hoge < MAX_NODE; hoge++) {
		free(slot_Table[hoge]);
	}
	free(slot_Table);

	return 0;
}


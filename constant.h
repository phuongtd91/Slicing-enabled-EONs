#pragma once

#define MAX_SLICE 30
#define MAX_K 10
#define MAX_NODE 50
#define MAX_SLOTS 400
//#define M 10000000


typedef struct L {
    int lf;
    int lb;
    int lm;
    int lp;
    int lt;
    int ls;
    struct L* next;
}L;

typedef struct R {
    int r;
    struct R* next;
}R;

typedef struct path_s {
    int path[MAX_K][MAX_NODE];
}path_s;

//���ݒʐM���̃��N�G�X�g�̃��X�g�\��
typedef struct request {
    int route[MAX_NODE];
    int route_k[MAX_NODE][10];
    int route_Size;
    int request_Size;
    int starting_Time;
    int ending_Time;
    int source;
    int distination;
    L* A[10];
    int max_s2;
    int slicer[MAX_NODE + 1][10];
    
    // Thêm các field cho First Fit
    int allocated_start_slot;
    int allocated_slots;
    int algorithm_used; // 0: First Fit, 1: L-shape
    
    struct request* before;
    struct request* next;
}request;

//�ʐM���̃��N�G�X�g�̃��X�g�̐擪�ƍŌ����ۑ�����\����
typedef struct request_List {
    request* top;
    request* last;
}request_List;

//�p����S���N�G�X�g��ێ�����\����
typedef struct all_Request_List {
    int source;
    int distination;
    int size;
    int start;
    int end;
    struct all_Request_List* next;
}all_Request_List;

// prototype for First Fit algorithm
int first_fit_allocation(int** Topology, int*** slot_Table, request* req, int g);

// prototype for First Exact Fit algorithm
int first_exact_fit_allocation(int** Topology, int*** slot_Table, request* req, int g);


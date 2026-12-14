# g++ hybrid.cpp generate_Requests.cpp -o hybrid
# g++ hybrid.cpp generate_Requests.cpp gen_traffic_unbalance.c -o hybrid
# g++ hybrid.cpp generate_Requests.cpp gen_traffic_unbalance.c -o hybrid
# g++ hybrid.cpp generate_Requests.cpp gen_traffic_unbalance.c gen_traffic_PO2.c -o hybrid
# -O2: nhanh hon ban khong toi uu ~2.5 lan, ket qua khong doi (da kiem tra)
g++ -O2 hybrid.cpp generate_Requests.cpp gen_traffic_unbalance.c gen_traffic_PO2.c gen_traffic_diagonal.c -o hybrid
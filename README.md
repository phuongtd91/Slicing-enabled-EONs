# Spectrum Allocation Simulator for Elastic Optical Networks (EON)

## 1. Objective

This C++ discrete-event simulator evaluates Routing and Spectrum Allocation (**RSA**) algorithms with optical **slicer-assisted spectrum slicing** in Elastic Optical Networks (**EONs**) under both uniform and non-uniform traffic models.

Supported RSA schemes:
- **First Fit** *(default, no algorithm flag)*
- **Best Fit** (`-f`)
- **L-shape** (`-l`): source- and intermediate-node spectrum slicing selecting the largest-area L-shaped region
- **Hybrid** (`-h`): prioritizes contiguous **Best Fit** allocation and falls back to **L-shape** slicing only when no contiguous block is available
- **Best-Fit L-shape** (`-L`): prioritizes the tightest unsliced contiguous block, otherwise selects the L-shape minimizing capacity deficit/excess
- **Source-only L-shape** (`-ls`): restricts spectrum slicing to the source node only

Key performance metrics:
- **BBR** (*Bandwidth Blocking Ratio*) and **RBP** (*Request Blocking Probability*) with **95% Student-$t$ confidence intervals** across multiple random seeds (`-R`).
- **Blocking Cause Breakdown:** `no spectrum`, `no slicer`, and `slice limit` ($\sigma_{\max}$).
- **Spectrum & Fragmentation:** Average Spectrum Utilization (**ASU**), per-link **SFI** (external & entropy), path-level metrics (**EEC, C3, SFI path**), average slices per accepted request, and average **slot-links** reserved per accepted connection.
- **Per-Node Slicer Occupancy Distribution:** time-averaged occupancy, utilization ratio, mean/max peak occupancy, saturation probability $P(t_a = t_{\max})$, full occupancy PMF $P(t_a = k)$, and per-node `no-slicer` blocks.

---

## 2. Build

Requirements: `g++` (Linux/WSL), `bash`.

```bash
./build.sh
```

> **Note:** Link spectrum capacity (`MAX_SLOTS`, default `400`) is defined in `constant.h`. Re-run `./build.sh` after modifying `constant.h`.

---

## 3. Command-Line Options (`./hybrid`)

| Flag | Description | Values / Default |
| :--- | :--- | :--- |
| `-m <id>` | Network topology | `1`: Cost239, `2`: NSFNet, `3`: JPN48, `4`: JPN12, `5`: TMN23 |
| `-t <erl>` | Offered traffic load (Erlang) | default `500` |
| `-a <M>` | Total number of requests per run | default `100000` |
| `-k <K>` | Number of $K$-shortest candidate paths | default `1` |
| `-g <g>` | Guard-band slots per spectral slice | default `0` |
| `-s <n>` | Slicer budget (`-u 0`: per node; `-u <file>`: total network slicers) | required |
| `-u <file>` | Slicer provisioning (`0`: uniform; filename in `peak_slicers_usage/`: proportional) | `0` |
| `-X <n>` | Maximum slices allowed per connection ($\sigma_{\max}$) | `0` (unlimited) |
| Algorithm | `-l` (L-shape), `-f` (Best Fit), `-h` (Hybrid), `-L` (Best-Fit L-shape), `-ls` (Source-only) | default First Fit |
| `-T <type>` | Traffic model | `1`: Uniform, `2`: Unbalanced (`-A <alpha>`), `3`: PO2, `4`: Diagonal (`-D <d> -B <beta>`) |
| `-r` | Read traffic trace from `Traffic/traffic_generated_<t>_erl.txt` instead of generating | off |
| `-R <n>` | Number of independent seed runs (`-S` .. `-S+n-1`) for mean & 95% CI | `1` |
| `-S <seed>` | Starting traffic seed offset | `0` |
| `-P <0\|1>` | Enable/disable path-level metrics (`EEC`, `C3`, `SFI path`); `-F <n>` sets sampling interval | `0` (off) |
| `-C <0\|1>` | Enable/disable `Avg slot-links/request` calculation | `0` (off) |
| `-o <file>` | Output CSV result file path | `result-round2-1.csv` |
| `-p` | Print progress percentages to stdout | off |

---

## 4. Running Simulations


Example: run **Hybrid (`-h`)** on **Cost239 (`-m 1`)** with 8 slicers/node, $K=1$, $g=0$, $\sigma_{\max}=3$, 1,000,000 requests, 20 seeds at 400 Erl:

```bash
./hybrid -s 8 -k 1 -g 0 -m 1 -a 1000000 -u 0 -R 20 -T 1 -h -t 400 -X 3 -p -o result_demo.csv
```


## 5. Output Files

For a configured output path `<name>.csv` (default `result-round2-1.csv`), the simulator generates up to three companion CSV files:

1. **`<name>.csv`**: Per-seed results (configuration parameters, RBP, BBR, ASU, SFI, slices/request, 3-way blocking cause counts, and per-node slicer activation counts).
2. **`<name>-ci.csv`** *(when `-R > 1`)*: Aggregated multi-seed means and 95% confidence intervals per configuration, including mean RBP and block counts for each blocking cause.
3. **`<name>-slicer-occ.csv`**: Per-node slicer occupancy distribution (`Slicer capacity`, `Mean occupancy`, `Occupancy utilization`, `Peak occupancy mean/max`, `Saturation prob`, `Total activations mean`, `No-slicer blocks mean`, and `Occupancy PMF`).

> **Tip:** Use a new `-o` filename (or archive old CSV files) before starting a fresh experiment batch to avoid appending rows to previous results.

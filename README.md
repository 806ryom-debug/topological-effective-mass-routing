# Topological Effective Mass Routing (Decentralized Load Balancing for Static Wireless Ad-Hoc Networks)

A decentralized simulation framework that applies the physical concept of **Effective Mass** from many-body particle dynamics to wireless communication routing, simultaneously resolving the dilemma between **early hub battery depletion** and **routing flapping (chattering)**.

---

## 📌 Background & Problem Statement

Static wireless ad-hoc networks (such as wireless sensor networks) face two fundamental trade-offs:

1. **Hub Battery Depletion Dilemma**: Central "hub" nodes with a high node degree (number of neighbors) k handle disproportionately heavy relay traffic, causing them to exhaust their batteries first and partition the entire network.
2. **Routing Flapping Dilemma**: Dynamically switching routes based on remaining battery levels makes the network overly sensitive to minor energy differences and wireless noise. This triggers rapid route oscillations (flapping), inflating control overhead and accelerating overall network depletion.

### 💡 Proposed Method: Degree-Dependent Effective Mass \(M_{\text{eff}} = 1 + \alpha k\)

In this project, each node's routing preference (relay weight \(w_i\)) is modeled as a dynamical state variable governed by an equation of motion. By assigning a larger **inertial mass (effective mass)** to hubs with higher node degrees \(k_i\), the system stabilizes routing while enabling smooth load handover:

\[M_{\text{eff}, i} \frac{dv_i}{dt} = F_i(B_i, \{B_j\}_{j \in \mathcal{N}_i}) - \gamma v_i + \xi_i(t)\]

\[M_{\text{eff}, i} = 1 + \alpha k_i\]

* **High-Frequency Noise Filtering (Low-Pass Effect)**: Hubs connecting many neighbors carry greater inertia, preventing unnecessary route switching under transient traffic fluctuations and drastically cutting control overhead.
* **Adiabatic Role Handover**: Only when a hub's battery steadily declines does its routing weight \(w_i\) gradually decrease, smoothly transferring hub responsibilities to healthier neighbors.
* **Fully Decentralized Operation**: Each node relies solely on its local node degree \(k_i\) and immediate neighbors' battery states, requiring no central controller.

---

## 📊 Key Simulation Results

### 1. Network Lifetime & Stability vs. Baseline
* **Baseline (Constant Mass M = 1.0)**: Severe routing weight oscillations (flapping) waste energy on control overhead, leading to hub exhaustion and network partition at `t = 621` steps.
* **Proposed (Effective Mass \(M_{\text{eff}} = 1 + \alpha k\))**: Suppresses routing flapping by **over 90%** and extends 100% full-connectivity lifetime to **`t = 1053` steps (~1.7x longer)**.

*(Place comparison figure here: `![Comparison](figures/comparison.png)`)*

### 2. Comparison with Battery-Adaptive Effective Mass (Engineering Trade-Off)
We also evaluated a linearly battery-scaled model \(M_{\text{eff}, i} = 1 + \alpha k_i (B_i / B_0)\). Because inertia drops proportionally as battery depletes, hubs become too light around 50% battery capacity, reintroducing routing flapping (`t = 1029` steps). This reveals a key design principle: **in networks with high route-reconfiguration costs, maintaining high inertia until near-depletion outperforms premature load shedding.**

### 3. Parameter Space Optimization (\(\alpha \times \langle k \rangle\)) & Scaling Law
A 2D grid search averaged over 10 random topologies across inertia coefficient α and communication radius (controlling mean degree \(\langle k \rangle\)) uncovered two critical laws:

* **Optimal Sweet Spot**: Too small an α causes flapping depletion, while too large an α causes "rigidity" (dying hubs cannot shed load fast enough). Network lifetime peaks across a broad plateau around \(\alpha \in [3.5, 8.0]\).
* **Inverse Scaling Law**: The optimal \(\alpha^*\) scales inversely with the average node degree \(\langle k \rangle\), maximizing network lifetime when the mean effective mass product satisfies **\(\alpha^* \langle k \rangle \approx 35 \sim 45\)**.

*(Place heatmap figure here: `![Heatmap](figures/heatmap.png)`)*

### 4. Density-Invariant Self-Normalized Model on Heterogeneous Topologies
Leveraging the inverse scaling law \(\alpha^* \langle k \rangle \approx C\), we formulated a **tuning-free, self-normalized effective mass** using each node's local neighborhood mean degree \(\langle k \rangle_{\text{local}}\):

\[M_{\text{eff}, i} = 1 + C \cdot \frac{k_i}{\langle k \rangle_{\text{local}}} \quad (C \approx 38)\]

Tested on a 40-node heterogeneous topology combining a dense cluster and a sparse region, the self-normalized model extended 90% connectivity lifetime from `t = 652` (Baseline) to **`t = 1159` steps (~1.78x)** and preserved 100% node survival longer mid-simulation—matching the peak performance of a manually tuned fixed-α model (`t = 1169`) without requiring prior density calibration.

*(Place self-normalized figure here: `![Self-Normalized](figures/self_normalized.png)`)*

---

## 🚀 Setup & Usage

### Requirements
* Python 3.8+
* `numpy` / `scipy` / `matplotlib`

```bash
pip install -r requirements.txt
```

### Running Simulations
```bash
# 1. Compare Baseline, Static Mass, and Battery-Adaptive Mass (saves figures/comparison.png)
python sim_comparison.py

# 2. Run 2D grid search over alpha and average degree <k> (saves figures/heatmap.png)
python grid_search.py

# 3. Validate the self-normalized model on a heterogeneous topology (saves figures/self_normalized.png)
python self_normalized_sim.py

# Run headlessly without GUI windows
python self_normalized_sim.py --no-show
```

---

## 📁 Repository Structure

```text
.
├── README.md               # Japanese documentation
├── README_en.md            # English documentation (this file)
├── requirements.txt        # Python dependencies
├── .gitignore              # Git ignore rules
├── sim_comparison.py       # 3-model comparison (Baseline / Static / Battery-Adaptive)
├── grid_search.py          # 2D parameter grid search over alpha and <k>
├── self_normalized_sim.py  # Validation of self-normalized model on heterogeneous networks
└── figures/                # Auto-generated output plots
    ├── comparison.png
    ├── heatmap.png
    └── self_normalized.png
```

---

## 🔮 Future Work
- [ ] **Nonlinear (Sigmoid) Battery Coupling**: Release inertia only when battery drops below a critical threshold (e.g., < 20%).
- [ ] **Sink-Centric Convergecast Traffic**: Test under realistic sensor network traffic converging toward dedicated base stations.
- [ ] **Packet-Level Protocol Integration**: Combine with link-quality metrics (such as ETX) and transmit power control.

---

## 📄 License
# Topological Effective Mass Routing (Decentralized Load Balancing for Static Wireless Ad-Hoc Networks)

A decentralized simulation framework that applies the physical concept of **Effective Mass** from many-body particle dynamics to wireless communication routing, simultaneously resolving the dilemma between **early hub battery depletion** and **routing flapping (chattering)**.

---

## 📌 Background & Problem Statement

Static wireless ad-hoc networks (such as wireless sensor networks) face two fundamental trade-offs:

1. **Hub Battery Depletion Dilemma**: Central "hub" nodes with a high node degree (number of neighbors) k handle disproportionately heavy relay traffic, causing them to exhaust their batteries first and partition the entire network.
2. **Routing Flapping Dilemma**: Dynamically switching routes based on remaining battery levels makes the network overly sensitive to minor energy differences and wireless noise. This triggers rapid route oscillations (flapping), inflating control overhead and accelerating overall network depletion.

### 💡 Proposed Method: Degree-Dependent Effective Mass \(M_{\text{eff}} = 1 + \alpha k\)

In this project, each node's routing preference (relay weight \(w_i\)) is modeled as a dynamical state variable governed by an equation of motion. By assigning a larger **inertial mass (effective mass)** to hubs with higher node degrees \(k_i\), the system stabilizes routing while enabling smooth load handover:

\[M_{\text{eff}, i} \frac{dv_i}{dt} = F_i(B_i, \{B_j\}_{j \in \mathcal{N}_i}) - \gamma v_i + \xi_i(t)\]

\[M_{\text{eff}, i} = 1 + \alpha k_i\]

* **High-Frequency Noise Filtering (Low-Pass Effect)**: Hubs connecting many neighbors carry greater inertia, preventing unnecessary route switching under transient traffic fluctuations and drastically cutting control overhead.
* **Adiabatic Role Handover**: Only when a hub's battery steadily declines does its routing weight \(w_i\) gradually decrease, smoothly transferring hub responsibilities to healthier neighbors.
* **Fully Decentralized Operation**: Each node relies solely on its local node degree \(k_i\) and immediate neighbors' battery states, requiring no central controller.

---

## 📊 Key Simulation Results

### 1. Network Lifetime & Stability vs. Baseline
* **Baseline (Constant Mass M = 1.0)**: Severe routing weight oscillations (flapping) waste energy on control overhead, leading to hub exhaustion and network partition at `t = 621` steps.
* **Proposed (Effective Mass \(M_{\text{eff}} = 1 + \alpha k\))**: Suppresses routing flapping by **over 90%** and extends 100% full-connectivity lifetime to **`t = 1053` steps (~1.7x longer)**.

*(Place comparison figure here: `![Comparison](figures/comparison.png)`)*

### 2. Comparison with Battery-Adaptive Effective Mass (Engineering Trade-Off)
We also evaluated a linearly battery-scaled model \(M_{\text{eff}, i} = 1 + \alpha k_i (B_i / B_0)\). Because inertia drops proportionally as battery depletes, hubs become too light around 50% battery capacity, reintroducing routing flapping (`t = 1029` steps). This reveals a key design principle: **in networks with high route-reconfiguration costs, maintaining high inertia until near-depletion outperforms premature load shedding.**

### 3. Parameter Space Optimization (\(\alpha \times \langle k \rangle\)) & Scaling Law
A 2D grid search averaged over 10 random topologies across inertia coefficient α and communication radius (controlling mean degree \(\langle k \rangle\)) uncovered two critical laws:

* **Optimal Sweet Spot**: Too small an α causes flapping depletion, while too large an α causes "rigidity" (dying hubs cannot shed load fast enough). Network lifetime peaks across a broad plateau around \(\alpha \in [3.5, 8.0]\).
* **Inverse Scaling Law**: The optimal \(\alpha^*\) scales inversely with the average node degree \(\langle k \rangle\), maximizing network lifetime when the mean effective mass product satisfies **\(\alpha^* \langle k \rangle \approx 35 \sim 45\)**.

*(Place heatmap figure here: `![Heatmap](figures/heatmap.png)`)*

### 4. Density-Invariant Self-Normalized Model on Heterogeneous Topologies
Leveraging the inverse scaling law \(\alpha^* \langle k \rangle \approx C\), we formulated a **tuning-free, self-normalized effective mass** using each node's local neighborhood mean degree \(\langle k \rangle_{\text{local}}\):

\[M_{\text{eff}, i} = 1 + C \cdot \frac{k_i}{\langle k \rangle_{\text{local}}} \quad (C \approx 38)\]

Tested on a 40-node heterogeneous topology combining a dense cluster and a sparse region, the self-normalized model extended 90% connectivity lifetime from `t = 652` (Baseline) to **`t = 1159` steps (~1.78x)** and preserved 100% node survival longer mid-simulation—matching the peak performance of a manually tuned fixed-α model (`t = 1169`) without requiring prior density calibration.

*(Place self-normalized figure here: `![Self-Normalized](figures/self_normalized.png)`)*

---

## 🚀 Setup & Usage

### Requirements
* Python 3.8+
* `numpy` / `scipy` / `matplotlib`

```bash
pip install -r requirements.txt
```

### Running Simulations
```bash
# 1. Compare Baseline, Static Mass, and Battery-Adaptive Mass (saves figures/comparison.png)
python sim_comparison.py

# 2. Run 2D grid search over alpha and average degree <k> (saves figures/heatmap.png)
python grid_search.py

# 3. Validate the self-normalized model on a heterogeneous topology (saves figures/self_normalized.png)
python self_normalized_sim.py

# Run headlessly without GUI windows
python self_normalized_sim.py --no-show
```

---

## 📁 Repository Structure

```text
.
├── README.md               # Japanese documentation
├── README_en.md            # English documentation (this file)
├── requirements.txt        # Python dependencies
├── .gitignore              # Git ignore rules
├── sim_comparison.py       # 3-model comparison (Baseline / Static / Battery-Adaptive)
├── grid_search.py          # 2D parameter grid search over alpha and <k>
├── self_normalized_sim.py  # Validation of self-normalized model on heterogeneous networks
└── figures/                # Auto-generated output plots
    ├── comparison.png
    ├── heatmap.png
    └── self_normalized.png
```

---

## 🔮 Future Work
- [ ] **Nonlinear (Sigmoid) Battery Coupling**: Release inertia only when battery drops below a critical threshold (e.g., < 20%).
- [ ] **Sink-Centric Convergecast Traffic**: Test under realistic sensor network traffic converging toward dedicated base stations.
- [ ] **Packet-Level Protocol Integration**: Combine with link-quality metrics (such as ETX) and transmit power control.

---

## 📄 License
This project is licensed under the **GNU Affero General Public License v3.0 (AGPL-3.0)** - see the [LICENSE](LICENSE) file for details.



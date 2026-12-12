# Topological Effective Mass Routing
# Copyright (C) 2026 <806ryom-debug>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.import argparse

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components


def parse_args():
    parser = argparse.ArgumentParser(
        description="Validate Self-Normalized Effective Mass M_eff = 1 + C * (k_i / <k>_local) on heterogeneous topologies."
    )
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    parser.add_argument("--steps", type=int, default=1400, help="Total simulation steps (default: 1400)")
    parser.add_argument("--radius", type=float, default=22.0, help="Communication radius in meters (default: 22.0)")
    parser.add_argument("--alpha", type=float, default=5.0, help="Fixed alpha for standard model (default: 5.0)")
    parser.add_argument("--c-const", type=float, default=38.0, help="Dimensionless constant C for self-normalized model (default: 38.0)")
    parser.add_argument("--out", type=str, default="figures/self_normalized.png", help="Output figure path")
    parser.add_argument("--no-show", action="store_true", help="Save figure without opening GUI window")
    return parser.parse_args()


def generate_heterogeneous_topology(seed, area=100.0):
    """
    Generate a heterogeneous network with:
      - Left side: High-density cluster (24 nodes, high <k>)
      - Right side: Low-density sparse region (14 nodes, low <k>)
      - Center: Bridge nodes connecting both regions (2 nodes)
    Total: 40 nodes
    """
    rng = np.random.default_rng(seed)
    dense_cluster = rng.uniform([8.0, 20.0], [42.0, 80.0], (24, 2))
    sparse_region = rng.uniform([55.0, 10.0], [95.0, 90.0], (14, 2))
    bridges = np.array([[47.0, 42.0], [50.0, 62.0]])
    return np.vstack([dense_cluster, sparse_region, bridges])


def compute_metrics(active_pos, active_vel, n_total, comm_radius):
    n_alive = len(active_pos)
    if n_alive == 0:
        return 0.0, 0, 0.0

    dist_dd = cdist(active_pos, active_pos)
    adj = (dist_dd < comm_radius) & (dist_dd > 0)
    _, labels = connected_components(csgraph=adj, directed=False, return_labels=True)
    _, counts = np.unique(labels, return_counts=True)
    giant_comp = (np.max(counts) / n_total) * 100.0
    flapping = float(np.mean(np.abs(active_vel)))
    return giant_comp, n_alive, flapping


def run_heterogeneous_sim(mode, args):
    """
    mode:
      - 'baseline'   : M_eff = 1.0
      - 'fixed'      : M_eff = 1 + alpha * k_i
      - 'normalized' : M_eff = 1 + C * (k_i / <k>_local)
    """
    rng = np.random.default_rng(args.seed + 100)
    pos = generate_heterogeneous_topology(args.seed)
    n_nodes = len(pos)

    dt = 0.2
    init_battery = 100.0
    base_drain = 0.02
    relay_drain = 0.06
    flap_drain = 1.15

    k_relief = 2.0
    k_support = 1.3
    sigma = 0.18

    weight = np.ones(n_nodes) * 0.5
    vel = np.zeros(n_nodes)
    battery = np.ones(n_nodes) * init_battery

    conn_hist, alive_hist, flap_hist = [], [], []

    for _ in range(args.steps):
        alive_idx = np.where(battery > 0)[0]
        n_alive = len(alive_idx)
        if n_alive == 0:
            conn_hist.append(0.0)
            alive_hist.append(0)
            flap_hist.append(0.0)
            continue

        active_pos = pos[alive_idx]
        active_w = weight[alive_idx]
        active_bat = battery[alive_idx]

        dist_dd = cdist(active_pos, active_pos)
        adj = (dist_dd < args.radius) & (dist_dd > 0)
        k_conn = np.sum(adj, axis=1).astype(float)

        # Effective Mass calculation
        if mode == "baseline":
            m_eff = np.ones(n_alive)
        elif mode == "fixed":
            m_eff = 1.0 + args.alpha * k_conn
        elif mode == "normalized":
            # Local average degree <k>_local including self (avoids division by zero)
            neighbor_k_sum = adj @ k_conn + k_conn
            k_local_avg = neighbor_k_sum / (k_conn + 1.0)
            rel_degree = np.where(k_local_avg > 0, k_conn / k_local_avg, 0.0)
            m_eff = 1.0 + args.c_const * rel_degree
        else:
            raise ValueError(f"Unknown mode: {mode}")

        # 1. Traffic load
        w_neighbor_sum = adj @ active_w
        inv_w_sum = np.where(w_neighbor_sum > 0, 1.0 / (w_neighbor_sum + 1e-5), 0.0)
        traffic_load = active_w * (adj @ inv_w_sum)

        # 2. Battery drain
        active_vel = vel[alive_idx]
        drain = base_drain + relay_drain * traffic_load + flap_drain * np.abs(active_vel)
        active_bat = np.maximum(0.0, active_bat - drain)
        battery[alive_idx] = active_bat

        # 3. Virtual forces
        has_neighbors = k_conn > 0
        avg_neighbor_bat = np.where(
            has_neighbors, (adj @ active_bat) / np.maximum(k_conn, 1.0), active_bat
        )
        bat_diff = (active_bat - avg_neighbor_bat) / init_battery

        impulses = np.where(bat_diff < 0, k_relief * bat_diff, k_support * bat_diff)
        impulses = np.where(has_neighbors, impulses + rng.normal(0, sigma, n_alive), 0.0)

        # 4. Equation of motion
        active_vel = 0.75 * active_vel + (impulses / m_eff) * dt
        active_w = np.clip(active_w + active_vel * dt, 0.05, 1.0)

        weight[alive_idx] = active_w
        vel[alive_idx] = active_vel

        g_conn, n_alv, flp = compute_metrics(active_pos, active_vel, n_nodes, args.radius)
        conn_hist.append(g_conn)
        alive_hist.append(n_alv)
        flap_hist.append(flp)

    return pos, battery, conn_hist, alive_hist, flap_hist


def first_drop_step(conn_hist, threshold=90.0):
    arr = np.array(conn_hist)
    drops = np.where(arr < threshold)[0]
    return int(drops[0]) if len(drops) > 0 else len(arr)


def plot_topology(ax, pos, bat, radius, title, color_alive):
    ax.set_title(title, fontsize=11, fontweight="bold")
    alive = bat > 0
    n_nodes = len(pos)
    dist_dd = cdist(pos, pos)

    # Highlight dense vs sparse regions visually
    ax.axvspan(0, 48, color="gray", alpha=0.07, label="Dense Region (High <k>)" if color_alive == "darkorange" else "")
    ax.axvspan(52, 100, color="skyblue", alpha=0.07, label="Sparse Region (Low <k>)" if color_alive == "darkorange" else "")

    for i in range(n_nodes):
        for j in range(i + 1, n_nodes):
            if dist_dd[i, j] < radius and alive[i] and alive[j]:
                ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]], color=color_alive, alpha=0.35, lw=1.2)

    ax.scatter(
        pos[alive, 0], pos[alive, 1], c=color_alive, s=bat[alive] * 2.0 + 25,
        edgecolors="black", lw=0.8, zorder=3, label=f"Alive ({np.sum(alive)}/{n_nodes})"
    )
    if np.any(~alive):
        ax.scatter(
            pos[~alive, 0], pos[~alive, 1], c="crimson", marker="x", s=85, lw=2.2, zorder=4,
            label=f"Depleted ({np.sum(~alive)})"
        )

    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.legend(loc="lower right", fontsize=8.5)
    ax.grid(True, alpha=0.3)


def main():
    args = parse_args()

    pos, _, conn_base, alive_base, flap_base = run_heterogeneous_sim("baseline", args)
    _, bat_fix, conn_fix, alive_fix, flap_fix = run_heterogeneous_sim("fixed", args)
    _, bat_norm, conn_norm, alive_norm, flap_norm = run_heterogeneous_sim("normalized", args)

    t90_base = first_drop_step(conn_base, 90.0)
    t90_fix = first_drop_step(conn_fix, 90.0)
    t90_norm = first_drop_step(conn_norm, 90.0)

    print("=== Heterogeneous Topology Lifetime (90% Connectivity Maintained) ===")
    print(f"1. Baseline (M = 1.0)                         : {t90_base} steps")
    print(f"2. Fixed Alpha (1 + αk, α={args.alpha})             : {t90_fix} steps (+{t90_fix - t90_base})")
    print(f"3. Self-Normalized (1 + C·k/<k>_local, C={args.c_const}): {t90_norm} steps (+{t90_norm - t90_base})")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    plot_topology(
        axes[0, 0], pos, bat_fix, args.radius,
        f"Fixed α Model (1 + αk) at t={args.steps}", "darkorange"
    )
    plot_topology(
        axes[0, 1], pos, bat_norm, args.radius,
        f"Self-Normalized Model (1 + C·k/<k>_local) at t={args.steps}", "purple"
    )

    # Bottom-left: Connectivity Survivability
    ax = axes[1, 0]
    ax.set_title("Heterogeneous Network Survivability (%) [Higher = Better]", fontsize=11, fontweight="bold")
    ax.plot(conn_base, label=f"Baseline (M=1.0) [90% until t={t90_base}]", color="royalblue", lw=1.8, alpha=0.8)
    ax.plot(conn_fix, label=f"Fixed α (1+αk) [90% until t={t90_fix}]", color="darkorange", lw=2.2)
    ax.plot(conn_norm, label=f"Self-Normalized (1+C·k/<k>_local) [90% until t={t90_norm}]", color="purple", lw=2.5)
    ax.axhline(90.0, color="gray", linestyle=":", lw=1.2)
    ax.set_ylim(0, 106)
    ax.set_ylabel("Giant Connected Component (%)")
    ax.set_xlabel("Time Step")
    ax.legend(loc="lower left", fontsize=9)
    ax.grid(True, alpha=0.3)

    # Bottom-right: Alive Node Count over Time
    ax = axes[1, 1]
    ax.set_title("Total Surviving Nodes Over Time [Higher = Better]", fontsize=11, fontweight="bold")
    ax.plot(alive_base, label="Baseline (M=1.0)", color="royalblue", lw=1.8, alpha=0.8)
    ax.plot(alive_fix, label=f"Fixed α (1+αk, α={args.alpha})", color="darkorange", lw=2.2)
    ax.plot(alive_norm, label=f"Self-Normalized (C={args.c_const})", color="purple", lw=2.5)
    ax.set_ylim(0, len(pos) + 2)
    ax.set_ylabel("Surviving Node Count")
    ax.set_xlabel("Time Step")
    ax.legend(loc="lower left", fontsize=9)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    print(f"Saved figure to: {out_path}")

    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()

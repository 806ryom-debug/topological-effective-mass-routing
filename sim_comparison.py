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
# GNU Affero General Public License for more details.

import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare Baseline, Static Effective Mass, and Battery-Adaptive Effective Mass routing."
    )
    parser.add_argument("--seed", type=int, default=104, help="Random seed for node placement (default: 104)")
    parser.add_argument("--nodes", type=int, default=35, help="Number of wireless nodes (default: 35)")
    parser.add_argument("--area", type=float, default=100.0, help="Square area size in meters (default: 100.0)")
    parser.add_argument("--radius", type=float, default=25.0, help="Communication radius in meters (default: 25.0)")
    parser.add_argument("--steps", type=int, default=1350, help="Total simulation steps (default: 1350)")
    parser.add_argument("--alpha", type=float, default=3.5, help="Inertia coefficient alpha (default: 3.5)")
    parser.add_argument("--out", type=str, default="figures/comparison.png", help="Output image path")
    parser.add_argument("--no-show", action="store_true", help="Save figure without opening GUI window")
    return parser.parse_args()


def compute_network_metrics(active_pos, active_vel, n_total, comm_radius):
    """Evaluate giant component ratio (%), alive node count, and routing flapping."""
    n_alive = len(active_pos)
    if n_alive == 0:
        return 0.0, 0, 0.0

    dist_dd = cdist(active_pos, active_pos)
    adj_matrix = (dist_dd < comm_radius) & (dist_dd > 0)

    _, labels = connected_components(csgraph=adj_matrix, directed=False, return_labels=True)
    _, counts = np.unique(labels, return_counts=True)
    giant_comp_ratio = (np.max(counts) / n_total) * 100.0
    flapping = float(np.mean(np.abs(active_vel)))

    return giant_comp_ratio, n_alive, flapping


def run_static_adhoc_sim(mode, args):
    """
    Run decentralized ad-hoc routing simulation.
    mode: 'baseline' | 'static' | 'adaptive'
    """
    rng = np.random.default_rng(args.seed)
    pos = rng.uniform(5.0, args.area - 5.0, (args.nodes, 2))

    dt = 0.2
    init_battery = 100.0
    base_drain = 0.02
    relay_drain = 0.06
    flap_drain = 1.10

    k_relief = 2.0
    k_support = 1.3
    sigma = 0.18

    weight = np.ones(args.nodes) * 0.5
    vel = np.zeros(args.nodes)
    battery = np.ones(args.nodes) * init_battery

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

        if mode == "baseline":
            m_eff = np.ones(n_alive)
        elif mode == "static":
            m_eff = 1.0 + args.alpha * k_conn
        elif mode == "adaptive":
            m_eff = 1.0 + args.alpha * k_conn * (active_bat / init_battery)
        else:
            raise ValueError(f"Unknown mode: {mode}")

        # 1. Routing traffic load (vectorized)
        w_neighbor_sum = adj @ active_w
        inv_w_sum = np.where(w_neighbor_sum > 0, 1.0 / (w_neighbor_sum + 1e-5), 0.0)
        traffic_load = active_w * (adj @ inv_w_sum)

        # 2. Battery drain update
        active_vel = vel[alive_idx]
        drain = base_drain + relay_drain * traffic_load + flap_drain * np.abs(active_vel)
        active_bat = np.maximum(0.0, active_bat - drain)
        battery[alive_idx] = active_bat

        # 3. Virtual forces based on local battery difference
        has_neighbors = k_conn > 0
        avg_neighbor_bat = np.where(
            has_neighbors, (adj @ active_bat) / np.maximum(k_conn, 1.0), active_bat
        )
        bat_diff = (active_bat - avg_neighbor_bat) / init_battery

        impulses = np.where(bat_diff < 0, k_relief * bat_diff, k_support * bat_diff)
        impulses = np.where(has_neighbors, impulses + rng.normal(0, sigma, n_alive), 0.0)

        # 4. Equation of motion for routing weights
        active_vel = 0.75 * active_vel + (impulses / m_eff) * dt
        active_w = np.clip(active_w + active_vel * dt, 0.05, 1.0)

        weight[alive_idx] = active_w
        vel[alive_idx] = active_vel

        g_conn, n_alv, flp = compute_network_metrics(active_pos, active_vel, args.nodes, args.radius)
        conn_hist.append(g_conn)
        alive_hist.append(n_alv)
        flap_hist.append(flp)

    return pos, battery, conn_hist, alive_hist, flap_hist


def first_drop_step(conn_hist, threshold=100.0):
    arr = np.array(conn_hist)
    drops = np.where(arr < threshold)[0]
    return int(drops[0]) if len(drops) > 0 else len(arr)


def plot_topology(ax, pos, bat, args, title, color_alive):
    ax.set_title(title, fontsize=11, fontweight="bold")
    alive = bat > 0
    dist_dd = cdist(pos, pos)
    for i in range(args.nodes):
        for j in range(i + 1, args.nodes):
            if dist_dd[i, j] < args.radius and alive[i] and alive[j]:
                ax.plot(
                    [pos[i, 0], pos[j, 0]],
                    [pos[i, 1], pos[j, 1]],
                    color=color_alive,
                    alpha=0.35,
                    lw=1.2,
                )

    ax.scatter(
        pos[alive, 0],
        pos[alive, 1],
        c=color_alive,
        s=bat[alive] * 2.2 + 25,
        edgecolors="black",
        lw=0.8,
        zorder=3,
        label=f"Alive Nodes ({np.sum(alive)}/{args.nodes})",
    )
    if np.any(~alive):
        ax.scatter(
            pos[~alive, 0],
            pos[~alive, 1],
            c="crimson",
            marker="x",
            s=90,
            lw=2.2,
            zorder=4,
            label=f"Depleted ({np.sum(~alive)})",
        )

    ax.set_xlim(0, args.area)
    ax.set_ylim(0, args.area)
    ax.legend(loc="lower left")
    ax.grid(True, alpha=0.3)


def main():
    args = parse_args()

    pos, _, conn_base, _, flap_base = run_static_adhoc_sim("baseline", args)
    _, bat_stat, conn_stat, _, flap_stat = run_static_adhoc_sim("static", args)
    _, bat_adap, conn_adap, _, flap_adap = run_static_adhoc_sim("adaptive", args)

    life_base = first_drop_step(conn_base)
    life_stat = first_drop_step(conn_stat)
    life_adap = first_drop_step(conn_adap)

    print("=== 100% Connectivity Lifetime (First Node Depletion) ===")
    print(f"1. Baseline (M = 1.0)               : {life_base} steps")
    print(f"2. Static Mass (1 + αk)             : {life_stat} steps (+{life_stat - life_base})")
    print(f"3. Adaptive Mass (1 + αk·B/B0)      : {life_adap} steps (+{life_adap - life_base})")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    plot_topology(
        axes[0, 0], pos, bat_stat, args,
        f"Static Mass (1 + αk) at t={args.steps}", "darkorange"
    )
    plot_topology(
        axes[0, 1], pos, bat_adap, args,
        f"Battery-Adaptive Mass (1 + αk·B/B₀) at t={args.steps}", "seagreen"
    )

    ax = axes[1, 0]
    ax.set_title("Network Survivability (Connected Nodes %) [Higher = Better]", fontsize=11, fontweight="bold")
    ax.plot(conn_base, label=f"Baseline (M=1.0) [100% until t={life_base}]", color="royalblue", lw=1.8, alpha=0.8)
    ax.plot(conn_stat, label=f"Static Mass (1+αk) [100% until t={life_stat}]", color="darkorange", lw=2.2)
    ax.plot(conn_adap, label=f"Adaptive Mass (1+αk·B/B₀) [100% until t={life_adap}]", color="seagreen", lw=2.5)
    ax.set_ylim(0, 106)
    ax.set_ylabel("Active Connected Network (%)")
    ax.set_xlabel("Time Step")
    ax.legend(loc="lower left")
    ax.grid(True, alpha=0.3)

    ax = axes[1, 1]
    ax.set_title("Routing Flapping / Overhead (Weight Velocity) [Lower = More Stable]", fontsize=11, fontweight="bold")
    ax.plot(flap_base, label="Baseline (M=1.0)", color="royalblue", lw=1.5, alpha=0.75)
    ax.plot(flap_stat, label="Static Mass (1+αk)", color="darkorange", lw=2.0)
    ax.plot(flap_adap, label="Adaptive Mass (1+αk·B/B₀)", color="seagreen", lw=2.0)
    ax.set_ylabel("Avg Weight Change Rate")
    ax.set_xlabel("Time Step")
    ax.legend(loc="upper right")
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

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


DEFAULT_ALPHAS = [0.0, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0, 12.0, 18.0]
DEFAULT_RADII = [21.0, 23.0, 25.0, 27.0, 29.0, 32.0]
DEFAULT_SEEDS = [104, 105, 108, 112, 115, 118, 121, 125, 130, 133]


def parse_args():
    parser = argparse.ArgumentParser(
        description="2D Grid Search for optimal inertia coefficient alpha and average degree <k>."
    )
    parser.add_argument("--nodes", type=int, default=35, help="Number of wireless nodes (default: 35)")
    parser.add_argument("--area", type=float, default=100.0, help="Square area size in meters (default: 100.0)")
    parser.add_argument("--steps", type=int, default=1400, help="Max simulation steps (default: 1400)")
    parser.add_argument("--threshold", type=float, default=0.80, help="Connectivity ratio threshold (default: 0.80)")
    parser.add_argument("--alphas", type=float, nargs="+", default=DEFAULT_ALPHAS, help="List of alpha values")
    parser.add_argument("--radii", type=float, nargs="+", default=DEFAULT_RADII, help="List of comm radii")
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS, help="List of random seeds")
    parser.add_argument("--out", type=str, default="figures/heatmap.png", help="Output heatmap image path")
    parser.add_argument("--no-show", action="store_true", help="Save figure without opening GUI window")
    return parser.parse_args()


def run_fast_sim(seed, alpha, comm_radius, args):
    """Run vectorized simulation and return lifetime (steps above threshold) and initial <k>."""
    rng = np.random.default_rng(seed)
    pos = rng.uniform(5.0, args.area - 5.0, (args.nodes, 2))

    dist_init = cdist(pos, pos)
    adj_init = (dist_init < comm_radius) & (dist_init > 0)
    avg_k = float(np.mean(np.sum(adj_init, axis=1)))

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

    for step in range(args.steps):
        alive_idx = np.where(battery > 0)[0]
        n_alive = len(alive_idx)
        if n_alive < args.nodes * args.threshold:
            return step, avg_k

        active_pos = pos[alive_idx]
        active_w = weight[alive_idx]
        active_bat = battery[alive_idx]

        dist_dd = cdist(active_pos, active_pos)
        adj = (dist_dd < comm_radius) & (dist_dd > 0)

        _, labels = connected_components(csgraph=adj, directed=False, return_labels=True)
        _, counts = np.unique(labels, return_counts=True)
        if (np.max(counts) / args.nodes) < args.threshold:
            return step, avg_k

        k_conn = np.sum(adj, axis=1).astype(float)
        m_eff = 1.0 + alpha * k_conn

        # 1. Routing load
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

    return args.steps, avg_k


def main():
    args = parse_args()

    lifetime_grid = np.zeros((len(args.radii), len(args.alphas)))
    avg_k_list = []

    print(f"Running grid search ({len(args.radii)} radii x {len(args.alphas)} alphas x {len(args.seeds)} seeds)...")
    for r_idx, r in enumerate(args.radii):
        k_samples = []
        for a_idx, alpha in enumerate(args.alphas):
            lifetimes = []
            for s in args.seeds:
                life, k_val = run_fast_sim(s, alpha, r, args)
                lifetimes.append(life)
                k_samples.append(k_val)
            lifetime_grid[r_idx, a_idx] = np.mean(lifetimes)
        avg_k_list.append(float(np.mean(k_samples)))

    best_idx = np.unravel_index(np.argmax(lifetime_grid), lifetime_grid.shape)
    best_r = args.radii[best_idx[0]]
    best_k = avg_k_list[best_idx[0]]
    best_alpha = args.alphas[best_idx[1]]
    best_life = lifetime_grid[best_idx]

    print("=== Grid Search Summary ===")
    print(f"Optimal alpha          : {best_alpha}")
    print(f"Optimal avg degree <k> : {best_k:.2f} (Radius = {best_r}m)")
    print(f"Optimal product α*<k>  : {best_alpha * best_k:.2f}")
    print(f"Max Mean Lifetime      : {best_life:.1f} steps")

    fig, axes = plt.subplots(1, 2, figsize=(15, 6))

    # Left panel: 2D Heatmap
    ax = axes[0]
    im = ax.imshow(lifetime_grid, cmap="YlOrRd", aspect="auto", origin="lower")
    ax.set_xticks(np.arange(len(args.alphas)))
    ax.set_xticklabels(args.alphas)
    ax.set_yticks(np.arange(len(args.radii)))
    ax.set_yticklabels([f"<k>={k:.1f}\n(R={r:.0f}m)" for k, r in zip(avg_k_list, args.radii)])
    ax.set_xlabel("Inertia Coefficient α  [M_eff = 1 + αk]", fontsize=11)
    ax.set_ylabel("Average Node Degree <k> (Comm Radius)", fontsize=11)
    ax.set_title(
        f"Network Lifetime Heatmap ({int(args.threshold * 100)}% Connectivity Steps)",
        fontsize=12,
        fontweight="bold",
    )

    for i in range(len(args.radii)):
        for j in range(len(args.alphas)):
            val = lifetime_grid[i, j]
            txt = f"{val:.0f}" + ("\n★" if (i, j) == best_idx else "")
            color = "white" if val > np.mean(lifetime_grid) else "black"
            ax.text(j, i, txt, ha="center", va="center", color=color, fontsize=8.5, fontweight="bold")

    plt.colorbar(im, ax=ax, label="Mean Lifetime (Steps)")

    # Right panel: Sensitivity curves
    ax = axes[1]
    for r_idx, k_val in enumerate(avg_k_list):
        ax.plot(
            args.alphas,
            lifetime_grid[r_idx, :],
            marker="o",
            lw=2,
            label=f"<k> = {k_val:.1f} (R={args.radii[r_idx]:.0f}m)",
        )

    ax.axvline(best_alpha, color="crimson", linestyle="--", alpha=0.7, label=f"Global Peak α = {best_alpha}")
    ax.set_xlabel("Inertia Coefficient α", fontsize=11)
    ax.set_ylabel("Mean Network Lifetime (Steps)", fontsize=11)
    ax.set_title("Sweet Spot Analysis: Lifetime vs. α", fontsize=12, fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="lower right")

    plt.tight_layout()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    print(f"Saved heatmap to: {out_path}")

    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()

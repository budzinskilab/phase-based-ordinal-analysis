"""
Phase-based spatial ordinal patterns for characterizing oscillatory dynamics
Robison J. Santos-Silva & Roberto Budzinski
December 2026

============================================================================
CIRCULAR ORDINAL PATTERNS & ENTROPY ANALYSIS
============================================================================
This script loads a phase matrix (T time steps x N nodes) and computes the
spatial circular ordinal patterns (windows of three nodes along the node index,
anchored at the central node, M = 3) and their normalized entropy.
============================================================================
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


# ============================================================================
# AUXILIARY FUNCTIONS
# ============================================================================

# Wrap interval [(N0-2)*pi, N0*pi): the patterns depend only on phase differences, so any
# N0 gives the same result (the value only fixes the interval used internally).
N0 = 0.76


def _wrap_to_n0pi(z):
    """Wrap angle(s) to the half-open interval [(N0-2)*pi, N0*pi)."""
    lower = (N0 - 2) * np.pi
    return lower + np.mod(np.asarray(z, dtype=float) - lower, 2 * np.pi)


def ordinal_patterns_circular_m3(theta, tau, sigma):
    """
    Spatial circular ordinal patterns (embedding dimension M = 3) of ONE snapshot.

    Parameters
    ----------
    theta : array_like, phases of the N nodes at a single time instant (radians), 1-D,
            ordered by node position; the windows run along the node index, not along time
    tau   : int, spacing between the nodes of a window (tau >= 1; tau = 1: consecutive nodes)
    sigma : float, circular equality threshold (radians), sigma > 0

    Returns
    -------
    p        : ndarray (13,), probability of each pattern
    counts   : ndarray (13,), raw counts of each pattern
    patterns : ndarray (N - 2*tau,), pattern index (1-13) of each window; every window is classified

    Symbol of a window (x1, x2, x3)
    -------------------------------
    1. The window is anchored at its central node x2: the outer phases are measured
       relative to it and wrapped to a half-open interval of length 2*pi,
           Delta_minus = W(x1 - x2),   Delta_plus = W(x3 - x2)     (phi1 and phi3 below).
       Only phase differences enter, so the pattern is invariant under a common
       rotation theta -> theta + c and does not depend on the interval used to
       represent the phases. The wrap is implemented on [(N0-2)*pi, N0*pi) with
       N0 = 0.76; any other N0 gives the same patterns.
    2. Equality flags (circular distance < sigma):
           e12 = |x1 - x2| < sigma,  e23 = |x2 - x3| < sigma,  e13 = |x1 - x3| < sigma.
       Equality within sigma is not transitive, so all flag combinations are resolved
       explicitly:
           two or more flags -> 7  (x1 = x2 = x3)
           only e12          -> 8 (x1 = x2 < x3) or 9 (x1 = x2 > x3), sign of Delta_plus
           only e23          -> 10 (x2 = x3 > x1) or 11 (x2 = x3 < x1), sign of Delta_minus
           only e13          -> 12 (x1 = x3 < x2) or 13 (x1 = x3 > x2), sign of Delta_minus
           no flag           -> 1-6, strict order of (Delta_minus, 0, Delta_plus):
                                1: x1<x2<x3   2: x1<x3<x2   3: x2<x1<x3
                                4: x2<x3<x1   5: x3<x1<x2   6: x3<x2<x1
    """
    theta = np.asarray(theta, dtype=float).flatten()
    n_nodes = theta.size
    max_lag = 2 * tau

    if n_nodes <= max_lag:
        raise ValueError('Fewer than 2*tau+1 nodes: increase the number of nodes or decrease tau')

    n_win = n_nodes - max_lag   # number of windows in the snapshot
    center_val = ((N0 - 2) * np.pi + N0 * np.pi) / 2

    # Windows along the node index
    x1 = theta[0:n_win]
    x2 = theta[tau:n_win + tau]
    x3 = theta[2 * tau:n_win + 2 * tau]

    # Anchor at x2: phi1 = Delta_minus and phi3 = Delta_plus (shifted by center_val, which plays the role of 0)
    phi1 = _wrap_to_n0pi(x1 - x2 + center_val)
    phi3 = _wrap_to_n0pi(x3 - x2 + center_val)

    # Circular distances
    d12 = np.abs(phi1 - center_val)
    d23 = np.abs(phi3 - center_val)
    d13 = np.abs(_wrap_to_n0pi(phi1 - phi3 + center_val) - center_val)

    # Equality flags
    e12 = d12 < sigma
    e23 = d23 < sigma
    e13 = d13 < sigma

    patterns = np.zeros(n_win, dtype=int)

    # Two or more flags: all three phases are (circularly) equal
    patterns[(e12 & e23) | (e12 & e13) | (e23 & e13)] = 7

    # Exactly one flag: ordered by the sign of the remaining phase difference
    rem = (patterns == 0)
    patterns[rem & e12 & (phi3 > center_val)] = 8    # x1 = x2 < x3
    patterns[rem & e12 & (phi3 < center_val)] = 9    # x1 = x2 > x3
    patterns[rem & e23 & (phi1 < center_val)] = 10   # x2 = x3 > x1
    patterns[rem & e23 & (phi1 > center_val)] = 11   # x2 = x3 < x1
    patterns[rem & e13 & (phi1 < center_val)] = 12   # x1 = x3 < x2
    patterns[rem & e13 & (phi1 > center_val)] = 13   # x1 = x3 > x2

    # No flag: strict order of (Delta_minus, 0, Delta_plus)
    idx = (patterns == 0)
    patterns[idx & (phi1 < center_val) & (center_val < phi3)] = 1   # x1 < x2 < x3
    patterns[idx & (phi1 < phi3) & (phi3 < center_val)] = 2         # x1 < x3 < x2
    patterns[idx & (center_val < phi1) & (phi1 < phi3)] = 3         # x2 < x1 < x3
    patterns[idx & (center_val < phi3) & (phi3 < phi1)] = 4         # x2 < x3 < x1
    patterns[idx & (phi3 < phi1) & (phi1 < center_val)] = 5         # x3 < x1 < x2
    patterns[idx & (phi3 < center_val) & (center_val < phi1)] = 6   # x3 < x2 < x1

    # Counts and probabilities
    counts, _ = np.histogram(patterns, bins=np.arange(0.5, 14.5, 1))
    p = counts / counts.sum()

    return p, counts, patterns


def order_parameter(ang, NN):
    """Kuramoto order parameter magnitude for each row (time step) of ang (T x N)."""
    r = (1.0 / NN) * np.sum(np.exp(1j * ang), axis=1)
    return np.abs(r)


# ============================================================================
# MAIN
# ============================================================================

def main():
    # ------------------------------------------------------------------
    # 1. System & Algorithm Parameters (User Editable)
    # ------------------------------------------------------------------
    tau = 1               # Time delay
    sigma = np.pi / 18    # Threshold for circular patterns
    nPatterns = 13        # Number of possible ordinal patterns (Embedding M=3)

    fs = 100              # Sampling frequency of experimental data or integration step - used for the time axis
    trim_start = 1        # Number of initial points to discard (transient removal)
    T_snapshot_1 = 10     # Specific time step index for the snapshot figures (row number in the data file)
    T_snapshot_2 = 2250   # Specific time step index for the snapshot figures (row number in the data file)

    # ------------------------------------------------------------------
    # 2. Data Selection & Loading
    # ------------------------------------------------------------------
    # Three examples are available: example_1.txt, example_2.txt, example_3.txt
    filename = 'data_example/example_1.txt'  # Place to put the file

    print(f'Processing file: {filename}')

    # Load the data and remove the initial transient frames
    theta_data = np.loadtxt(filename)
    theta_data = theta_data[trim_start - 1:, :]

    N = theta_data.shape[1]  # Number of oscillators (nodes) = number of columns

    # Dynamic time variables based on the file size
    Tmax = theta_data.shape[0]
    t = np.arange(1, Tmax + 1)
    time_seconds = t / fs

    # Calculating order parameter for synchronization
    order_p = order_parameter(theta_data, N)

    # ------------------------------------------------------------------
    # 3. Processing: Ordinal Patterns and Entropy
    # ------------------------------------------------------------------
    H = np.full(Tmax, np.nan)
    P_all = np.full((Tmax, nPatterns), np.nan)  # Stores probabilities for all time steps

    print(f'Computing patterns and entropy for {time_seconds[-1]:.2f} seconds '
          f'({Tmax} time steps)...')

    for tt in range(Tmax):
        # Compute patterns for the current time step (tt)
        aux_p, _, _ = ordinal_patterns_circular_m3(theta_data[tt, :], tau, sigma)

        # Filter probabilities greater than zero to avoid log(0) errors
        p_ord = aux_p[aux_p > 0]

        # Compute Normalized Shannon Entropy
        H[tt] = (-np.sum(p_ord * np.log(p_ord))) / np.log(nPatterns)

        # Save raw probabilities for later visualization
        P_all[tt, :] = aux_p

    print('Processing complete! Generating plots...')

    # ------------------------------------------------------------------
    # 4. VISUALIZATIONS
    # ------------------------------------------------------------------
    plt.rcParams['font.size'] = 12
    tick_kwargs = dict(direction='out')

    # -- Figure 1: Entropy Time Series ---------------------------------
    fig1, ax1 = plt.subplots(figsize=(6, 2.19), num='Entropy over Time')
    ax1.plot(time_seconds, H, linewidth=1.5, color='black')
    ax1.set_xlim(0, time_seconds[-1])
    ax1.set_ylim(-0.05, 1.05)
    ax1.set_xlabel('Time')
    ax1.set_ylabel('Normalized entropy')
    ax1.set_title('Time Series of Entropy', fontsize=12)
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)
    ax1.tick_params(**tick_kwargs)

    # -- Figures 2 & 3: Snapshot - Phase Dynamics -----------------------
    snapshot_time_sec_1 = time_seconds[T_snapshot_1 - 1]
    snapshot_time_sec_2 = time_seconds[T_snapshot_2 - 1]

    fig2, ax2 = plt.subplots(figsize=(4, 2.11), num='Phase Snapshot 1')
    ax2.scatter(np.arange(1, N + 1), theta_data[T_snapshot_1 - 1, :],
                s=35, facecolor='black', edgecolor='black')
    ax2.set_xlim(0, N + 1)
    ax2.set_ylim(-3.5, 3.5)
    ax2.set_xlabel('Node position')
    ax2.set_ylabel('Phase (rad)')
    ax2.set_title(f'Phases at T = {snapshot_time_sec_1:.2f} s', fontsize=12)
    ax2.set_xticks([1, round(N / 2), N])
    ax2.set_yticks([-np.pi, 0, np.pi])
    ax2.set_yticklabels([r'$-\pi$', r'$0$', r'$\pi$'])
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.tick_params(**tick_kwargs)

    fig3, ax3 = plt.subplots(figsize=(4, 2.11), num='Phase Snapshot 2')
    ax3.scatter(np.arange(1, N + 1), theta_data[T_snapshot_2 - 1, :],
                s=35, facecolor='black', edgecolor='black')
    ax3.set_xlim(0, N + 1)
    ax3.set_ylim(-3.5, 3.5)
    ax3.set_xlabel('Node position')
    ax3.set_ylabel('Phase (rad)')
    ax3.set_title(f'Phases at T = {snapshot_time_sec_2:.2f} s', fontsize=12)
    ax3.set_xticks([1, round(N / 2), N])
    ax3.set_yticks([-np.pi, 0, np.pi])
    ax3.set_yticklabels([r'$-\pi$', r'$0$', r'$\pi$'])
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.tick_params(**tick_kwargs)

    # -- Figures 4 & 5: Snapshot - Pattern Distribution (Bar Chart) ----
    pattern_idx = np.arange(1, nPatterns + 1)

    fig4, ax4 = plt.subplots(figsize=(4, 2.11), num='Pattern Snapshot 1')
    ax4.bar(pattern_idx, P_all[T_snapshot_1 - 1, :], width=0.7,
            color='black', edgecolor='black')
    ax4.set_xlabel(r'$\mathcal{P}_j$')
    ax4.set_ylabel(r'$\mathrm{P}(\mathcal{P}_j)$')
    ax4.set_title(f'Pattern Distribution at T = {snapshot_time_sec_1:.2f} s', fontsize=12)

    val_max = P_all[T_snapshot_1 - 1, :].max()
    if val_max == 0:
        val_max = 1  # Prevents errors if all values are zero
    val_tick = [0, round(val_max / 2, 2), round(val_max, 2)]
    ax4.set_ylim(0, val_max * 1.1)
    ax4.set_yticks(val_tick)
    ax4.set_yticklabels([str(v) for v in val_tick])
    ax4.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax4.spines['top'].set_visible(False)
    ax4.spines['right'].set_visible(False)
    ax4.tick_params(axis='x', rotation=45, **tick_kwargs)
    ax4.tick_params(axis='y', **tick_kwargs)

    fig5, ax5 = plt.subplots(figsize=(4, 2.11), num='Pattern Snapshot 2')
    ax5.bar(pattern_idx, P_all[T_snapshot_2 - 1, :], width=0.7,
            color='black', edgecolor='black')
    ax5.set_xlabel(r'$\mathcal{P}_j$')
    ax5.set_ylabel(r'$\mathrm{P}(\mathcal{P}_j)$')
    ax5.set_title(f'Pattern Distribution at T = {snapshot_time_sec_2:.2f} s', fontsize=12)

    val_max = P_all[T_snapshot_2 - 1, :].max()
    if val_max == 0:
        val_max = 1  # Prevents errors if all values are zero
    val_tick = [0, round(val_max / 2, 2), round(val_max, 2)]
    ax5.set_ylim(0, val_max * 1.1)
    ax5.set_yticks(val_tick)
    ax5.set_yticklabels([str(v) for v in val_tick])
    ax5.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax5.spines['top'].set_visible(False)
    ax5.spines['right'].set_visible(False)
    ax5.tick_params(axis='x', rotation=45, **tick_kwargs)
    ax5.tick_params(axis='y', **tick_kwargs)

    # -- Figure 6: Phase Dynamics (heatmap) -----------------------------
    fig6, ax6 = plt.subplots(figsize=(8.52, 2.01), num='Phase dynamics')
    im = ax6.imshow(theta_data.T, aspect='auto', origin='lower', cmap='hsv',
                     vmin=-np.pi, vmax=np.pi,
                     extent=[time_seconds[0], time_seconds[-1], 1, N])
    ax6.set_ylabel('Node position')
    ax6.set_yticks([1, np.floor(N / 2), N])
    ax6.set_xlabel('Time')
    ax6.set_title('Phase dynamics', fontsize=12, color='black')
    cb = fig6.colorbar(im, ax=ax6)
    cb.set_ticks([-np.pi, 0, np.pi])
    cb.set_ticklabels([r'$-\pi$', r'$0$', r'$\pi$'])
    cb.set_label('Phase (rad)', fontsize=12, color='black')

    # -- Figure 7: Order Parameter (synchronization level) -------------
    fig7, ax7 = plt.subplots(figsize=(4.78, 2.19), num='Order Parameter')
    ax7.plot(time_seconds, order_p, linewidth=1.5, color='black')
    ax7.set_xlim(0, time_seconds[-1])
    ax7.set_ylim(-0.05, 1.05)
    ax7.set_xlabel('Time')
    ax7.set_ylabel('Order parameter')
    ax7.set_title('Phase synchronization level', fontsize=12)
    ax7.spines['top'].set_visible(False)
    ax7.spines['right'].set_visible(False)
    ax7.tick_params(**tick_kwargs)

    print('Script finished successfully.')

    plt.tight_layout()
    plt.show()


if __name__ == '__main__':
    main()

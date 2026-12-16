"""Plots for exercise 19.5 (Runge-Kutta methods).

Run in the build folder after ./rk_convergence and ./rk_compare:
    python ../demos/plot_rk.py
Saves the figures in docs/pictures/.
"""
import os
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'docs', 'pictures')
os.makedirs(OUT, exist_ok=True)
COLORS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#8a5cd6']


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, loc='left', fontsize=11)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, which='major', color='#e6e6e6')
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)


data = {}
for line in open('rk_convergence.txt'):
    name, steps, tau, err = line.split()
    data.setdefault(name, []).append((float(tau), float(err)))


def plot_group(ax, names, title):
    for name, c in zip(names, COLORS):
        d = np.array(data[name])
        ax.loglog(d[:, 0], d[:, 1], 'o-', markersize=3, linewidth=1.5, color=c, label=name)
    ax.legend(frameon=False, fontsize=8)
    style(ax, title, 'time-step τ', 'error at T = 2π')


fig, axs = plt.subplots(1, 3, figsize=(15, 4.5), dpi=150)
plot_group(axs[0], ['Gauss1', 'Gauss2', 'Gauss3', 'Gauss4'], 'Gauss-Legendre (order 2s)')
plot_group(axs[1], ['Radau1', 'Radau2', 'Radau3', 'Radau4'], 'Radau IIA (order 2s-1)')
plot_group(axs[2], ['ExplEuler', 'Midpoint', 'Heun', 'RK4'], 'Explicit Runge-Kutta')
fig.tight_layout()
fig.savefig(f'{OUT}/rk_convergence.png')

# long-time energy behaviour
d = np.loadtxt('rk_compare.txt')
fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150)
for k, (name, c) in enumerate(zip(['RK4 (explicit)', 'Gauss-Legendre 2', 'Radau IIA 2',
                                   'Gauss-Legendre 3', 'Radau IIA 3'], COLORS)):
    ax.plot(d[:, 0], d[:, k + 1], color=c, linewidth=1.5, label=name,
            linestyle='--' if 'Gauss-Legendre 3' in name else '-')
ax.legend(frameon=False)
style(ax, 'Mass-spring energy over 50 periods, τ = 0.5 (exact: 0.5)', 'time', 'energy')
fig.tight_layout()
fig.savefig(f'{OUT}/rk_energy.png')
print('saved figures in', os.path.normpath(OUT))

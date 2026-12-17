"""Plots for exercise 20.6 (automatic step-size control).

Run in the build folder after ./adaptive_orders ./adaptive_tolerance
./adaptive_arenstorf ./adaptive_oregonator:
    python ../demos/plot_adaptive.py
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


# --- orders of the Bogacki-Shampine pair, constant steps ---
d = np.loadtxt('adaptive_orders.txt')
tau, eb, eh = d[:, 1], d[:, 2], d[:, 3]
fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)
ax.loglog(tau, eb, 'o-', ms=3, lw=1.5, color=COLORS[0], label='b (order 3)')
ax.loglog(tau, eh, 'o-', ms=3, lw=1.5, color=COLORS[1], label='b̂ (order 2)')
ax.loglog(tau, eb[0] * (tau / tau[0])**3, ':', color=COLORS[0], lw=1, label='τ³')
ax.loglog(tau, eh[0] * (tau / tau[0])**2, ':', color=COLORS[1], lw=1, label='τ²')
ax.legend(frameon=False, fontsize=8)
style(ax, 'Bogacki-Shampine, constant step (pendulum, T = 5)', 'time-step τ', 'error at T')
fig.tight_layout()
fig.savefig(f'{OUT}/adaptive_orders.png')

# --- error at the end time against the tolerance ---
rows = [l.split() for l in open('adaptive_tolerance.txt')]
fig, axs = plt.subplots(1, 2, figsize=(11, 4.5), dpi=150)
for ax, name, title in zip(axs, ['BogackiShampine', 'ImplicitEuler+Radau2'],
                           ['Bogacki-Shampine (explicit)', 'implicit Euler + Radau IIA 2']):
    for extra, c, lab in [('1', COLORS[0], 'with local extrapolation'),
                          ('0', COLORS[1], 'without local extrapolation')]:
        r = np.array([[float(x) for x in row[2:]] for row in rows
                      if row[0] == name and row[1] == extra])
        ax.loglog(r[:, 0], r[:, 3], 'o-', ms=3, lw=1.5, color=c, label=lab)
    tol = np.array([1e-9, 1e-2]) if name == 'BogackiShampine' else np.array([1e-5, 1e-2])
    ax.loglog(tol, tol * 10, ':', color='gray', lw=1, label='∝ tol')
    ax.legend(frameon=False, fontsize=8)
    style(ax, title, 'tolerance tol', 'error at T = 20')
fig.tight_layout()
fig.savefig(f'{OUT}/adaptive_tolerance.png')

# --- Arenstorf orbit ---
d = np.loadtxt('adaptive_arenstorf.txt')
mu = 0.012277471
fig, axs = plt.subplots(1, 2, figsize=(11, 4.5), dpi=150)
axs[0].plot(d[:, 1], d[:, 2], color=COLORS[0], lw=1)
axs[0].plot(d[:, 1], d[:, 2], '.', ms=2, color=COLORS[1])
axs[0].plot([-mu], [0], 'o', color='#1baf7a', label='earth')
axs[0].plot([1 - mu], [0], 'o', color='gray', ms=4, label='moon')
axs[0].set_aspect('equal')
axs[0].legend(frameon=False, fontsize=8)
style(axs[0], f'Arenstorf orbit, {len(d)-1} steps (dots)', 'x₁', 'x₂')
axs[1].semilogy(d[:-1, 0], d[:-1, 3], color=COLORS[0], lw=1.2)
style(axs[1], 'time-step τ(t)', 't', 'τ')
fig.tight_layout()
fig.savefig(f'{OUT}/adaptive_arenstorf.png')

# --- Oregonator ---
fig, axs = plt.subplots(2, 2, figsize=(12, 8), dpi=150)
names = ['c₁ BrO₃⁻', 'c₂ Br⁻', 'c₃ HBrO₂', 'c₄ HOBr', 'c₅ Ce⁴⁺']
for col, (kind, title) in enumerate([('implicit', 'implicit Euler + Radau IIA 2'),
                                     ('explicit', 'Bogacki-Shampine (explicit)')]):
    d = np.loadtxt(f'adaptive_oregonator_{kind}.txt')
    for k in range(5):
        axs[0, col].semilogy(d[:, 0], np.abs(d[:, k + 1]), lw=1.2, color=COLORS[k], label=names[k])
    axs[0, col].set_ylim(1e-11, 1e2)
    axs[0, col].legend(frameon=False, fontsize=8, ncol=5, loc='upper center')
    style(axs[0, col], f'concentrations, {title}', 't', 'concentration')
    axs[1, col].semilogy(d[:, 0], d[:, 6], lw=0.8, color=COLORS[col])
    style(axs[1, col], f'time-step τ(t), {title}', 't', 'τ')
    axs[1, col].set_ylim(5e-7, 1)
fig.tight_layout()
fig.savefig(f'{OUT}/adaptive_oregonator.png')
print('saved figures in', os.path.normpath(OUT))

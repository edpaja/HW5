import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, FFMpegWriter
from banded import banded

hbar = 1.054571817e-34
M = 9.109e-31
L = 1e-8
x0 = L/2
sigma = 1e-10
kappa = 5e10

N = 1000
a = L/N
h = 1e-18

x=np.linspace(0,L, N+1)
#Initial and boundary ocnditions
psi0 = np.exp(-(x - x0)**2/(2*sigma**2))*np.exp(1j*kappa*x)
psi0[0] = psi0[N] = 0
lol = 1j*hbar*h/(M*a**2)
a1 = 1 + lol/2
a2 = -lol/4
b1=1 - lol/2
b2=lol/4
A = np.empty((3, N-1), complex)
A[0, :] = a2
A[1, :] = a1
A[2, :] = a2
def step(psi):
    v = b1*psi[1:N] + b2*(psi[2:N+1] + psi[0:N-1])
    new = np.zeros_like(psi)
    new[1:N] = banded(A, v, 1, 1)
    return new

t=0
psi = psi0

snapshots = [0,100, 900, 2000, 5000]

snaps = {}
for n in range(snapshots[-1] + 1):
    if n in snapshots:
        snaps[n] = psi.copy()
    psi = step(psi)

fig, axes = plt.subplots(len(snapshots),1, figsize=(5,10), sharex=True)
for ax, n in zip(axes, snapshots):
    ax.plot(x*1e9, snaps[n].real, lw=0.8, label=r"Re $\psi$")
    #ax.plot(x*1e9, np.abs(snaps[n]), "k", lw=0.8, label=r"$|\psi|$")
    ax.set_title(f"t = {n*h:.1e} s  (step {n})", fontsize=10)
    ymax = 1.15*np.abs(snaps[n]).max()
    ax.set_ylim(-ymax, ymax)
axes[0].legend(loc="upper right", fontsize=8)
axes[-1].set_xlabel("x (nm)")
fig.tight_layout()
plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q1/wavefunction_snapshots.png", dpi=130)
plt.show()

plt.figure(figsize=(10, 5))
line, = plt.plot(x*1e9, psi.real)
plt.ylim(-1, 1)
plt.xlabel("x (nm)")
plt.ylabel(r"Re $\psi$")



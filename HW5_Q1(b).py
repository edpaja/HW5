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

psi = psi0.copy()
plt.figure(figsize=(10, 5))
line, = plt.plot(x*1e9, psi.real)
plt.ylim(-1, 1)
plt.xlabel("x (nm)")
plt.ylabel(r"Re $\psi$")

writer = FFMpegWriter(fps=30)
video_path = "/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q1/wavefunction.mp4"

with writer.saving(plt.gcf(), video_path, dpi=130):
    writer.grab_frame()
    for frame in range(2000):
        for i in range(5):
            psi = step(psi)
        line.set_ydata(psi.real)
        writer.grab_frame()
        print(f"frame {frame+1} of 2000", flush=True)

plt.close()


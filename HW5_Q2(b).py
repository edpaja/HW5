import numpy as np
import matplotlib.pyplot as plt
import math

particle_charge = 1.6e-19
M=100
target = 1e-10
epsilon = 8.854e-12

charges = np.rot90(np.loadtxt("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/particles.dat", unpack=True), k=1)
print(charges[0])

rho = np.zeros((M+2,M+2))
for charge in charges:
        i = int(np.floor(charge[0] - 0.5))
        j = int(np.floor(charge[1] - 0.5))
        fx = charge[0] - 0.5 - i
        fy = charge[1] - 0.5 - j
        rho[i+1, j+1] -= particle_charge*(1-fx)*(1-fy)
        rho[i+2, j+1] -= particle_charge*fx*(1-fy)
        rho[i+1, j+2] -= particle_charge*(1-fx)*fy
        rho[i+2, j+2] -= particle_charge*fx*fy

phi = np.zeros((M+2,M+2), float)
phiprime = np.zeros((M+2,M+2), float)

delta = 1
delta_list = []
iterations = 0

while delta>target:
    for i in range(M+2):
        for j in range(M+2):
            if i==0 or j==0 or i==M or j==M:
                phiprime[i][j] = phi[i][j]
            else:
                phiprime[i][j] = (phi[i+1][j]+phi[i-1][j]+phi[i][j+1]+phi[i][j-1])/4+rho[i][j]/(4*epsilon)
    iterations += 1
    delta = np.max(abs(phi-phiprime))
    delta_list.append(delta)
    phi, phiprime=phiprime, phi
            
print(len(delta_list))
print(iterations)

fig, (ax1,ax2) = plt.subplots(1, 2, figsize=(12, 6))
im = ax1.imshow(phi, origin="lower", cmap="seismic")
v = np.abs(phi).max()
im = ax1.imshow(phi[1:M+1,1:M+1].T, origin="lower", cmap="seismic",
                extent=[0,M,0,M], vmin=-v, vmax=v)
fig.colorbar(im, ax=ax1, label="Potential / V")
ax1.set(xlabel="x", ylabel="y", title="Resulting Potential")
ax1.set_xlim(0,100)
ax1.set_ylim(0,100)
ax2.semilogy(np.arange(0, len(delta_list)), delta_list)
ax2.set(xlabel='step', ylabel='maximum difference', title='Convergence')
plt.tight_layout()
plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q2/potential+convergence.png", dpi=130)
plt.show()
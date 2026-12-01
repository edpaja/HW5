import numpy as np
import matplotlib.pyplot as plt
import math

particle_charge = 1.6e-19
M=100
target = 1e-6

charges = np.rot90(np.loadtxt("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/particles.dat", unpack=True), k=1)
print(charges[0])

image = np.zeros((M+2,M+2))

for charge in charges:
        i = int(np.floor(charge[0] - 0.5))
        j = int(np.floor(charge[1] - 0.5))
        fx = charge[0] - 0.5 - i
        fy = charge[1] - 0.5 - j
        image[i+1, j+1] -= particle_charge*(1-fx)*(1-fy)
        image[i+2, j+1] -= particle_charge*fx*(1-fy)
        image[i+1, j+2] -= particle_charge*(1-fx)*fy
        image[i+2, j+2] -= particle_charge*fx*fy


fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(image, origin="lower", cmap="seismic")
fig.colorbar(im, ax=ax, label="Charge density / C/length^2")
ax.set(xlabel="x", ylabel="y", title="Charge distribution of particles.dat using cloud-in-cell")
ax.set_xlim(0,100)
ax.set_ylim(0,100)
plt.tight_layout()
plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q2/Charge_dist.png", dpi=130)
plt.show()
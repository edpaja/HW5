import numpy as np
import matplotlib.pyplot as plt
import math

particle_charge = 1.6e-19
M=100

charges = np.rot90(np.loadtxt("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/particles.dat", unpack=True), k=1)
print(charges[0])

#def in_box(x,y,i,j):
#    return (j<=x<=j+1) and (i<=y<=i+1)

#def rho(i,j):
#    count = 0
#    for charge in charges:
#        if in_box(charge[0], charge[1], i, j):
#            count += 1
#    return count*particle_charge

image = np.zeros((M+1,M+1))
#for i in range(0, M+1):
#    for j in range(0, M+1):
#        image[i][j]=rho(i,j)

for charge in charges:
    i = math.floor(charge[0])
    j = math.floor(charge[1])
    image[i][j] += 1


fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(image, origin="lower", cmap="seismic")
fig.colorbar(im, ax=ax, label="Charge density")
ax.set(xlabel="x", ylabel="y", title="Charge distribution of particles.dat using cloud-in-cell")
plt.tight_layout()
#plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW3_Q3/neat_seismic_10-3.png", dpi=130)
plt.show()
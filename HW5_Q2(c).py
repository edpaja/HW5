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

phi = np.zeros((M+1,M+1), float)
phiprime = np.empty((M+1,M+1), float)

delta = 1
delta_list = []
iterations = 0
w = 0.5

def solve(w):
    phi = np.zeros((M+2, M+2)).tolist()
    delta = 1.0
    delta_list = []

    while delta > target:
        delta = 0.0
        for i in range(1, M+1):
            for j in range(1, M+1):
                old = phi[i][j]
                new = (1+w)*((phi[i+1][j] + phi[i-1][j] + phi[i][j+1] + phi[i][j-1])/4 + rho[i][j]/(4*epsilon)) - w*old
                phi[i][j] = new
                if abs(new - old) > delta:
                    delta = abs(new - old)
        delta_list.append(delta)

    return np.array(phi), delta_list
            
print(len(delta_list))
print(iterations)

def count_iterations(w):
    n = len(solve(w)[1])
    return n

z = (1 + np.sqrt(5))/2
precision = 0.001
x1, x4 = 0.0, 1.0
x2 = x4 - (x4 - x1)/z
x3 = x1 + (x4 - x1)/z
f2, f3 = count_iterations(x2), count_iterations(x3)

lower, upper, estimate = [x1], [x4], [0.5*(x1 + x4)]

while x4 - x1 > precision:
    if f2 <= f3:
        x4, x3, f3 = x3, x2, f2
        x2 = x4 - (x4 - x1)/z
        f2 = count_iterations(x2)
    else:
        x1, x2, f2 = x2, x3, f3
        x3 = x1 + (x4 - x1)/z
        f3 = count_iterations(x3)
    lower.append(x1)
    upper.append(x4)
    estimate.append(0.5*(x1 + x4))
    print(f"step {len(estimate)-1}: w = {estimate[-1]:.5f}, width = {x4-x1:.5f}")

w_optimal = estimate[-1]
print(w_optimal)

plt.figure()
steps = np.arange(len(estimate))
plt.plot(steps, estimate, "o-", label="estimate")
plt.xlabel("golden ratio search step")
plt.ylabel(r"$\omega$")
plt.title(r"Evolution of the optimal $\omega$")
plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q2/omega_evolution.png", dpi=130)
optimal_soln = solve(w_optimal)

fig, (ax1,ax2) = plt.subplots(1, 2, figsize=(12, 6))
im = ax1.imshow(optimal_soln[0], origin="lower", cmap="seismic")
fig.colorbar(im, ax=ax1, label="Potential / V")
ax1.set(xlabel="x", ylabel="y", title="Resulting Potential")
ax1.set_xlim(0,100)
ax1.set_ylim(0,100)
ax2.semilogy(np.arange(0, len(optimal_soln[1])), optimal_soln[1])
ax2.set(xlabel='step', ylabel='maximum difference', title='Convergence for optimal overrelaxation parameter')
plt.tight_layout()
plt.savefig("/Users/edouardsavalle/Desktop/University/grad/Computational_Physics/HW5/HW5_Q2/GSpotential.png", dpi=130)
plt.show()
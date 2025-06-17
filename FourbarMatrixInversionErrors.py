# FourbarMatrixInversionErrors.py
# Python version converted from Julia

# Returns:
# median(E_K)   / median(E_K)   = 1
# median(E_inv) / median(E_K)   = 2
# median(E_svd) / median(E_K)   = 142


import numpy as np
import matplotlib.pyplot as plt

# Set up matrices and constants
Lambda = np.array([[0, 1, 0],
                   [0, 0, 1],
                   [1, 0, 0]])
E = np.array([[0, -1],
              [1,  0]])
x = np.array([[1], [0]])
y = np.array([[0], [1]])
xiA = np.array([[1], [0], [0]])

def zeta(r, s):
    return np.vstack((s, s.T @ E @ r))

pi = np.pi

a = 1
b = 2
c = 1.5
d = 2.5

epsilon = 5 * pi / 180
N = 100

thetaA = np.linspace(pi - epsilon, pi + epsilon, N)
Ab = 2 * b * (a * np.cos(thetaA) - d)
Bb = 2 * b * a * np.sin(thetaA)
Cb = c**2 - a**2 - b**2 - d**2 + 2*a*d*np.cos(thetaA)
thetaB = np.arctan2(Bb, Ab) - np.arccos(Cb / np.sqrt(Ab**2 + Bb**2))

ptA = np.zeros((N, 2))
ptB = a * np.column_stack((np.cos(thetaA), np.sin(thetaA)))
ptD = np.column_stack((d * np.ones(N), np.zeros(N)))
ptC = ptB + b * np.column_stack((np.cos(thetaB), np.sin(thetaB)))

E_inv = np.zeros(N)
E_svd = np.zeros(N)
E_K = np.zeros(N)

for i in range(N):
    z1 = zeta((ptD[i, :] - ptA[i, :]).reshape((2,1)), x)
    z2 = zeta((ptD[i, :] - ptA[i, :]).reshape((2,1)), y)
    rBC = (ptC[i, :] - ptB[i, :]).reshape((2,1))
    sBC = rBC / np.linalg.norm(rBC)
    z3 = zeta((ptB[i, :] - ptA[i, :]).reshape((2,1)), sBC)
    
    A = np.hstack((z1, z2, z3)).T @ Lambda
    B = np.array([[0], [0], [(z3.T @ Lambda @ xiA).item()]])
    cross_z1z2 = np.cross(z1.flatten(), z2.flatten()).reshape((3,1))
    K = cross_z1z2 @ z3.T / (cross_z1z2.T @ z3)
    
    B_inv = A @ np.linalg.inv(A) @ B
    e_inv = B_inv - B
    E_inv[i] = np.linalg.norm(e_inv[1:])

    U, S, Vt = np.linalg.svd(A)
    C = (U.T @ B).flatten() / S
    B_svd = A @ (Vt.T @ C.reshape(-1,1))
    e_svd = B_svd - B
    E_svd[i] = np.linalg.norm(e_svd[1:])

    e_K = A @ (Lambda.T @ K @ Lambda @ xiA) - B
    E_K[i] = np.linalg.norm(e_K[1:])

plt.plot(thetaA, E_inv, label="E_inv")
plt.plot(thetaA, E_svd, label="E_svd")
plt.plot(thetaA, E_K, label="E_K")
plt.xlabel(r'$\theta_A$ [rad]')
plt.ylabel('Error Norm')
plt.legend()
plt.title('Matrix Inversion Error Metrics for Four-Bar Linkage')
plt.grid(True)
plt.show()

# Calculate and display the requested ratios
med_E_K = np.median(E_K)
med_E_inv = np.median(E_inv)
med_E_svd = np.median(E_svd)

ratio_K = med_E_K / med_E_K
ratio_inv = med_E_inv / med_E_K
ratio_svd = med_E_svd / med_E_K

print(f"median(E_K)   / median(E_K)   = {ratio_K:.3g}")
print(f"median(E_inv) / median(E_K)   = {ratio_inv:.3g}")
print(f"median(E_svd) / median(E_K)   = {ratio_svd:.3g}")

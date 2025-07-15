# SphericalFourbarInversionErrors.py
# Python version converted from Julia

# Returns:
# median(E_K)   / median(E_K)   = 1
# median(E_inv) / median(E_K)   = 0.995
# median(E_svd) / median(E_K)   = 26.5

import numpy as np
import matplotlib.pyplot as plt

n = 100  # number of samples

# spheres radii
a1 = a2 = a3 = a4 = 3.0

pi = 3.14159265359
epsilon = 5 * pi / 180

scale = 100

# arc lengths
alpha1 = pi / 4
alpha2 = pi / 2
alpha3 = 3 * pi / 8
alpha4 = 5 * pi / 8

# points
ptO = np.zeros((n, 3))
ptA = np.column_stack([a1 * np.ones(n), np.zeros(n), np.zeros(n)])
ptB = np.zeros((n, 3))
ptC = np.zeros((n, 3))
ptD = np.zeros((n, 3))

# sinusoidal input motion
theta1 = np.linspace(pi - epsilon, pi + epsilon, n)

k = 1

# angle between AB and BC
A = (np.cos(alpha1) * np.sin(alpha2) * np.sin(alpha4) * np.cos(theta1)
     - np.sin(alpha1) * np.sin(alpha2) * np.cos(alpha4))
B = -np.sin(alpha2) * np.sin(alpha4) * np.sin(theta1)
C = (np.cos(alpha3) - np.cos(alpha1) * np.cos(alpha2) * np.cos(alpha4)
     - np.sin(alpha1) * np.cos(alpha2) * np.sin(alpha4) * np.cos(theta1))
theta2 = np.arctan2(B, A) + k * np.arccos(C / np.sqrt(A ** 2 + B ** 2))

# angle between BC and CD
A2 = (np.sin(alpha1) * np.sin(alpha3) * np.cos(alpha4) * np.cos(theta1)
      - np.cos(alpha1) * np.sin(alpha3) * np.sin(alpha4))
B2 = np.sin(alpha1) * np.sin(alpha3) * np.sin(theta1)
C2 = (np.cos(alpha2) - np.cos(alpha1) * np.cos(alpha3) * np.cos(alpha4)
      - np.sin(alpha1) * np.cos(alpha3) * np.sin(alpha4) * np.cos(theta1))
theta3 = np.arctan2(B2, A2) - k * np.arccos(C2 / np.sqrt(A2 ** 2 + B2 ** 2))

theta4 = np.zeros(n)

# Output
OmegaCD = np.zeros((n, 3))
OmegaCD_inv = np.zeros((n, 3))
OmegaCD_K = np.zeros((n, 3))

E_inv = np.zeros(n)
E_K = np.zeros(n)
E_svd = np.zeros(n)

def normalize(v):
    norm = np.linalg.norm(v)
    if norm == 0:
        return v
    return v / norm

for i in range(n):
    # Homogeneous transforms
    def Hx(theta):
        return np.array([
            [1, 0, 0, 0],
            [0, np.cos(theta), -np.sin(theta), 0],
            [0, np.sin(theta),  np.cos(theta), 0],
            [0, 0, 0, 1]
        ])
    def Hz(alpha):
        return np.array([
            [np.cos(alpha), -np.sin(alpha), 0, 0],
            [np.sin(alpha),  np.cos(alpha), 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1]
        ])

    H_theta1 = Hx(theta1[i])
    H_theta2 = Hx(theta2[i])
    H_theta3 = Hx(theta3[i])
    H_theta4 = Hx(theta4[i])

    H_alpha1 = Hz(alpha1)
    H_alpha2 = Hz(alpha2)
    H_alpha3 = Hz(alpha3)
    H_alpha4 = Hz(alpha4)

    tmpB = H_theta1 @ H_alpha1 @ np.array([a1, 0, 0, 1])
    ptB[i, :] = tmpB[:3]
    tmpC = H_theta1 @ H_alpha1 @ H_theta2 @ H_alpha2 @ np.array([a2, 0, 0, 1])
    ptC[i, :] = tmpC[:3]
    tmpD = H_theta4 @ H_alpha4 @ np.array([a4, 0, 0, 1])
    ptD[i, :] = tmpD[:3]

    # Normalized vectors from O to X
    sA = normalize(ptA[i, :] - ptO[i, :])
    sB = normalize(ptB[i, :] - ptO[i, :])
    sC = normalize(ptC[i, :] - ptO[i, :])
    sD = normalize(ptD[i, :] - ptO[i, :])

    theta1p = 1

    # K method
    crossBC = np.cross(sB, sC)
    dot_BC_A = np.dot(crossBC, sA)
    dot_BC_D = np.dot(crossBC, sD)
    vec = (dot_BC_A * theta1p / dot_BC_D) * sD
    OmegaCD_K[i, :] = vec

    # INV method
    A_mat = np.vstack((
        np.cross(sD, sB),
        np.cross(sC, sD),
        np.cross(sB, sC)
    ))
    B_vec = np.array([0, 0, np.dot(np.cross(sB, sC), sA)])
    OmegaCD_inv[i, :] = np.linalg.solve(A_mat, B_vec)

    B_inv = A_mat @ np.linalg.solve(A_mat, B_vec)
    e_inv = B_inv - B_vec
    E_inv[i] = scale * np.linalg.norm(e_inv)

    # K error
    e_K = A_mat @ vec - B_vec
    E_K[i] = scale * np.linalg.norm(e_K)

    # SVD method
    U, S, Vt = np.linalg.svd(A_mat)
    # Solve for x in A x = B_vec using SVD (minimum-norm solution)
    C = (U.T @ B_vec) / S
    B_svd = A_mat @ (Vt.T @ C)
    e_svd = B_svd - B_vec
    E_svd[i] = scale * np.linalg.norm(e_svd)

# Plotting
# plt.plot(theta1, E_inv, label='E_inv')
# plt.plot(theta1, E_svd, label='E_svd')
# plt.plot(theta1, E_K, label='E_K')
# plt.xlabel(r'$\theta_1$ [rad]')
# plt.ylabel('Error Norm')
# plt.title('Spherical Fourbar Matrix Inversion Error Metrics')
# plt.legend()
# plt.grid(True)
# plt.show()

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
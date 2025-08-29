#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# phi: 0..2pi; psi: -pi/2..pi/2
def spherical_to_cartesian(phi, psi):
    """Convert spherical (phi, psi) to Cartesian coordinates on unit sphere."""
    x = np.cos(psi) * np.cos(phi)
    y = np.cos(psi) * np.sin(phi)
    z = np.sin(psi)
    return np.array([x, y, z])

def sample_points_on_cap(center_vec, d, n):
    """Sample n points within cosine distance < d from center_vec."""
    theta_max = np.arccos(1 - d)  # angular radius

    # sample cos(theta) uniformly
    u = np.random.uniform(np.cos(theta_max), 1, size=n)
    theta = np.arccos(u)
    phi = np.random.uniform(0, 2*np.pi, size=n)

    # local coordinates (cap centered at north pole)
    xs = np.sin(theta) * np.cos(phi)
    ys = np.sin(theta) * np.sin(phi)
    zs = np.cos(theta)
    local_points = np.vstack([xs, ys, zs])

    # rotate north pole [0,0,1] to center_vec
    north = np.array([0,0,1])
    v = np.cross(north, center_vec)
    s = np.linalg.norm(v)
    if s < 1e-12:  # already aligned
        R = np.eye(3)
    else:
        c = np.dot(north, center_vec)
        vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
        R = np.eye(3) + vx + vx@vx * ((1-c)/(s**2))

    rotated_points = R @ local_points
    return rotated_points.T

def generate_points(phi, psi, d, n):
    center_vec = spherical_to_cartesian(phi, psi)
    return sample_points_on_cap(center_vec, d, n)

def visualize(centers, list_of_points):
    """Visualize multiple centers and their corresponding point sets."""
    fig = plt.figure(figsize=(6,6))
    ax = fig.add_subplot(111, projection='3d')

    # plot unit sphere wireframe
    u, v = np.mgrid[0:2*np.pi:40j, -np.pi/2:np.pi/2:20j]
    x = np.cos(v)*np.cos(u)
    y = np.cos(v)*np.sin(u)
    z = np.sin(v)
    ax.plot_wireframe(x, y, z, color="lightgray", alpha=0.3)

    # plot each center and its points
    for i, center_vec in enumerate(centers):
        points = list_of_points[i]
        ax.scatter(*center_vec, s=80, label=f"center {i}")
        ax.scatter(points[:,0], points[:,1], points[:,2], s=20, alpha=0.6)

    ax.set_box_aspect([1,1,1])
    ax.legend()
    plt.show()

def save_points_to_txt(list_of_points, filename_txt, filename_pointd):
    """Save all generated points into a single 2D numpy array and dump to a txt file."""
    all_points = np.vstack(list_of_points)
    np.savetxt(filename_txt, all_points, fmt='%.6f')

    dim = 3
    col = np.full((all_points.shape[0], 1), dim)
    with_dim  = np.hstack((col, all_points)) # concatenate along axis=1

    fmt = ['%d'] + ['%.6f'] * dim
    np.savetxt(filename_pointd, with_dim, fmt=fmt)


# Example usage
n = 20
phi0, psi0 = 0, -0.1   # reference point 1
phi1, psi1 = 3.14, 0.1  # reference point 2
phi2, psi2 = 0, 1.57  # reference point 2

points0 = generate_points(phi0, psi0, d=0.05, n=n)
points1 = generate_points(phi1, psi1, d=0.1, n=n)
points2 = generate_points(phi2, psi2, d=0.05, n=n)

save_points_to_txt( [points0, points1, points2], "points.txt", "points.pointd")

centers = [spherical_to_cartesian(phi0, psi0), spherical_to_cartesian(phi1, psi1), spherical_to_cartesian(phi2, psi2)]
visualize(centers, [points0, points1, points2])

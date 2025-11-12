import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from SESC_tools import *

class SESC_visu:
    def __init__(self):
        return

    def __call__(self, fpath, etas, trajectory):
        #colors = list(mcolors.CSS4_COLORS.keys())[:10]
        colors = ["purple", "cyan", "blue", "red", "yellow", "orange"]
        X =  np.random.uniform(0.5, 1, size=(15, 2))
        Y =  np.random.uniform(-1., -0.5, size=(10,2))
        W =  np.random.uniform(-0.4, 0.5, size=(5,2))
        Z = np.concatenate((X,Y,W), axis = 0)
        print(Z.shape)

        # plot circles
        fig, ax = plt.subplots()
        for i in range(len(etas)):
            C,R = self.transform_points(Z, etas[i])
            for (cx, cy), r in zip(C, R):
                circle = plt.Circle((cx, cy), r, color=colors[i% len(colors)], fill=False, linewidth=2)
                ax.add_patch(circle)

        # with or without traj
        msg = "No trajectory to plot" if trajectory is None else "Plotting trajectory"
        print(msg)

        ax.set_xlim(-4., 4.)
        ax.set_ylim(-4., 4.)
        ax.set_aspect('equal')
        plt.show()

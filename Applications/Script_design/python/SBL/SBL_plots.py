import pdb
import numpy as np
import matplotlib.pyplot as plt
from sklearn.neighbors import KernelDensity
from matplotlib.colors import ListedColormap
from scipy.stats import spearmanr


class SBL_plots:
    @staticmethod
    def density_estimate_2D_heatmap(points, bandwidth, xlabel, ylabel, title, ofpath, verbose=False, view=False, corr=False):
        x_min = min(points[:, 0]); x_max = max(points[:, 0])
        y_min = min(points[:, 1]); y_max = max(points[:, 1])

        # Compute kernel density estimation
        kde = KernelDensity(bandwidth=bandwidth, kernel='gaussian')
        kde.fit(points)

        # Create grid for plotting
        x_grid = np.linspace(x_min, x_max, 100)
        y_grid = np.linspace(y_min, y_max, 100)
        X, Y = np.meshgrid(x_grid, y_grid)
        grid_points = np.vstack([X.ravel(), Y.ravel()]).T



        # Evaluate the density over the grid
        log_density = kde.score_samples(grid_points)
        density = np.exp(log_density).reshape(X.shape)

        suffix = ""
        if corr:
            xx = points[:,0]; yy  = points[:,1]
            corr_pearson = np.corrcoef(xx,yy)[0, 1] # take the off-diagonal element
            corr_spearman, _ = spearmanr(xx, yy)    # correlation and p-value
            suffix = "rho_P=%.2f; rho_S=%.2f" % (corr_pearson, corr_spearman)

        # Plot the density as a heatmap
        plt.figure(figsize=(8, 6))
        plt.contourf(X, Y, density, levels=50, cmap='coolwarm')
        plt.colorbar(label='Density')
        plt.scatter(points[:, 0], points[:, 1], s=2, color='black') # label=label)
        plt.legend()
        plt.title(title + suffix)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)

        plt.savefig(ofpath)
        if verbose:
            print("Dumped ",ofpath)

        if view:
            plt.show()
        plt.close()

    @staticmethod
    def histogram_2D_multiplicities(points, xlabel, ylabel, title, ofpath, verbose=False, view=False):
        # Extract x and y coordinates
        x_coords = [points[:, 0]][0]; x_min = min(x_coords); x_max = max(x_coords)
        y_coords = [points[:, 1]][0]; y_min = min(y_coords); y_max = max(y_coords)

        # Define the bins (for a 2D lattice, each bin could be 1 unit wide)
        # NB: we use the same range to avoid distorsions
        x_bins = np.arange(x_min-0.5, y_max+1.5, 1)
        y_bins = np.arange(x_min-0.5, y_max+1.5, 1)

        # Compute the 2D histogram
        hist, xedges, yedges = np.histogram2d(x_coords, y_coords, bins=[x_bins, y_bins])

        ax = plt.gca() # Get current axis
        ax.set_aspect('equal')  # Ensures equal scaling for x and y

        # Plot the 2D histogram (heatmap)
        plt.figure(figsize=(8, 6))
        plt.imshow(hist.T, origin='lower', cmap='Blues', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]])
        plt.colorbar(label='Multiplicity (Count)')
        plt.title(title)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)

        plt.savefig(ofpath)
        if verbose:
            print("Dumped ",ofpath)

        if view:
            plt.show()
        plt.close()

    @staticmethod
    def barplot_2D_multiplicities(ppoints, xlabel, ylabel, clabel, title, ofpath, verbose=False, view=False, rule="max", square_matrix=False, split_diag=False, upper_label="Upper Triangle", lower_label="Lower Triangle"):
        # Extract x and y coordinates
        x_coords = [int(x) for x in ppoints[:, 0]]
        y_coords = [int(x) for x in ppoints[:, 1]]
        values = [x for x in ppoints[:, 2]]
        points = zip(x_coords, y_coords, values)
        print("POINTS", points)
        x_min = min(x_coords); x_max = max(x_coords)
        y_min = min(y_coords); y_max = max(y_coords)
        if square_matrix:
            x_min = min(x_min, y_min)
            y_min = min(x_min, y_min)
            x_max = max(x_max, y_max)
            y_max = max(x_max, y_max)

        # Define the bins (for a 2D lattice, each bin could be 1 unit wide)
        # NB: we use the same range to avoid distorsions
        x_bins = np.arange(x_min-0.5, x_max+1.5, 1)
        y_bins = np.arange(y_min-0.5, y_max+1.5, 1)
        nx_bins, ny_bins = len(x_bins), len(y_bins)
        sx_bins, sy_bins = (x_max-x_min+1)/nx_bins, (y_max-y_min+1)/ny_bins
        print("SIZE BIN", sx_bins, sy_bins)
        multiplicities = np.zeros((nx_bins, ny_bins))

        if rule == "mean":
            norm = np.zeros((nx_bins, ny_bins))
        elif rule == "median":
            multmed = {}
        elif rule == "count":
            unique = {}
        if rule == "multicount":
            unique = {}
            ucount = {}
            unorm = np.zeros((nx_bins, ny_bins))
        for x, y, m in points:
            ix_bin = int((x-x_min+0.5))
            iy_bin = int((y-y_min+0.5))
            print(ix_bin,iy_bin)
            if rule == "max":
                multiplicities[ix_bin,iy_bin] = max(multiplicities[ix_bin,iy_bin], m)
            elif rule == "mean":
                multiplicities[ix_bin,iy_bin] += m
                norm[ix_bin,iy_bin] += 1
            elif rule == "median":
                if (ix_bin,iy_bin) not in multmed:
                    multmed[(ix_bin,iy_bin)] = []
                multmed[(ix_bin,iy_bin)].append(m)
            elif rule == "count" :
                if (ix_bin,iy_bin) not in unique:
                    unique[(ix_bin,iy_bin)] = set()
                unique[(ix_bin,iy_bin)].add(m)
            elif rule == "multicount" :
                if (ix_bin,iy_bin) not in unique:
                    unique[(ix_bin,iy_bin)] = set()
                    ucount[(ix_bin,iy_bin)] = 0
                for subm in m.split(","):
                    unique[(ix_bin,iy_bin)].add(subm)
                ucount[(ix_bin,iy_bin)] += len(m.split(","))
                unorm[ix_bin,iy_bin] += 1
        if rule == "mean":
            norm[norm==0] = 1
            multiplicities /= norm
        elif rule == "median":
            for i, j in multmed:
                med = int( (len(multmed[(i,j)])-1)//2 )
                multiplicities[i,j] = multmed[(i,j)][med]
        elif rule == "count":
            for i, j in unique:
                if i<j:
                    multiplicities[i,j] = int(list(unique[(i,j)])[0])
                else:
                    nlabels = len(unique[(i,j)])
                    multiplicities[i,j] = nlabels
            """
            Mu = max([int(list(unique[x])[0]) for x in unique if x[0]<x[1]])
            Ml = max([len(unique[x]) for x in unique])
            mu = min([int(list(unique[x])[0]) for x in unique if x[0]<x[1]])
            ml = min([len(unique[x]) for x in unique])
            for i, j in unique:
                if i<j:
                    multiplicities[i,j] = int(list(unique[(i,j)])[0])
                elif i!=j:
                    ut = int(list(unique[(j,i)])[0])/Mu
                    lt = len(unique[(i,j)])/Ml
                    multiplicities[i,j] = lt - ut #((lt - ut)**2)/(lt + ut)
            m = -np.min(np.tril(multiplicities))
            M = -np.max(np.tril(multiplicities))
            print(np.min(np.tril(np.abs(multiplicities))), np.max(np.tril(np.abs(multiplicities))), m if abs(m)>abs(M) else M)
            multiplicities[0,0] = m if abs(m)>abs(M) else M
            #for i, j in unique:
            #    if i>=j:
            #        multiplicities[i,j] /= abs(multiplicities[0,0])

            """
        elif rule == "multicount" :
            for i, j in unique:
                if i<j:
                    multiplicities[i,j] = int(list(unique[(i,j)])[0])
            for i, j in unique:
                if i>j:
                    if multiplicities[j,i] > np.max(multiplicities)/100:
                        multiplicities[i,j] = len(unique[(i,j)]) / ucount[(i,j)]
                    else:
                        multiplicities[i,j] = 0
            """
                    nlabels = len(unique[(i,j)]) / (ucount[(i,j)] / unorm[(i,j)])
                    print(i, j, len(unique[(i,j)]), (ucount[(i,j)] / unorm[(i,j)]))
                    multiplicities[i,j] = nlabels
            for i, j in unique:
                if i>j:
                    if multiplicities[j,i] > np.max(multiplicities)/10:
                        multiplicities[i,j] = multiplicities[i,j] /  multiplicities[j,i]
                    else:
                        multiplicities[i,j] = 0
            """

        m_min = multiplicities.min(); m_max = multiplicities.max()

        ax = plt.gca() # Get current axis
        ax.set_aspect('equal')  # Ensures equal scaling for x and y

        # Plot the 2D histogram (heatmap)
        if split_diag:
            if not square_matrix:
                sys.exit("split_diag option is only available if square_matrix option is True")
            lower_triangle_mask = np.tril(np.ones_like(multiplicities.T, dtype=bool))
            upper_triangle_mask = np.triu(np.ones_like(multiplicities.T, dtype=bool))
            lower_cmap = ListedColormap(plt.cm.Blues(np.linspace(0, 1, 256)))
            upper_cmap = ListedColormap(plt.cm.Reds(np.linspace(0, 1, 256)))
            #upper_cmap = ListedColormap(plt.cm.bwr(np.linspace(0, 1, 256)))
            fig, ax = plt.subplots(figsize=(8, 6))
            lower_matrix = np.ma.masked_where(~lower_triangle_mask, multiplicities.T)
            ax.imshow(lower_matrix, cmap=lower_cmap, interpolation='none', origin='lower', extent=[x_min, x_max, y_min, y_max], aspect=sy_bins/sx_bins)
            upper_matrix = np.ma.masked_where(~upper_triangle_mask, multiplicities.T)
            ax.imshow(upper_matrix, cmap=upper_cmap, interpolation='none', origin='lower', extent=[x_min, x_max, y_min, y_max], aspect=sy_bins/sx_bins)
            cbar = plt.colorbar(ax.imshow(lower_matrix, cmap=lower_cmap, interpolation='none', origin='lower', extent=[x_min, x_max, y_min, y_max], aspect=sy_bins/sx_bins), ax=ax)
            cbar.set_label(upper_label)
            cbar = plt.colorbar(ax.imshow(upper_matrix, cmap=upper_cmap, interpolation='none', origin='lower', extent=[x_min, x_max, y_min, y_max], aspect=sy_bins/sx_bins), ax=ax)
            cbar.set_label(lower_label)
            plt.title(title)
            plt.xlabel(xlabel)
            plt.ylabel(ylabel)
            plt.plot([x_min, x_max], [x_min, x_max], color='k', linewidth=2, linestyle='--')
        else:
            multiplicities = np.triu(multiplicities)

            plt.figure(figsize=(8, 6))
            plt.imshow(multiplicities.T, origin='lower', cmap='Blues', extent=[x_min, x_max, y_min, y_max], aspect=sy_bins/sx_bins)
            plt.colorbar(label=clabel)
            plt.plot([x_min, x_max], [x_min, x_max], color='k', linewidth=2, linestyle='--')
            plt.title(title)
            plt.xlabel(xlabel)
            plt.ylabel(ylabel)

        plt.savefig(ofpath)
        if verbose:
            print("Dumped ",ofpath)

        if view:
            plt.show()
        plt.close()


    @staticmethod
    def histogram_2D_multiplicities_and_diagonal(points, xlabel, ylabel, title, ofpath, verbose=False, view=False):
        # Extract x and y coordinates
        x_coords = [points[:, 0]][0]; x_min = min(x_coords); x_max = max(x_coords)
        y_coords = [points[:, 1]][0]; y_min = min(y_coords); y_max = max(y_coords)

        # Define the bins (for a 2D lattice, each bin could be 1 unit wide)
        # NB: we use the same range to avoid distorsions
        x_bins = np.arange(x_min-0.5, x_max+1.5, 1)
        y_bins = np.arange(y_min-0.5, y_max+1.5, 1)

        # Compute the 2D histogram
        hist, xedges, yedges = np.histogram2d(x_coords, y_coords, bins=[x_bins, y_bins])

        # Plot the 2D histogram (heatmap)
        plt.figure(figsize=(8, 6))
        plt.imshow(hist.T, origin='lower', cmap='Blues', extent=[xedges[0], xedges[-1], yedges[0], yedges[-1]])
        plt.colorbar(label='Multiplicity (Count)')
        plt.title(title)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)

        # Highlight diagonal cells (x == y)
        ax = plt.gca() # Get current axis
        ax.set_aspect('equal')  # Ensures equal scaling for x and y

        for i in range(len(xedges)-1):
            # Diagonal condition: where x and y bin indices are the same
            if xedges[i] == yedges[i]:
                # Create a rectangle patch to highlight the diagonal bin
                rect = Rectangle((xedges[i], yedges[i]), 1, 1, linewidth=2, edgecolor='red', facecolor='none')
                ax.add_patch(rect)

        plt.savefig(ofpath)
        if verbose:
            print("Dumped ",ofpath)

        if view:
            plt.show()
        plt.close()


    @staticmethod
    def plot_x_y_stdevy(xvals, yvals, ysigmas, xlabel, ylabel, title, view=False, ofpath=None):
        plt.errorbar(
            xvals, yvals, yerr=ysigmas,
            fmt='o',             # marker style ('o' = circle)
            ecolor='black',      # color of error bars
            elinewidth=1,        # line width of error bars
            capsize=4,           # add little end caps
            markersize=6,        # size of scatter points
            color='blue'         # marker color
        )

        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        plt.title(title)
        plt.grid(True)

        if view:
            plt.show()

        if ofpath is not None:
            plt.savefig(ofpath)
            print("Dumped ",ofpath)

    @staticmethod
    def plot_x_y_boxplot(xvals, yvals, with_bounds, xlabel, ylabel, title, view=False, ofpath=None):
        # --- Boxplot (moustache plot) ---
        plt.figure(figsize=(8, 4))
        plt.boxplot(yvals, labels=xvals, showmeans=True)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        plt.title(title)

        # plot the 2 polylines bounding the box plots
        if with_bounds:
            # --- Compute minima ---
            mins = [min(v) for v in yvals]
            maxs = [max(v) for v in yvals]
            # --- Overlay minima and maxima---
            # "ro-" = red dots connected by line
            plt.plot(range(1, len(xvals)+1), mins, "ro-", label="Min values")
            plt.plot(range(1, len(xvals)+1), maxs, "ro-", label="Max values")

        if view:
            plt.show()

        if ofpath is not None:
            plt.savefig(ofpath)
            print("Dumped ",ofpath)

    # As above, but violin plot
    @staticmethod
    def plot_x_y_violinplot(xvals, yvals, xlabel, ylabel, title, view=False, ofpath=None):

        plt.figure(figsize=(8, 4))
        plt.violinplot(yvals, positions=range(1, len(xvals) + 1), showmeans=True, showmedians=True)
        plt.xticks(range(1, len(xvals) + 1), xvals)
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
        plt.title(title)

        if view:
            plt.show()

        if ofpath is not None:
            plt.savefig(ofpath)
            print("Dumped ",ofpath)

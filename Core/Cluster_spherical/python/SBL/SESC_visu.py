import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.colors import to_rgb
import re

from dataclasses import dataclass
from SESC_tools import *

@dataclass
class Filename_params:
    fname: str
    mu: float
    eta: float
    random_init: int

# todo: add suffixe for random init
class SESC_visu:
    def __init__(self, trajs, odir, spheres_visu = False):
        # self.m_datanpz = None
        # self.m_traj = None
        # self.m_traj_type = None
        # self.m_bary = np.mean(self.m_datatxt, axis =0)
        # self.m_ofname = None
        # self.m_eta = eta_list[0]
        self.m_trajectories = trajs
        self.m_params = []
        self.m_xmin = None
        self.m_xmax = None
        self.m_ymin = None
        self.m_ymax = None
        self.m_colors = ["cyan", "blue","purple", "red", "orange", "yellow"]
        self.m_show = True
        self.m_ifname = None
        self.m_dirname = None
        self.m_randominit = None
        self.m_n = None
        self.m_eta_list = None
        self.m_sphere_visu = spheres_visu

    def interpolate_colors(self, c1, c2, n):
        c1 = np.array(to_rgb(c1))
        c2 = np.array(to_rgb(c2))
        return [c1 + (c2 - c1) * t for t in np.linspace(0, 1, n)]

    # a/b/c/iris-4D--sescmu1dot00-sesceta0dot10--traj.npz
    # we have in tandem (traj_i, Filename_params_i)
    def extract_params(self):
        for ifpath in self.m_trajectories:
            self.m_dirname = os.path.dirname(ifpath)
            fname = os.path.basename(ifpath)
            # the input file is in the directory above

            # new antoine
            pattern = re.compile(r'^([\w\d_-]+)--sescmu(\d+dot\d+)-sesceta(\d+dot\d+)--randinit(\d+)--traj.npz') #Search for name/path/randinit/data in given trajectory
            m = pattern.search(fname)
            bis = (m.group(1), float(m.group(2).replace("dot", ".")), float(m.group(3).replace("dot", ".")), int(m.group(4)))
            self.m_ifpath = os.path.dirname(self.m_dirname) + "/%s.txt" % m.group(1) # Path of .txt file containing the data
            self.m_datatxt = np.loadtxt(self.m_ifpath)                               # Data points loaded as numpy array.
            self.m_ifname = m.group(1)                                               # Name of the file used.
            self.m_randominit = m.group(4)                                           # Index of the center used as a random initialization (-1 if no random init)
            self.m_params.append(Filename_params(*bis))                              # *tmp : from tuple to list for the class constructor
            
    def __call__(self):
        self.extract_params()
        etas = [p.eta for p in self.m_params]
        num_etas = len(list(set(etas))) # num distinct etas
        tools = SESC_tools()
                
        if num_etas == 1:
            self.m_multiple_etas = False
        else:
            self.m_multiple_etas = True
        if self.m_multiple_etas:   # Case 1, >1 etas: show spheres  + endpoints of trajs
            fig, ax = plt.subplots()
            self.m_colors = self.interpolate_colors('purple', 'green', len(etas))
            ofnamepng = "%s/%s" % (self.m_dirname, self.m_ifname)
            temp = []
            for i,eta in enumerate(etas):
                C, R = tools.transform_pointsPython(X=self.m_datatxt, eta=eta)
                (n,) = R.shape
                self.m_n = n
                self.draw_points(C,R,fig,ax)
                if self.m_sphere_visu:
                    self.draw_circles(C,R,fig,ax, self.m_colors[i])
                self.m_colors = self.interpolate_colors('cyan', 'orange', len(etas))
                temp.append(self.plot_end_traj(self.m_trajectories[i],fig, ax, self.m_colors[i], eta=eta))
                self.plot_dotted_line(temp, fig,ax)
                ofnamepng += "-%s" % (eta)
            ofnamepng += "-traj.png"
            ax.set_xlim(-1.7,1.9)
            ax.set_ylim(-.5,1.7)
            ax.set_aspect('equal')
            if self.m_show:
                plt.show()
            fig.savefig(ofnamepng, dpi=300)

        else: # Case 2, 1 eta; display spheres and all trajs
            eta = etas[0]
            C, R = tools.transform_pointsPython(X=self.m_datatxt, eta=etas[0])
            self.m_colors = self.interpolate_colors('green', 'purple', len(self.m_params))
            (n,) = R.shape
            self.m_n = n
            fig, axes = plt.subplots(1, 2, figsize=(10, 4))
            self.draw_points(C,R,fig,axes)
            self.draw_circles(C, R, fig, axes)
            for i in range(len( self.m_params)):
                self.plot_traj(self.m_trajectories[i], fig, axes)
            # Adjust layout
            axes[0].set_title("Spheres configurations")
            axes[1].set_title("Trajectory")
            fig.tight_layout()
            axes[1].set_aspect('equal')
            axes[0].set_aspect('equal')
            # Set zoomed-in limits
            c = 0.5
            x_length = self.m_xmax - self.m_xmin
            y_length = self.m_ymax - self.m_ymin
            axes[1].set_xlim(self.m_xmin-c*x_length, self.m_xmax+c*x_length)      # Zoom in on part of x-axis
            axes[1].set_ylim(self.m_ymin-c*y_length, self.m_ymax+c*y_length)   # Zoom in vertically
            if self.m_show:
                plt.show()
            ofnamepng = "%s/%s-%s-traj.png" % (self.m_dirname, self.m_ifname, eta)
            # Optionally save the figure
            fig.savefig(ofnamepng, dpi=300)

    def plot_end_traj(self, ifname, fig, ax, color,eta):
        datanpz = np.load(ifname)
        traj = datanpz['traj']
        (n,d) = traj.shape
        a, b = traj[n-1, 0], traj[n-1, 1]
        ax.plot(a,b,'o', color=color, markersize = 11, markerfacecolor='None')
        r = 0
        c = 0
        for i in range(self.m_n):
            l =  np.linalg.norm(traj[n-1] - self.m_datatxt[i])**2
            r += l
        r /= (self.m_n-1)
        r = np.sqrt(eta*r)
        circle = plt.Circle((a, b), radius= r, color=color, fill=False, linewidth=2)
        ax.add_patch(circle)
        return (a,b, color)

    def plot_dotted_line(self,L,fig,ax):
        d_spacing = 0.02   # spacing between dots (in data units)
        dot_size  = 2
        for i, (a, b, c) in enumerate(L):
            # connect to previous point if exists
            if i > 0:
                a_prev, b_prev, _ = L[i-1]
                # Direction arrow
                ax.annotate(
                    "",
                    xy=(a, b),
                    xytext=(a_prev, b_prev),
                    arrowprops=dict(arrowstyle="->", color="grey", lw=0.9)
                )
                
    def draw_points(self, C, R, fig, ax):
        bary = np.mean(C, axis = 0) #Center of mass to be plotted.
        if self.m_multiple_etas:
            ax.plot(bary[0], bary[1],'r', marker='.', markerfacecolor='none', markersize=11)
            for i in range(self.m_n):
                ax.plot(self.m_datatxt[i,0], self.m_datatxt[i,1], 'ko', markersize = 5) #Plotting datapoints.
        else:
            ax[0].plot(bary[0], bary[1],'r', marker='.', markerfacecolor='none', markersize=13)
            ax[1].plot(bary[0], bary[1],'r', marker='.', markerfacecolor='none', markersize=13)
            for i in range(self.m_n):  #Plot the data points.
                ax[0].plot(self.m_datatxt[i,0], self.m_datatxt[i,1], 'ko', markersize = 7)
                ax[1].plot(self.m_datatxt[i,0], self.m_datatxt[i,1], 'ko', markersize = 7) 

    def draw_circles(self, C, R, fig, ax, color = None):
        xs = []
        ys = []
        ofname_circle = "%s/%s" % (self.m_dirname, self.m_ifname)
        if self.m_multiple_etas: #draw several configurations of circles in different colors
            for i in range(self.m_n):
                circle = plt.Circle((C[i,0], C[i,1]), R[i], color=color, fill=False, linewidth=1)
                xs += [C[i,0] - R[i], C[i,0] + R[i]]
                ys += [C[i,1] - R[i], C[i,1] + R[i]]
                ax.add_patch(circle)
            ax.set_xlim(min(xs), max(xs))
            ax.set_ylim(min(ys), max(ys))
        else: #draw one config of spheres
            for i in range(self.m_n):
                circle = plt.Circle((C[i,0], C[i,1]), R[i], color='silver', fill=False, linewidth=1.5) #first figure
                ax[0].add_patch(circle)
                circle2 = plt.Circle((C[i,0], C[i,1]), R[i], color='silver', fill=False, linewidth=1) #second figure
                ax[1].add_patch(circle2)
 
    def plot_traj(self, ifname, fig, axes):
        #colors = list(mcolors.CSS4_COLORS.keys())[:10]
        colors = ["purple", "cyan", "blue", "red", "yellow", "orange"]
        datanpz = np.load(ifname)
        self.m_traj, self.m_traj_type = datanpz['traj'], datanpz['traj_type'] #loading the data
        (n,d) = self.m_traj.shape
        if self.m_xmin is None: #initialize the limits of our plot if not done already
            x_min, x_max = self.m_traj[0,0], self.m_traj[0,0]
            y_min, y_max = self.m_traj[0,1], self.m_traj[0,1]
        else:
            x_min, x_max = self.m_xmin, self.m_xmax
            y_min, y_max = self.m_ymin, self.m_ymax
        for i in range(n-1):
            a,b = self.m_traj[i,0], self.m_traj[i,1]
            if a < x_min:
                x_min = a
            if a > x_max:
                x_max = a
            if b < y_min:
                y_min = b
            if b > y_max:
                y_max = b
            x = [self.m_traj[i,0], self.m_traj[i+1,0]]
            y = [self.m_traj[i,1], self.m_traj[i+1,1]]
            if self.m_traj_type[i] == 0:
                axes[0].plot(x, y, '-',color='cornflowerblue', linewidth=3)  # Blue line if LineDescent
                axes[1].plot(x, y, '-',color='cornflowerblue', linewidth=3)  # Blue if LineDescent, second figure
            else:
                axes[0].plot(x, y, 'orange', '-', linewidth=3)  # Red if SphereDescent
                axes[1].plot(x, y, 'orange', '-',linewidth=3)  # Red if SphereDescent, second figure
            axes[0].plot(a, b, 'indigo', marker = '.') #plotting point in the trajectory
            axes[1].plot(a, b, 'indigo', marker = '.') #plotting point in the trajectory, second figure
        a,b = self.m_traj[n-1,0], self.m_traj[n-1,1]
        if a < x_min:
            x_min = a
        if a > x_max:
            x_max = a
        if b < y_min:
            y_min = b
        if b > y_max:
            y_max = b
        axes[0].plot(self.m_traj[n-1,0],self.m_traj[n-1,1], 'bo', markersize = 7, markerfacecolor='none') #Plotting the last point
        axes[1].plot(self.m_traj[n-1,0],self.m_traj[n-1,1], 'bo', markersize = 7, markerfacecolor='none') #Plotting the last point, second figure
        
        self.m_xmin, self.m_xmax = x_min, x_max
        self.m_ymin, self.m_ymax = y_min, y_max

        

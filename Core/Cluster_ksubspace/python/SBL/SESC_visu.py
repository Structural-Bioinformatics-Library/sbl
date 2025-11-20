import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from SESC_tools import *

@dataclass
class Filename_params:
    fname: str
    mu: float
    eta: float

# todo: add suffixe for random init
class SESC_visu:
    def __init__(self, trajs, odir):
        # fpath,odpath, ifname, eta_list, show = False):

        # self.m_fpath = fpath
        # self.m_ifname = ifname
        # self.m_odpath = odpath


        # self.m_datanpz = None
        # self.m_traj = None
        # self.m_traj_type = None
        # self.m_bary = np.mean(self.m_datatxt, axis =0)
        # self.m_ofname = None
        # self.m_eta = eta_list[0]
        self.m_trajectories = trajs
        self.m_params = []

        self.m_show = show
        #self.m_C = None
        #self.m_R = None


    # a/b/c/iris-4D--sescmu1dot00-sesceta0dot10--traj.npz
    # we have in tandem (traj_i, Fiilename_params_i)
    def extract_params(self):
        for ifpath in self.m_trajectories:
            dirname = os.path.dirname(ifpath)
            fname = os.path.basename(ifpath)
            # the input file is in the directory above
            self.m_ifpath = os.path.dirname(dirname) + "/%s.txt" % fname
            self.m_datatxt = np.loadtxt(self.m_fpath)
            pattern = re.compile(r'^([\w\d_-]+)--sescmu(\d+dot\d+)-sesceta(\d+dot\d+)-randinit(\d+)')
            m = pattern.search(fname)

            bis = (m.group(1), float(m.group(2).replace("dot", ".")), float(m.group(3).replace("dot", ".")), int(m.group(4)))
            self.m_params.append( Fiilename_params(*bis) ) # *tmp : from tuple to list for the class constructor

    def __call__(self):

        etas = [p.eta for p in self.m_params]
        num_eta = len(list(set(eta))) # num discting etas

        # Case 1, 1 eta; display spheres an all trajs
        C, R = tools.transform_pointsPython(X=self.m_datatxt, eta=etas[0])
        self.draw_circles(C, R)
        for i in range(len( self.m_params)):
            plot_one_traj(self.m_trajectories[i])

        # Case 2, >1 etas: show spheres  + endpoints of trajs


        tools = SESC_tools()
        # traj for thatfile
        if len(self.m_eta_list)==1 :
            self.m_C, self.m_R = tools.transform_pointsPython(X=self.m_datatxt, eta=self.m_eta)
            self.traj_plot()



   def draw_circles(self, C, R):
            xs = []
            ys = []
            ofname_circle = "%s/%s" % (self.m_odpath, self.m_ifname)
            bigfig, bigax = plt.subplots()
            for j,eta in enumerate(self.m_eta_list):
                self.m_eta = eta
                colors = ["cyan", "blue","purple", "red", "orange", "yellow"]
                C, R = tools.transform_pointsPython(X=self.m_datatxt, eta=eta)
                (n,) = R.shape
                print(j)
                for i in range(n):
                    #bigax.plot(self.m_datatxt[i,0], self.m_datatxt[i,1], 'mo')
                    circle = plt.Circle((C[i,0], C[i,1]), R[i], color=colors[j], fill=False, linewidth=1)
                    xs += [C[i,0] - R[i], C[i,0] + R[i]]
                    ys += [C[i,1] - R[i], C[i,1] + R[i]]
                    bigax.add_patch(circle)
                ofname_circle += "-%s" % (eta)
                self.traj_plot()
            ofname_circle +="-circles.png"
            #bigax.legend()
            bigax.set_xlim(min(xs), max(xs))
            bigax.set_ylim(min(ys), max(ys))
            bigax.set_aspect('equal')
            bigfig.tight_layout()
            bigfig.savefig(ofname_circle, dpi=300)



    def plot_one_traj(self, ifname):
        #colors = list(mcolors.CSS4_COLORS.keys())[:10]
        colors = ["purple", "cyan", "blue", "red", "yellow", "orange"]
        tools = SESC_tools()

        self.m_datanpz = np.load(ifname)

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        (n,) = R.shape
        for i in range(n):
            axes[0].plot(self.m_datatxt[i,0], self.m_datatxt[i,1], 'mo', markersize = 5)
            circle = plt.Circle((C[i,0], C[i,1]), R[i], color='blue', fill=False, linewidth=1)
            axes[0].add_patch(circle)
            circle2 = plt.Circle((C[i,0], C[i,1]), R[i], color='blue', fill=False, linewidth=1)
            axes[1].add_patch(circle2)



        self.m_traj, self.m_traj_type = self.m_datanpz['traj'], self.m_datanpz['traj_type']
        msg = "No trajectory to plot" if self.m_traj is None else "Plotting trajectory"
        axes[0].plot(self.m_bary[0], self.m_bary[1],'ko', marker = 'x')
        axes[1].plot(self.m_bary[0], self.m_bary[1],'ko', marker = 'x')
        print(msg)
        (n,d) = self.m_traj.shape
        x_min, x_max = self.m_traj[0,0], self.m_traj[0,0]
        y_min, y_max = self.m_traj[0,1], self.m_traj[0,1]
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
            axes[0].plot(a, b, 'bo') #plotting point in the trajectory
            axes[1].plot(a, b, 'bo') #plotting point in the trajectory
            y = [self.m_traj[i,1], self.m_traj[i+1,1]]
            if self.m_traj_type[i] == 0:
                axes[0].plot(x, y, 'g-', linewidth=2)  # Green if LineDescent
                axes[1].plot(x, y, 'g-', linewidth=2)  # Green if LineDescent
            else:
                axes[0].plot(x, y, 'r-', linewidth=2)  # Red if SphereDescent
                axes[1].plot(x, y, 'r-', linewidth=2)  # Red if SphereDescent
        a,b = self.m_traj[n-1,0], self.m_traj[n-1,1]
        if a < x_min:
            x_min = a
        if a > x_max:
            x_max = a
        if b < y_min:
            y_min = b
        if b > y_max:
            y_max = b
        axes[0].plot(self.m_traj[n-1,0],self.m_traj[n-1,1], 'ro')
        axes[1].plot(self.m_traj[n-1,0],self.m_traj[n-1,1], 'ro')
        # Set zoomed-in limits
        axes[1].set_xlim(x_min-1, x_max+1)      # Zoom in on part of x-axis
        axes[1].set_ylim(y_min-1, y_max+1)   # Zoom in vertically

        # Adjust layout
        axes[0].set_title("Spheres configurations")
        axes[1].set_title("Trajectory")
        fig.tight_layout()
        axes[1].set_aspect('equal')
        axes[0].set_aspect('equal')
        if self.m_show:
            plt.show()
        ofnamepng = "%s/%s-%s-traj.png" % (self.m_odpath, self.m_ifname, self.m_eta)
        # Optionally save the figure
        fig.savefig(ofnamepng, dpi=300)

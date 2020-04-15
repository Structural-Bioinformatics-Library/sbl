import random
import numpy
import matplotlib.pyplot as plt
import pdb
import re

# E.<x,y> = EuclideanSpace()
# print(E)
# p = E((3,-2), name='p')
# print(p)

import matplotlib.pyplot as plt


# distance on S^1
#i################################################################################

def point_theta(theta):
    return vector( [cos(theta), sin(theta) ])

# p: data point; x: eval point
def dist_on_S1_points(p,x):
    n = norm(p-x)
    return 2*arcsin(n/2.)

def dist_on_S1_angles(angle_p,angle_x):
    d = abs(angle_p-angle_x)
    return min(d, 2*pi-d)

# p: data point; angle_x: angle defining eval point x
def dist_on_S1_angles_via_points(angle_p, aa):
    n = sqrt( (cos(aa)-cos(angle_p))^2 + (sin(aa)-cos(angle_p))^2  )
    return 2*arcsin(n/2.)

# functions of symbolic variables
# http://doc.sagemath.org/html/en/reference/calculus/sage/calculus/calculus.html
aa = var('aa')
ff_ap(aa, xp, yp) = 2*arcsin(sqrt( (cos(aa)-xp)^2 + (sin(aa)-yp)^2  )/2)


def midangles(angles, prec):

    angles_sorted = sorted(angles)
    mids = [(angles_sorted[i]+angles_sorted[i-1])/2 for i in range(1, len(angles_sorted))]
    last = angles_sorted[0]+angles_sorted[len(angles_sorted)-1]
    if last>2*pi:
        last = last - 2*pi
    mids.append( numerical_approx(last, prec) )
    return mids


# plot circle
#i################################################################################


# Generate n point at random on the circle; distances
#i################################################################################

#pi = 3.1416

def to_360_degrees(a, prec):
    if a<0:
        a += 2*pi
    return numerical_approx(a/(2*pi)*360, prec)

def to_zero_twopi(a, prec):
    return numerical_approx(a/360.*(2*pi), prec)


def to_zero_twopi_negative(a, prec):
    if a<0:
        a += 2*pi
    return numerical_approx(a, prec)

def get_opposite_angle(a, prec):
    b = a+pi
    if b>2*pi:
        b -= 2*pi
    return numerical_approx(b, prec)

def generate_angles(N, max_angle):

    print("Warning: generating within",0," and ", max_angle)
    return numpy.random.uniform(0, max_angle, N)

def generate_points(angles):
    points = []
    for angle in angles:
        points.append( point_theta(angle) )
    return points

def check_distances(samples):
    for i in range(1,N):
        d1 =  dist_on_S1_points(samples[0], samples[i])
        d1p = dist_on_S1_angles(angles[0], angles[i])
        print(d1-d1p)
#check_distances()

def dist_to_samples_eval(x, samples, p_exponent):
    sum = 0.0
    for i in range(0,len(samples)):
        d = dist_on_S1_points(x, samples[i])
        sum += d^p_exponent
    return sum





# classical analysis
#i################################################################################

def prefered_angle_from_resultant(samples, prec):
    sumx = 0.0
    sumy = 0.0
    n = len(samples)
    for i in range(0,n):
        p = samples[i]
        sumx += p[0]; sumy += p[1]
    #return (math.atan(sumy/sumx), math.atan2(sumy, sumx))
    return numerical_approx(math.atan2(sumy/n, sumx/n),  prec)

def add_one_point(p, color, xcoords, ycoords, colors):
    xcoords.append(p[0]);
    ycoords.append(p[1])
    colors.append(color)

# this function computes the sum of  distance values for points sample every degree
# on S^1

def variance_wrt_ref_angle(theta, angles, prec):
    sum = 0
    for i in range(0, len(angles)):
        d = dist_on_S1_angles(theta, angles[i])
        sum += d*d
    return numerical_approx(sqrt(sum/len(angles)), prec)


#i################################################################################

# Plots
#i################################################################################
from matplotlib.patches import Circle  # $matplotlib/patches.py

def plot_circle( xy, radius, color="lightsteelblue", facecolor="none", alpha=1, ax=None ):
    """ add a circle to ax= or current axes
    """
        # from .../pylab_examples/ellipse_demo.py
    e = Circle( xy=xy, radius=radius )
    if ax is None:
        ax = plt.gca()  # ax = subplot( 1,1,1 )
    ax.add_artist(e)
    e.set_clip_box(ax.bbox)
    e.set_edgecolor( color )
    e.set_facecolor( facecolor )  # "none" not None
    e.set_alpha( alpha )


# Main
#i################################################################################

class Project:

    def __init__(self):
        self.prec = 53 # precision
        return

    def sample_angles(self, n):
        self.n = n

        max_angle = 2*pi
        self.angles_p = generate_angles(self.n, max_angle)

    def load_angles(self, fname, degree=True):
        tmp=numpy.loadtxt(fname).tolist()
        self.n = len(tmp)
        if degree:
            self.angles_p = [to_zero_twopi(a, self.prec) for a in tmp]
        else:
            self.angles_p = tmp
        print(self.angles_p)
        
    def load_weights(self, fname):
        tmp=numpy.loadtxt(fname).tolist()
        self.weights = tmp
        print(self.angles_p)
        
    def load_minimas(self, fname, degree=True):
        tmp=numpy.loadtxt(fname)[:,0].tolist()
        self.n = len(tmp)
        if degree:
            self.minimas_p = [to_zero_twopi(a, self.prec) for a in tmp]
        else:
            self.minimas_p = tmp
            self.global_minima_p=numpy.argmin(numpy.loadtxt(fname)[:,1])
        print(self.angles_p)


    def prepare_data_from_angles(self):
        self.points_p = generate_points(self.angles_p)

        # associated cutloci
        self.cutloci_p = [get_opposite_angle(a, self.prec) for a in self.angles_p]

        #print(self.angles_p)
        #print(self.points_p)

        # classical analysis: angle from resultant
        self.angle_from_resultant = prefered_angle_from_resultant(self.points_p, self.prec)

        str = "\n== Std dev angle from resultant: angle:%s var:%s\n\n" % \
            (to_360_degrees(self.angle_from_resultant, self.prec),\
             variance_wrt_ref_angle(self.angle_from_resultant, self.angles_p, self.prec))
        print(str)

        # DS used to sample S^1 and record information
        self.angles_x = []
        self.dists_x = []
        self.angle_x_min = -1

        # declare the sympbolic variables
        (self.func, self.deriv, self.deriv2) = var('func, deriv, deriv2')


    def minimise_geodesic_distance_function(self, p_exponent):
        # reunit DS in case we would rerun the function
        self.angles_x = []
        self.dists_x = []
        self.angle_x_min = -1

        # computation of distances
        n = 360
        for i in range(0,360, 1):
            angle_radian = numerical_approx(2*pi*i/360., self.prec);
            x = point_theta(angle_radian)
            self.angles_x.append(angle_radian)
            self.dists_x.append( dist_to_samples_eval(x, self.points_p, p_exponent) )


        index = self.dists_x.index(min(self.dists_x)) # index of the min value
        self.angle_x_min = self.angles_x[index]
        print("Angle defining the Frechet mean:",self.angle_x_min,to_360_degrees(self.angle_x_min,self.prec))
        print("std dev angle from geo:",
              to_360_degrees(self.angle_x_min, self.prec),
              variance_wrt_ref_angle(self.angle_x_min, self.angles_p, self.prec))


    # angles, samples, angle_from_resultant,  dists, angle_from_geo):
    def discretized_plot_plt(self):

        print("Plotting discretized data")
        # plot points and circle
        xs = [p[0] for p in self.points_p]
        ys = [p[1] for p in self.points_p]
        colors = ['red' for p in self.points_p] # color=['red','green','blue']

        # average angle
        # ave_angle = sum(self.angles_p)/len(self.angles_p)
        # ave_point = point_theta(ave_angle)
        # add_one_point(ave_point, 'black', xs, ys, colors)


        # add  the circle center of the circle
        center = vector([0,0])
        add_one_point(center, 'black', xs, ys, colors)

        # add  point for the angle from resultant
        pp = point_theta(self.angle_from_resultant)
        add_one_point(pp, 'blue', xs, ys, colors)

        # add point for angle found by minimizing the geodesic distance
        pg = point_theta(self.angle_x_min)
        add_one_point(pg, 'green', xs, ys, colors)

        # finally: plot
        plt.scatter(xs, ys, c=colors)

        plot_circle((0, 0), 1)
        #plt.gcf().gca().add_artist(circle)
        plt.xlim(-1.2,1.2)
        plt.ylim(-1.2,1.2)
        plt.gca().set_aspect('equal', adjustable='box')
        plt.show()

        # print(len(self.angles_x));         print(len(self.dists_x))
        plt.plot(self.angles_x, self.dists_x,  'b-')
        plt.axis([0, max(self.angles_x), min(self.dists_x), max(self.dists_x)])
        plt.show()
        print("done with discretized data")

    def discretized_plot_sagem(self, p_exponent):
        c = circle((0,0), 1, color='grey')

        for i in range(0, len(self.angles_p)):
            a = self.angles_p[i]
            pq = [point_theta(a), point_theta(get_opposite_angle(a, self.prec))]
            if i == 0:
                s_plot = line( pq, linestyle="--")
            else:
                s_plot += line( pq, linestyle="--")

        # points
        #minimas=numpy.loadtxt("%d.txt"%(p_exponent))[:,0].tolist()
        #Fpminimas=numpy.loadtxt("%d.txt"%(p_exponent))[:,1].tolist()
        #minIndex = Fpminimas.index(min(Fpminimas))
        #mini=minimas.pop(minIndex)
        p1 = self.sagem_plot_points_from_angles__S1(self.angles_p, 'red')

        # cut loci
        #ave_angle = sum(self.angles_p)/len(self.angles_p)
        #p2 = self.sagem_plot_points_from_angles__S1([ave_angle], 'black')
        p2 = self.sagem_plot_points_from_angles__S1(self.cutloci_p, 'black')

        
                # opt
        p5 = self.sagem_plot_points_from_angles__S1(self.minimas_p, 'blue')

        # opt
        p4 = self.sagem_plot_points_from_angles__S1_s([self.minimas_p[self.global_minima_p]], 'blue',40)
        # resultant
        p3 = self.sagem_plot_points_from_angles__S1([to_zero_twopi_negative(self.angle_from_resultant, self.prec)], 'green')



        g_plot = c+s_plot+p1+p2+p4+p5+p3
        g_plot.show()
        ofname = "results/circleplot-n%s-p%s.png" % (self.n, p_exponent)
        g_plot.save(ofname)

#i################################################################################
#Formal stuff with sage math
#i################################################################################
    def sagem_plot_points_from_angles__S1(self, angles, col):
        points = [(cos(a), sin(a)) for a in angles]
        plot = list_plot(points, size=20, color=col)
        return plot
    def sagem_plot_points_from_angles__S1_s(self, angles, col,Size):
        points = [(cos(a), sin(a)) for a in angles]
        plot = list_plot(points, size=Size, color=col)
        return plot
    def sagem_plot_points_from_angles__xaxis(self, angles, col):
        angles_points = [(a, 0) for a in angles]
        angles_plot = list_plot(angles_points, size=20, color=col)
        return angles_plot
    def sagem_plot_points_from_angles__xaxis_s(self, angles, col,Size):
        angles_points = [(a, 0) for a in angles]
        angles_plot = list_plot(angles_points, size=Size, color=col)
        return angles_plot
    # http://doc.sagemath.org/html/en/reference/calculus/sage/calculus/calculus.html
    def symbolic_func_and_derivative(self, p_exponent):
        print("here")
        # assemble the function and its derivative
        self.func = 0
        self.deriv = 0
        for i in range(0,len(self.angles_p)):
            p = point_theta(self.angles_p[i])
            wi = self.weights[i]
            fp = ff_ap.subs(xp = p[0])
            fp = fp.subs(yp = p[1])
            self.func += wi*fp^p_exponent

        self.deriv  = diff(self.func, aa)
        self.deriv2 = diff(self.deriv, aa)
        #print("Function:", self.func)
        #print("Derivative:", self.deriv)
        #print("Derivative 2:", self.deriv2)

    def numerics_at_cutloci(self):
        midcut = midangles(self.cutloci_p, self.prec)
        print(midcut)
        deriv_at_midcut = [(a, self.deriv.subs(aa=a)) for a in midcut]
        #deriv2_at_midcut = [(a, self.deriv2.subs(aa=a)) for a in midcut]

    # plot useful information as a funciton on 0..2pi
    def symbolic_plot(self, p_exponent):
        
        #minimas=numpy.loadtxt("%d.txt"%(p_exponent))[:,0].tolist()
        #Fpminimas=numpy.loadtxt("%d.txt"%(p_exponent))[:,1].tolist()
        #minIndex = Fpminimas.index(min(Fpminimas))
        #mini=minimas.pop(minIndex)
        p1 = self.sagem_plot_points_from_angles__xaxis(self.angles_p,'red')

        # cut loci
        #ave_angle = sum(self.angles_p)/len(self.angles_p)
        #p2 = self.sagem_plot_points_from_angles__S1([ave_angle], 'black')
        p2 = self.sagem_plot_points_from_angles__xaxis(self.cutloci_p,'black')

        
                # opt
        p5 = self.sagem_plot_points_from_angles__xaxis(self.minimas_p,'blue')

        # opt
        p4 = self.sagem_plot_points_from_angles__xaxis_s([self.minimas_p[self.global_minima_p]],'blue',40)
        # resultant
        p3 = self.sagem_plot_points_from_angles__xaxis([to_zero_twopi_negative(self.angle_from_resultant, self.prec)],'green')

        # ploting function and derivative
        plot_func = plot(self.func, (aa,0,2*pi), color='blue')
        plot_deriv = plot(self.deriv, (aa,0,2*pi), color='green')
        plot_deriv2 = plot(self.deriv2, (aa,0,2*pi), color='orange')
        

        g_plot = p1+p2+p3+p4+p5+p3+plot_func+plot_deriv+plot_deriv2
        g_plot.show()
        ofname = "results/segplot-n%s-p%s.png" % (self.n, p_exponent)
        g_plot.save(ofname)
        print("done with formal expressions")


    def run(self, p_exponent):
        self.prepare_data_from_angles()

        str = "== Running with: num points: %s exponent: %s" % (self.n, p_exponent)
        print( str )
        self.minimise_geodesic_distance_function(p_exponent)

        #self.discretized_plot_plt() # to be replaced
        self.discretized_plot_sagem(p_exponent)

        self.symbolic_func_and_derivative(p_exponent)
        self.symbolic_plot(p_exponent)
        self.numerics_at_cutloci()


# Run
#i################################################################################

# algo = Project(4)
# algo.run()
# algo.run(True)

#! /usr/bin/env python3
import sympy
from sympy import Symbol

import re  #regular expressions 
import sys #misc system
import os

#Declares all the symbols that will be used
a = Symbol('a')
b = Symbol('b')
c = Symbol('c')
d = Symbol('d')
x = Symbol('x')
y = Symbol('y')
z = Symbol('z')
xi = Symbol('xi')
yi = Symbol('yi')
zi = Symbol('zi')
xj = Symbol('xj')
yj = Symbol('yj')
zj = Symbol('zj')
xk = Symbol('xk')
yk = Symbol('yk')
zk = Symbol('zk')
xl = Symbol('xl')
yl = Symbol('yl')
zl = Symbol('zl')
u  = Symbol('u')
v  = Symbol('v')
u0  = Symbol('u0')
k  = Symbol('k')
n  = Symbol('n')

#Creates a 3D point
def point(x, y, z):
    return (x, y, z)

#Creates the symbolic points
pi = point(xi, yi, zi)
pj = point(xj, yj, zj)
pk = point(xk, yk, zk)
pl = point(xl, yl, zl)

#Computes the vector from p to q
def vec(p, q):
    return (q[0]-p[0], q[1]-p[1], q[2]-p[2])

#Computes the dot product of p
def product(p, q):
    return p[0]*q[0] + p[1]*q[1] + p[2]*q[2]

#Computes the norm of p
def norm(p):
    return sympy.sqrt(product(p, p))

#Computes the cross product of u and v
def orth(u, v):
    return (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])

#Computes the bond angle between the two vectors defined by (q,q) and (q,r)
def bond_angle(p, q, r):
    u = vec(q, p)
    v = vec(q, r)
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

#Computes the torsion angle between the two planes defined by (p,q,r) and (q,r,s)
def torsion_angle(p, q, r, s):
    u = orth(vec(p, q), vec(q, r))
    v = orth(vec(q, r), vec(r, s))
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

#Computes the gradient of the input function and prints out the C++ code of the ith component pointed by the input variable var
def print_gradient(fc, var, index):
    d = sympy.diff(fc, var)

    exp = "gradient[%d] = " % index + ("%s" % d).replace("sqrt", "CGAL::sqrt").replace("3/2", "1.5") + ";\n"

    power_index = 0
    while power_index >= 0:
        brackets = {}
        power_index = -1
        for i in range(len(exp)):
            if exp[i] == '(':
                brackets[i] = True
            elif exp[i] == ')':
                brackets[i] = False
            elif exp[i] == '*' and exp[i+1] == '*':
                power_index = i
                break

        if power_index < 0:
            continue
        
        end = power_index - 1
        begin = end
        nb_brackets = 1
        while nb_brackets > 0:
            begin -= 1
            if begin not in brackets.keys():
                continue
            if brackets[begin]:
                nb_brackets -= 1
            else:
                nb_brackets += 1
        
        if exp[end+3] == '2':
            exp = exp.replace(exp[begin:end+4], "std::pow(" + exp[begin+1:end] + ", 2)")
        else:
            exp = exp.replace(exp[begin:end+8], "std::pow(" + exp[begin+1:end] + ", 1.5)")

    print(exp)

#Prints out the necessary C++ code for computing the bond angle gradient.
def print_bond_angle_gradient():
    print("typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
    print("typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
    print("typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
    print("FT xi = S.get_x(C, p);")
    print("FT yi = S.get_y(C, p);")
    print("FT zi = S.get_z(C, p);")
    print("FT xj = S.get_x(C, q);")
    print("FT yj = S.get_y(C, q);")
    print("FT zj = S.get_z(C, q);")
    print("FT xk = S.get_x(C, r);")
    print("FT yk = S.get_y(C, r);")
    print("FT zk = S.get_z(C, r);")
    print("FT* gradient = new FT[9];")
    print("for(int i = 0; i < 9; i++) gradient[i] = 0;")
    print_gradient(bond_angle(pi, pj, pk), xi, 0)
    print_gradient(bond_angle(pi, pj, pk), yi, 1)
    print_gradient(bond_angle(pi, pj, pk), zi, 2)
    print_gradient(bond_angle(pi, pj, pk), xj, 3)
    print_gradient(bond_angle(pi, pj, pk), yj, 4)
    print_gradient(bond_angle(pi, pj, pk), zj, 5)
    print_gradient(bond_angle(pi, pj, pk), xk, 6)
    print_gradient(bond_angle(pi, pj, pk), yk, 7)
    print_gradient(bond_angle(pi, pj, pk), zk, 8)
    print("return gradient;")

#Prints out the necessary C++ code for computing the torsion angle gradient.
def print_torsion_angle_gradient():
    print("typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
    print("typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
    print("typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
    print("typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);")
    print("FT xi = S.get_x(C, p);")
    print("FT yi = S.get_y(C, p);")
    print("FT zi = S.get_z(C, p);")
    print("FT xj = S.get_x(C, q);")
    print("FT yj = S.get_y(C, q);")
    print("FT zj = S.get_z(C, q);")
    print("FT xk = S.get_x(C, r);")
    print("FT yk = S.get_y(C, r);")
    print("FT zk = S.get_z(C, r);")
    print("FT xl = S.get_x(C, s);")
    print("FT yl = S.get_y(C, s);")
    print("FT zl = S.get_z(C, s);")
    print("FT* gradient = new FT[12];")
    print("for(int i = 0; i < 12; i++) gradient[i] = 0;")
    print_gradient(torsion_angle(pi, pj, pk, pl), xi, 0)
    print_gradient(torsion_angle(pi, pj, pk, pl), yi, 1)
    print_gradient(torsion_angle(pi, pj, pk, pl), zi, 2)
    print_gradient(torsion_angle(pi, pj, pk, pl), xj, 3)
    print_gradient(torsion_angle(pi, pj, pk, pl), yj, 4)
    print_gradient(torsion_angle(pi, pj, pk, pl), zj, 5)
    print_gradient(torsion_angle(pi, pj, pk, pl), xk, 6)
    print_gradient(torsion_angle(pi, pj, pk, pl), yk, 7)
    print_gradient(torsion_angle(pi, pj, pk, pl), zk, 8)
    print_gradient(torsion_angle(pi, pj, pk, pl), xl, 9)
    print_gradient(torsion_angle(pi, pj, pk, pl), yl, 10)
    print_gradient(torsion_angle(pi, pj, pk, pl), zl, 11)
    print("return gradient;")


    
#print(sympy.diff(k*(u-u0)*(u-u0)/2, u))
#print(sympy.diff(k*(1 + sympy.cos(n*u-u0)), u))
#print(sympy.diff(k*(xi/(u*u*u*u*u*u) + xj)/(u*u*u*u*u*u), u))
#print(sympy.diff(xi*xj/(k*u), u))
#print(sympy.diff(sympy.sqrt((1. - sympy.cos(u)**2)), u))
#print(sympy.diff((1. + sympy.cos(u))*a + (1. - sympy.cos(u))*b + (1. + sympy.cos(u)*(4.*sympy.cos(u)*sympy.cos(u) - 3.))*c + d/sympy.sqrt(2)*(sympy.cos(u) + sympy.sin(u)), u))
#print_bond_angle_gradient()
#print_torsion_angle_gradient()

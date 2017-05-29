#! /usr/bin/python
import sympy
from sympy import Symbol

import re  #regular expressions 
import sys #misc system
import os

#declares all the symbols that will be used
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

def point(x, y, z):
    return (x, y, z)
pi = point(xi, yi, zi)
pj = point(xj, yj, zj)
pk = point(xk, yk, zk)
pl = point(xl, yl, zl)

def vec(p, q):
    return (q[0]-p[0], q[1]-p[1], q[2]-p[2])

def product(p, q):
    return p[0]*q[0] + p[1]*q[1] + p[2]*q[2]

def norm(p):
    return sympy.sqrt(product(p, p))

def orth(u, v):
    return (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])

def bond_angle(p, q, r):
    u = vec(p, q)
    v = vec(r, q)
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

def torsion_angle(p, q, r, s):
    u = orth(vec(p, q), vec(q, r))
    v = orth(vec(q, r), vec(r, s))
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

def print_gradient(fc, var):
    d = sympy.diff(fc, var)

    exp = "gradient.push_back(" + ("%s" % d).replace("sqrt", "CGAL::sqrt").replace("3/2", "1.5") + ");"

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
            exp = exp.replace(exp[begin:end+4], "CGAL::pow(" + exp[begin+1:end] + ", 2)")
        else:
            exp = exp.replace(exp[begin:end+8], "CGAL::pow(" + exp[begin+1:end] + ", 1.5)")

    print(exp)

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
    print("std::vector<FT> gradient;")
    print_gradient(bond_angle(pi, pj, pk), xi)
    print_gradient(bond_angle(pi, pj, pk), yi)
    print_gradient(bond_angle(pi, pj, pk), zi)
    print_gradient(bond_angle(pi, pj, pk), xj)
    print_gradient(bond_angle(pi, pj, pk), yj)
    print_gradient(bond_angle(pi, pj, pk), zj)
    print_gradient(bond_angle(pi, pj, pk), xk)
    print_gradient(bond_angle(pi, pj, pk), yk)
    print_gradient(bond_angle(pi, pj, pk), zk)
    print("return gradient;")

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
    print("std::vector<FT> gradient;")
    print_gradient(torsion_angle(pi, pj, pk, pl), xi)
    print_gradient(torsion_angle(pi, pj, pk, pl), yi)
    print_gradient(torsion_angle(pi, pj, pk, pl), zi)
    print_gradient(torsion_angle(pi, pj, pk, pl), xj)
    print_gradient(torsion_angle(pi, pj, pk, pl), yj)
    print_gradient(torsion_angle(pi, pj, pk, pl), zj)
    print_gradient(torsion_angle(pi, pj, pk, pl), xk)
    print_gradient(torsion_angle(pi, pj, pk, pl), yk)
    print_gradient(torsion_angle(pi, pj, pk, pl), zk)
    print_gradient(torsion_angle(pi, pj, pk, pl), xl)
    print_gradient(torsion_angle(pi, pj, pk, pl), yl)
    print_gradient(torsion_angle(pi, pj, pk, pl), zl)
    print("return gradient;")
    
#print(sympy.diff(k*(u-u0)*(u-u0)/2, u))
#print(sympy.diff(k*(1 + sympy.cos(n*u-u0)), u))
#print(sympy.diff(k*(xi/(u*u*u*u*u*u) + xj)/(u*u*u*u*u*u), u))
#print(sympy.diff(xi*xj/(k*u), u))
print(sympy.diff((1. + sympy.cos(u))*a + (1. - sympy.cos(u))*b + (1. + sympy.cos(u)*(4.*sympy.cos(u)*sympy.cos(u) - 3.))*c + 1./sympy.sqrt(x)*(sympy.cos(u) + sympy.sin(u))*d, u))
#print_bond_angle_gradient()
#print_torsion_angle_gradient()

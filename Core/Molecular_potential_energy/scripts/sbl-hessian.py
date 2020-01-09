 #!/usr/bin/python3
 
import sympy
from sympy import Symbol
import numpy as np
import re  #regular expressions 
import sys #misc system
import os
import factorize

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
LJ_eps = Symbol('LJ_eps')
LJ_a = Symbol('LJ_a')
LJ_r = Symbol('LJ_r')
eps0 = Symbol('eps0')
qi = Symbol('qi')
qj = Symbol('qj')
angle0 = Symbol('theta0')
phi0 = Symbol('phi0')
k_angle = Symbol('k_angle')
k_torsion = Symbol('k_torsion')
d_eq = Symbol('d_eq')
ub_k  = Symbol('ub_k')
ub_eq  = Symbol('ub_eq')
pn = Symbol('pn')
PI = Symbol('CGAL_PI')
C0 = Symbol('C0')
C1 = Symbol('C1')
C2 = Symbol('C2')
C3 = Symbol('C3')
C4 = Symbol('C4')
C5 = Symbol('C5')

#######################################################################################################################################################################
#helper functions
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


#######################################################################################################################################################################
#compute bond length and energy associated
def bond_length(p,q):
	return norm(vec(p,q))

def bond_length_energy(p,q):
	d = bond_length(p,q) - d_eq
	return k * d *d /2

def UB_bond_energy(p,q):
	d = bond_length(p,q) - ub_eq
	return ub_k * d *d /2


#######################################################################################################################################################################
#compute LJ energy
def LJ_energy(p,q):
	d2 = product(vec(p,q),vec(p,q))
	d6 = d2*d2*d2
	return LJ_eps * (LJ_r/d6 + LJ_a)/d6

#######################################################################################################################################################################
#compute electrostatic energy
def electrostatic_energy(p,q):
	d = bond_length(p,q)
	return qi*qj/(eps0*d)

#######################################################################################################################################################################
#Computes the bond angle between the two vectors defined by (q,q) and (q,r)
def bond_angle(p, q, r):
    u = vec(q, p)
    v = vec(q, r)
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

def bond_angle_energy(p,q,r):
	angle = bond_angle(p,q,r)
	return k_angle*(angle - angle0)*(angle-angle0)/2

#######################################################################################################################################################################
#Computes the torsion angle between the two planes defined by (p,q,r) and (q,r,s)
def torsion_angle(p, q, r, s):
    u = orth(vec(p, q), vec(q, r))
    v = orth(vec(q, r), vec(r, s))
    return sympy.acos(product(u, v)/(norm(u)*norm(v)))

def torsion_angle_energy1(p,q,r,s):
	phi = torsion_angle(p,q,r,s)
	cos = sympy.cos(pn * phi - phi0)
	return k_torsion * (1+cos)

#if phi > 0
def torsion_angle_energy2(p,q,r,s):
	phi = torsion_angle(p,q,r,s)
	#CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
	phi2 = (PI - phi)
	cos = sympy.cos(pn * phi2 - phi0)
	return k_torsion * (1+cos)

#if phi < 0
def torsion_angle_energy3(p,q,r,s):
	phi = -torsion_angle(p,q,r,s)
	#CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
	phi2 = - (PI - phi)
	cos = sympy.cos(pn * phi2 - phi0)
	return k_torsion * (1+cos)
    
def torsion_angle_fourier_energy(p,q,r,s):
    phi = -torsion_angle(p,q,r,s)
    phi2 = - (PI - phi)
    cos1 = sympy.cos(phi2)
    cos2 = sympy.cos(2*phi2)
    cos3 = sympy.cos(3*phi2)
    cos4 = sympy.cos(4*phi2)
    return a*(1 + cos1) + b*(1 - cos2) + c*(1 + cos3) + d*(1 - cos4)
    
def torsion_angle_RB_energy(p,q,r,s):
    phi = -torsion_angle(p,q,r,s)
    phi2 = - (PI - phi)
    cos1 = sympy.cos(phi2)
    cos2 = cos1*cos1
    cos3 = cos2*cos1
    cos4 = cos3*cos1
    cos5 = cos4*cos1
    return C0 + C1*cos1 + C2*cos2 + C3*cos3 + C4*cos4 + C5*cos5

def torsion_angle_linear_energy(p,q,r,s):
    phi = -torsion_angle(p,q,r,s)
    phi2 = - (PI - phi)
    cos1 = sympy.cos(phi2)
    cos2 = cos1*cos1
    sin1 = sympy.sin(phi2)
    return a*(1 + cos1) + b*(1 - cos1) + c*(1 + cos1*(4*cos2 - 3)) + d*(cos1 + sin1)/sympy.sqrt(2)

#######################################################################################################################################################################
#compute the hessian
    
def get_partial(fc, var1, var2):
    d1 = sympy.diff(fc, var1)
    d = sympy.diff(d1,var2)
    return d

###########################3
#print C++

def cpp_str(expr):
	if len(expr.args) == 0:
		return str(expr)
	else:
		if(str(expr.func) == "**"):
			a = cpp_str(expr.args[0])
			b = cpp_str(expr.args[1])
			return "std::pow("+a+","+b+")"
		if(str(expr.func) == "sqrt"):
			a = cpp_str(expr.args[0])
			return "std::sqrt("+a+")"
		#if(len(expr.args) > 2):
		#	print("more than two args, cannot handle that")
		#	print(expr.args)
		if(len(expr.args) >= 2):  #does not handle non operator stuff (like functions...)
			string = ""
			for i in range(len(expr.args)):
				aa = cpp_str(expr.args[i])
				if i < len(expr.args) - 1:
					string = string + "(" + aa + ")"+str(expr.func) 
				else:
					string = string + "(" + aa + ")"
			return string
		if(len(expr.args) == 1):
			a = cpp_str(expr.args[0])
			return str(expr.func) + "(" + a+")"
		print("failed")
		print(expr)
		print(expr.args)
		print(expr.func)

def print_exp(symbol,expr):
    exp = symbol.name + " = " + ("%s" % expr).replace("sqrt", "CGAL::sqrt").replace("3/2", "1.5") + ";\n"
    #print(exp)
    string = cpp_str(expr)
    print(symbol.name + " = " + sympy.printing.ccode(expr) + ';')
    #print(string)
    '''power_index = 0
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

    print(exp)'''
    

#Prints out the necessary C++ code for computing the bond angle gradient.
def print_bond_angle_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj,xk,yk,zk]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(bond_angle_energy(pi, pj, pk), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("void T_Molecular_potential_energy_bond_angle_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix<FT>& hessian)const{")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
	print("	typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
	print("	typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
	print("")
	print("	std::array<int,3> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r)};")
	print("")
	print("	auto k_angle = PotentialEnergyParameters::get_bond_angle_force_constant(S,angle).value();")
	print("	auto theta0 = PotentialEnergyParameters::get_equilibrium_bond_angle(S,angle).value();")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("	FT xk = S.get_x(C, r);")
	print("	FT yk = S.get_y(C, r);")
	print("	FT zk = S.get_z(C, r);")
	print("")
	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("	auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(3):
		for j in range(3): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("	hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*9 + 3*j+l]) + ";")	     
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout


#Prints out the necessary C++ code for computing the torsion angle gradient.
def print_torsion_angle_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj,xk,yk,zk,xl,yl,zl]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(torsion_angle_energy1(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	H_=[]
	for s1 in l:
		for s2 in l:
			H_.append(get_partial(torsion_angle_energy2(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2_,exprlist_,symbollist_] = factorize.factorizeMultipleExpression(H_,2)
	
	H__=[]
	for s1 in l:
		for s2 in l:
			H__.append(get_partial(torsion_angle_energy2(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2__,exprlist__,symbollist__] = factorize.factorizeMultipleExpression(H__,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("void T_Molecular_potential_energy_torsion_angle_hessian_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix<FT>& hessian)const{")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
	print("	typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
	print("	typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
	print("	typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);")
	print("")
	print("	std::array<int,4> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r),S.get_model_position(s)};")
	print("")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("	FT xk = S.get_x(C, r);")
	print("	FT yk = S.get_y(C, r);")
	print("	FT zk = S.get_z(C, r);")
	print("	FT xl = S.get_x(C, s);")
	print("	FT yl = S.get_y(C, s);")
	print("	FT zl = S.get_z(C, s);")
	print("")
	
	
	print("	FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);")
	print("	//By convention :")
	print("	//-- if cis configuration, the angle should be close to 0")
	print("	//-- if trans configuration, the angle should be close to PI")
	print("	typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);")
	
	
	
	print("")
	print("")
	print("	for(unsigned i = 0; i < PotentialEnergyParameters::get_torsion_angle_number_of_periods(S,angle);i++){")
	
	
	print("     auto params = PotentialEnergyParameters::get_torsion_angle_parameters(S,angle,i);")
	print("	FT pn = std::get<0>(params);")
	print("	auto phi0 = std::get<1>(params).value();")
	print("	auto k_torsion = std::get<2>(params).value();")
	
	print("	if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI)){")
	print("")
	
	print("		if(phi>0){")
	for i in range(len(exprlist_)):
		index = len(exprlist_) - i - 1
		print("			auto " + symbollist_[index].name + " = " + sympy.printing.ccode(exprlist_[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("			hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H_[(3*i+k)*12 + 3*j+l]) + ";")
	print("		}")
	
	print("		else{")
	for i in range(len(exprlist__)):
		index = len(exprlist__) - i - 1
		print("			auto " + symbollist__[index].name + " = " + sympy.printing.ccode(exprlist__[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("			hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H__[(3*i+k)*12 + 3*j+l]) + ";")
	print("		}")
	
	print("	}")
	
	
	
	print("	else{")
	print("")
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("		auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("		hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*12 + 3*j+l]) + ";")	     
	print("	}")
	print("}")
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

#Prints out the necessary C++ code for computing the torsion angle gradient.
def print_torsion_angle_fourier_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj,xk,yk,zk,xl,yl,zl]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(torsion_angle_fourier_energy(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
		
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("template <class Matrix>")
	print("void T_Molecular_potential_energy_torsion_angle_hessian_Fourier<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix& hessian)const{")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
	print("	typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
	print("	typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
	print("	typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);")
	print("")
	print("")
	print(" FT a = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 0);")
	print(" FT b = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 1);")
	print(" FT c = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 2);")
	print(" FT d = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 3);")
	print("")
	print("")
	print("	std::array<int,4> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r),S.get_model_position(s)};")
	print("")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("	FT xk = S.get_x(C, r);")
	print("	FT yk = S.get_y(C, r);")
	print("	FT zk = S.get_z(C, r);")
	print("	FT xl = S.get_x(C, s);")
	print("	FT yl = S.get_y(C, s);")
	print("	FT zl = S.get_z(C, s);")
	print("")
	
	
	print("	FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);")
	print("	//By convention :")
	print("	//-- if cis configuration, the angle should be close to 0")
	print("	//-- if trans configuration, the angle should be close to PI")
	print("	typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);")
	
	
	
	print("")
	print("")	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("			auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("			hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*12 + 3*j+l]) + ";")
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

#Prints out the necessary C++ code for computing the torsion angle gradient.
def print_torsion_angle_linear_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj,xk,yk,zk,xl,yl,zl]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(torsion_angle_linear_energy(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
		
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'w')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("template <class Matrix>")
	print("void T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix& hessian)const{")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
	print("	typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
	print("	typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
	print("	typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);")
	print("")
	print("")
	print(" FT a = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 0);")
	print(" FT b = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 1);")
	print(" FT c = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 2);")
	print(" FT d = PotentialEnergyParameters::get_dihedral_coefficient(S, p, 3);")
	print("")
	print("")
	print("	std::array<int,4> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r),S.get_model_position(s)};")
	print("")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("	FT xk = S.get_x(C, r);")
	print("	FT yk = S.get_y(C, r);")
	print("	FT zk = S.get_z(C, r);")
	print("	FT xl = S.get_x(C, s);")
	print("	FT yl = S.get_y(C, s);")
	print("	FT zl = S.get_z(C, s);")
	print("")
	
	
	print("	FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);")
	print("	//By convention :")
	print("	//-- if cis configuration, the angle should be close to 0")
	print("	//-- if trans configuration, the angle should be close to PI")
	print("	typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);")
	
	
	
	print("")
	print("")	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("			auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("			hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*12 + 3*j+l]) + ";")
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

#Prints out the necessary C++ code for computing the torsion angle gradient.
def print_torsion_angle_Ryckaert_Bellemans_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj,xk,yk,zk,xl,yl,zl]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(torsion_angle_RB_energy(pi, pj, pk,pl), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
		
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'w')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("template <class Matrix>")
	print("void T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix& hessian)const{")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);")
	print("	typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);")
	print("	typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);")
	print("	typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);")
	print("")
	print("auto u = PotentialEnergyParameters::Unit_system_traits::kilojoules/PotentialEnergyParameters::Unit_system_traits::moles;")
	print(" FT C0 = 9.28*u;")
	print(" FT C1 = 12.16*u;")
	print(" FT C2 = -13.12*u;")
	print(" FT C3 = -3.06*u;")
	print(" FT C4 = 26.24*u;")
	print(" FT C5 = -31.5*u;")
	print("")
	print("")
	print("	std::array<int,4> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r),S.get_model_position(s)};")
	print("")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("	FT xk = S.get_x(C, r);")
	print("	FT yk = S.get_y(C, r);")
	print("	FT zk = S.get_z(C, r);")
	print("	FT xl = S.get_x(C, s);")
	print("	FT yl = S.get_y(C, s);")
	print("	FT zl = S.get_z(C, s);")
	print("")
	
	
	print("	FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);")
	print("	//By convention :")
	print("	//-- if cis configuration, the angle should be close to 0")
	print("	//-- if trans configuration, the angle should be close to PI")
	print("	typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);")
	
	
	
	print("")
	print("")	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("			auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(4):
		for j in range(4): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("			hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*12 + 3*j+l]) + ";")
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

#Prints out the necessary C++ code for computing the bond length hessian
def print_bond_length_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(bond_length_energy(pi, pj), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("void T_Molecular_potential_energy_bond_length_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, Matrix<FT>& hessian)const")
	print("")
	print("	std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep> p = S.get_particles(bond);")
	print("	std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};")
	print("")
	print("	auto k = PotentialEnergyParameters::get_bond_length_force_constant(S, bond).value();")
	print("	auto d_eq = PotentialEnergyParameters::get_equilibrium_bond_length(S, bond).value();")
	print("")
	print("	FT xi = S.get_x(C, p.first);")
	print("	FT yi = S.get_y(C, p.first);")
	print("	FT zi = S.get_z(C, p.first);")
	print("	FT xj = S.get_x(C, p.second);")
	print("	FT yj = S.get_y(C, p.second);")
	print("	FT zj = S.get_z(C, p.second);")
	print("")
	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("	auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(2):
		for j in range(2): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("	hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*6 + 3*j+l]) + ";")	     
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

#Prints out the necessary C++ code for computing the bond length hessian
def print_bond_angle_UB_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(UB_bond_energy(pi, pj), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("template <class Matrix>")
	print("void  T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix& hessian)const")
	print("")
	print("	typename CovalentStructure::Particle_rep p = S.get_particle(angle, 0);")
	print("	typename CovalentStructure::Particle_rep a = S.get_particle(angle, 2);")
	print("	std::array<int,2> indexes = {S.get_model_position(p),S.get_model_position(q)};")
	print("")
	print("	auto ub_k = PotentialEnergyParameters::get_Urey_Bradley_force_constant(S, angle);")
	print("	auto ub_eq = PotentialEnergyParameters::get_equilibrium_Urey_Bradley(S, angle);")
	print("")
	print("	FT xi = S.get_x(C, p);")
	print("	FT yi = S.get_y(C, p);")
	print("	FT zi = S.get_z(C, p);")
	print("	FT xj = S.get_x(C, q);")
	print("	FT yj = S.get_y(C, q);")
	print("	FT zj = S.get_z(C, q);")
	print("")
	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("	auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(2):
		for j in range(2): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("	hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*6 + 3*j+l]) + ";")	     
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout



#Prints out the necessary C++ code for computing the bond length hessian
def print_LJ_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(LJ_energy(pi, pj), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("void T_Molecular_potential_energy_Lennard_Jones_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const{")
	print("")
	print("	std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};")
	print("")
	print("	auto LJ_eps = PotentialEnergyParameters::get_Lennard_Jones_epsilon_constant(S, p.first, p.second).value();")
	print("	auto LJ_r = PotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(S, p.first, p.second).value();")
	print("	auto LJ_a = PotentialEnergyParameters::get_Lennard_Jones_attractive_constant(S, p.first, p.second).value();")
	print("")
	print("	FT xi = S.get_x(C, p.first);")
	print("	FT yi = S.get_y(C, p.first);")
	print("	FT zi = S.get_z(C, p.first);")
	print("	FT xj = S.get_x(C, p.second);")
	print("	FT yj = S.get_y(C, p.second);")
	print("	FT zj = S.get_z(C, p.second);")
	print("")
	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("	auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(2):
		for j in range(2): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("	hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*6 + 3*j+l]) + ";")	     
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout	


#Prints out the necessary C++ code for computing the bond length hessian
def print_electrostatic_energy_hessian():
	#first compute hessian
	l = [xi,yi,zi,xj,yj,zj]
	H=[]
	for s1 in l:
		for s2 in l:
			H.append(get_partial(electrostatic_energy(pi, pj), s1,s2))
		
	#then factorize
	[H2,exprlist,symbollist] = factorize.factorizeMultipleExpression(H,2)
	
	#redirect print to file
	orig_stdout = sys.stdout
	f = open('energy_hessian.hpp', 'a')
	sys.stdout = f
	
	#finally, print C++ code
	print("")
	print("")
	print("template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>")
	print("void T_Molecular_potential_energy_electrostatic_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const{")
	print("")
	print("	std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};")
	print("")
	print("	auto eps0  = PotentialEnergyParameters::get_dielectric_constant(S, p.first, p.second).value();")
	print("	if(eps0 == 0) return;")
	print("")
	print("	auto qi  = PotentialEnergyParameters::get_electrostatic_charge(S, p.first).value();")
	print("	auto qj  = PotentialEnergyParameters::get_electrostatic_charge(S, p.second).value();")
	print("	FT xi = S.get_x(C, p.first);")
	print("	FT yi = S.get_y(C, p.first);")
	print("	FT zi = S.get_z(C, p.first);")
	print("	FT xj = S.get_x(C, p.second);")
	print("	FT yj = S.get_y(C, p.second);")
	print("	FT zj = S.get_z(C, p.second);")
	print("")
	
	
	for i in range(len(exprlist)):
		index = len(exprlist) - i - 1
		print("	auto " + symbollist[index].name + " = " + sympy.printing.ccode(exprlist[index]) + ';')
		
	print("")
	print("")
	for i in range(2):
		for j in range(2): 
			for k in range(3):
				for l in range(3):
					indexi = "3*indexes["+str(i)+"]+"+str(k)
					indexj = "3*indexes["+str(j)+"]+"+str(l)
					print("	hessian.at("+indexi+","+indexj+") += " + sympy.printing.ccode(H[(3*i+k)*6 + 3*j+l]) + ";")	     
	print("}")
	
	#redirect print to consol
	sys.stdout = orig_stdout

def get_bond_angle_hessian():
    l = [xi,yi,zi,xj,yj,zj,xk,yk,zk]
    H=[]
    for s1 in l:
        for s2 in l:
            H.append(get_partial(bond_angle(pi, pj, pk), s1,s2))
    return H

#first clear file
#open('energy_hessian.hpp', 'w').close()

#then compute hessian
#print_electrostatic_energy_hessian()
#print_LJ_energy_hessian()
#print_bond_length_energy_hessian()
#print_bond_angle_energy_hessian()
#print_torsion_angle_energy_hessian()
#print_bond_angle_UB_energy_hessian()
#print_torsion_angle_fourier_energy_hessian()
#print_torsion_angle_Ryckaert_Bellemans_energy_hessian()
print_torsion_angle_linear_energy_hessian()

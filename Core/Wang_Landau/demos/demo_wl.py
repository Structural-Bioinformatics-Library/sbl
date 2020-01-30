import WLPython
import numpy as np

print('starting WL demo')

print(dir(WLPython))


def E(x):
	e = 0
	for xi in x:
		e = e + xi*xi
	return e

def gradE(x):
	g = np.copy(x)
	for i in range(len(x)):
		g[i] = 2*x[i]
	return g

def boundary(x):
	return E(x) < 1

def initial_conformation():
	return np.array([0.1,0])

wl_params = WLPython.WL_Params()
ds_params = WLPython.DS_Params()
ms_params = WLPython.Combined_MS_Params()
ms_controller_params = WLPython.Combined_MS_Controller_Params()

physical_system_params = WLPython.Physical_System_Params()
physical_system_params.energy_func = E
physical_system_params.grad_func = gradE
physical_system_params.boundary_func = boundary
physical_system_params.dimension = 2
physical_system_params.initial_conformation_func = initial_conformation

WLPython.run_WL(10000,wl_params,ds_params,physical_system_params,ms_params,ms_controller_params)

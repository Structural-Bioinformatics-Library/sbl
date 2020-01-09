import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import axes3d
def Rendering3d(fin):
	fig = plt.figure()
	ax = fig.add_subplot(111, projection='3d')
	xyz=np.loadtxt(fin)

	x=xyz[:,0]
	y=xyz[:,1]
	z=xyz[:,2]
	ax.scatter(x,y,z,c="r")
	plt.show()

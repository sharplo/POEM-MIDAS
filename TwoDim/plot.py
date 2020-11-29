import numpy as np
import matplotlib.pyplot as plt

def Plot_Field(fileName, halo):
	with open(fileName, "r") as f:
		title = f.readline().rstrip("\n")
		axisLabel = f.readline().split()
		[nx, ny] = f.readline().split()[0:2]
		field = np.loadtxt(f)

	plt.pcolormesh(field[halo : int(nx) - halo, halo : int(ny) - halo])
	plt.colorbar()
	plt.title(title)
	plt.xlabel(axisLabel[0])
	plt.ylabel(axisLabel[1])
	plt.savefig("./figures/" + fileName[0:-4] + ".png")
	plt.close()

def Plot_Line(fileName):
	with open(fileName, "r") as f:
		title = f.readline().rstrip("\n")
		axisLabel = f.readline().split()
		lineLabel = f.readline().split()
		xy = np.loadtxt(f, usecols = np.arange(0, len(lineLabel) ))
	
	for i in range(1,len(lineLabel)):
		plt.plot(xy[:,0], xy[:,i], ".-")

	plt.title(title)
	plt.xlabel(axisLabel[0])
	plt.ylabel(axisLabel[1])
	plt.legend(lineLabel[1:])
	plt.ticklabel_format(axis="y", style="sci")

	plt.savefig("./figures/" + fileName[0:-4] + ".png")
	plt.close()

def Plot_LineSlope(fileName):
	with open(fileName, "r") as f:
		title = f.readline().rstrip("\n")
		axisLabel = f.readline().split()
		lineLabel = f.readline().split()
		xy = np.loadtxt(f, usecols = np.arange(0, len(lineLabel) ))
	
	xySlope = np.ndarray([np.size(xy,0)-1, np.size(xy,1)])
	xySlope[:,0] = xy[0:-1,0]	
	
	n = np.size(xySlope, 0)

	for i in range(1,len(lineLabel)):
		xySlope[:,i] = np.diff(xy[:,i])/np.diff(xy[:,0])
		plt.plot(xySlope[0:n,0], xySlope[0:n,i], ".-")
	
	plt.title(title)
	plt.xlabel(axisLabel[0])
	plt.ylabel(r"$\Delta$" + axisLabel[1] + r"/$\Delta$" + axisLabel[0])
	plt.legend(lineLabel[1:])
	plt.ticklabel_format(axis="y", style="sci")
	
	plt.savefig("./figures/" + fileName[0:-4] + "_slope.png")
	plt.close()

	with open(fileName[0:-4] + "_slope.dat", "w") as f2:
		f2.write(np.array2string(xySlope))
		f2.write("\n")

# normal
Plot_Field("exSol-01-1.dat", 0)
Plot_Field("appSol-01-1.dat", 2)
Plot_Line("discErr.dat")

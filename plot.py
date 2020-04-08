import matplotlib.pyplot as plt
import numpy as np

def Plot_Line(fileName):
	with open(fileName, "r") as f:
		axisLabel = f.readline().split()
		lineLabel = f.readline().split()
		xy = np.loadtxt(f, usecols = np.arange(0, len(lineLabel) ))
	
	for i in range(1,len(lineLabel)):
		plt.plot(xy[:,0], xy[:,i], ".-")

	plt.xlabel(axisLabel[0])
	plt.ylabel(axisLabel[1])
	plt.legend(lineLabel[1:])
	plt.ticklabel_format(axis="y", style="sci")

	plt.savefig("./figures/" + fileName[0:-4] + ".png")
	plt.close()

def Plot_LineSlope(fileName):
	with open(fileName, "r") as f1:
		axisLabel = f1.readline().split()
		lineLabel = f1.readline().split()
		xy = np.loadtxt(f1, usecols = np.arange(0, len(lineLabel) ))
	
	xySlope = np.ndarray([np.size(xy,0)-1, np.size(xy,1)])
	xySlope[:,0] = xy[0:-1,0]	
	
	n = np.size(xySlope, 0)

	for i in range(1,len(lineLabel)):
		xySlope[:,i] = np.diff(xy[:,i])/np.diff(xy[:,0])
		plt.plot(xySlope[0:n,0], xySlope[0:n,i], ".-")
	
	plt.xlabel(axisLabel[0])
	plt.ylabel(r"$\Delta$" + axisLabel[1] + r"/$\Delta$" + axisLabel[0])
	plt.legend(lineLabel[1:])
	plt.ticklabel_format(axis="y", style="sci", scilimits=(0,0))
	
	plt.savefig("./figures/" + fileName[0:-4] + "_slope.png")
	plt.close()

	with open(fileName[0:-4] + "_slope.dat", "w") as f2:
		f2.write(np.array2string(xySlope))

def Plot_Compare(fileName_1, fileName_2, figName):
	with open(fileName_1, "r") as f1:
		axisLabel_1 = f1.readline().split()
		lineLabel_1 = f1.readline().split()
		xy_1 = np.loadtxt(f1, usecols = np.arange(0, len(lineLabel_1) ))
	
	with open(fileName_2, "r") as f2:
		axisLabel_2 = f2.readline().split()
		lineLabel_2 = f2.readline().split()
		xy_2 = np.loadtxt(f2, usecols = np.arange(0, len(lineLabel_2) ))
	
	lineLabel = []
	for i in range(1,len(lineLabel_1)):
		plt.plot(xy_1[:,0], xy_1[:,i], ".-")
		plt.plot(xy_2[:,0], xy_2[:,i], ".-")
		lineLabel.append(lineLabel_1[i])
		lineLabel.append(lineLabel_2[i])

	plt.xlabel(axisLabel_1[0])
	plt.ylabel(axisLabel_1[1])
	plt.legend(lineLabel[0:])
	plt.ticklabel_format(axis="y", style="sci", scilimits=(0,0))
	plt.savefig("./figures/" + figName + ".png")
	plt.close()

def Plot_Diff(fileName_1, fileName_2, figName):
	with open(fileName_1, "r") as f1:
		axisLabel_1 = f1.readline().split()
		lineLabel_1 = f1.readline().split()
		xy_1 = np.loadtxt(f1, usecols = np.arange(0, len(lineLabel_1) ))
	
	with open(fileName_2, "r") as f2:
		axisLabel_2 = f2.readline().split()
		lineLabel_2 = f2.readline().split()
		xy_2 = np.loadtxt(f2, usecols = np.arange(0, len(lineLabel_2) ))

		for i in range(1,len(lineLabel_1)):
			plt.plot(xy_1[:,0], xy_1[:,i] - xy_2[:,i], ".-")

	plt.xlabel(axisLabel_1[0])
	plt.ylabel("difference")
	plt.legend([lineLabel_1[1] + "-" + lineLabel_2[1]])
	plt.ticklabel_format(axis="y", style="sci", scilimits=(0,0))

	plt.savefig("./figures/" + figName + ".png")
	plt.close()
"""
# For any study
Plot_Line("phi_T.dat")
Plot_Line("XErr.dat")
Plot_LineSlope("XErr.dat")
Plot_Line("XLoc.dat")
#Plot_Compare("exSol-10.dat", "appSol-10.dat", "phi")

# For richex
Plot_Line("p_es-10.dat")
Plot_Compare("p_es-10.dat", "order-pgf-10.txt", "p_es")
Plot_Compare("exSol-10.dat", "richSol-10.dat", "phi")

# For coef_2
Plot_Line("cNorm.dat")
Plot_LineSlope("cNorm.dat")
Plot_Compare("c1-10.dat", "c2-10.dat", "c1c2-10")
Plot_Compare("c1-03.dat", "c2-03.dat", "c1c2-03")
Plot_Compare("exSol-10.dat", "coefSol-10.dat", "phi")

# For comparing richex and coef_2
Plot_Line("esErr.dat")
Plot_LineSlope("esErr.dat")
#Plot_Compare("esErr.dat", "XErr.dat", "coef-rich")
"""
# For coef_5
Plot_Compare("c01-03.dat", "c10-03.dat", "c01c10-03")
Plot_Compare("c01-03.dat", "c11-03.dat", "c01c11-03")
Plot_Compare("c02-03.dat", "c20-03.dat", "c02c20-03")
Plot_Compare("exSol-03.dat", "coef5Sol-03.dat", "phi")

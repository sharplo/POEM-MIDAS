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

def Compare_Field(fileName1, halo1, fileName2, halo2, figName):
	with open(fileName1, "r") as f1:
		title1 = f1.readline().rstrip("\n")
		axisLabel1 = f1.readline().split()
		[nx1, ny1] = f1.readline().split()[0:2]
		field1 = np.loadtxt(f1)

	with open(fileName2, "r") as f2:
		title2 = f2.readline().rstrip("\n")
		axisLabel2 = f2.readline().split()
		if axisLabel1 != axisLabel2:
			exit("Error: axisLabel's are not equal !")
		[nx2, ny2] = f2.readline().split()[0:2]
		field2 = np.loadtxt(f2)

	field_dif = field1[halo1 : int(nx1) - halo1, halo1 : int(ny1) - halo1] \
			      - field2[halo2 : int(nx2) - halo2, halo2 : int(ny2) - halo2]

	plt.pcolormesh(field_dif)
	plt.colorbar()
	plt.xlabel(axisLabel1[0])
	plt.ylabel(axisLabel1[1])

	plt.savefig("./figures/" + figName + ".png")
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

	np.savetxt(fileName[0:-4] + "_slope.dat", xySlope, fmt="%21.14E", \
			comments="", header=" ".join(lineLabel))

def Compare_Line(prefix, files, suffix, figName):

	colors = ['tab:blue', 'tab:orange']
	markers = ["o", "s", "^", "D"]
	count = 0

	for fileName in files:
		with open(prefix + fileName + suffix, "r") as f:
			title = f.readline().rstrip("\n")
			axis = f.readline().split()
			line = f.readline().split()
			for i in range(len(line)):
				line[i] += "-" + fileName
			if count > 0:
				if axisLabel != axis:
					exit("Error: axisLabel's are not equal !")
				lineLabel.extend(line[1:])
			else:
				axisLabel = axis
				lineLabel = line
			xy = np.loadtxt(f, usecols = np.arange(0, len(line) ))

		for i in range(1,len(line)):
			plt.plot(xy[:,0], xy[:,i], \
					linewidth=0.5, color=colors[i-1], marker=markers[count], fillstyle='none')

		count += 1

	plt.xlabel(axisLabel[0])
	plt.ylabel(axisLabel[1])
	plt.legend(lineLabel[1:], \
			bbox_to_anchor=(0,1,1,0), loc="lower left", mode="expand", ncol=len(files))
	plt.ticklabel_format(axis="y", style="sci")
	plt.savefig("./figures/" + figName + ".png")
	plt.close()

# normal
Plot_Field("exSol-03-1.dat", 0)
Plot_Field("appSol-03-1.dat", 0)
#Compare_Field("appSol-03-1.dat", 0, "exSol-03-1.dat", 0, "app-ex-03-1")
Plot_Line("app_ex_DE.dat")
Plot_LineSlope("app_ex_DE.dat")
Plot_Line("app_ex_Loc.dat")

# coeffs, coefin
Plot_Line("es_ex_DE.dat")
Plot_LineSlope("es_ex_DE.dat")
Plot_Line("app_es_DE.dat")
Plot_LineSlope("app_es_DE.dat")
Plot_Line("cNorm.dat")
Plot_LineSlope("cNorm.dat")

# analysis
prefix = "./results/coefin/cNorm-2D-RK2U2-"
files = ["c0.5", "c0.67", "c0.75", "c0.8"]
Compare_Line(prefix, files, ".dat", "compare_ratios")


"""
Ceilo tools module
*********************************

.. toctree::
	:maxdepth: 2

	minutes
   
This is the main toolbox designed to aid main processsing by reading and writing to files and processing data.

"""

import numpy as np
import math
import os
from wavelets import *
import datetime
from ipf import fit_ipf_profile
###########################################################################################################
def histogram(x,N):
	ntot=len(x)
	xmax=np.max(x)
	xmin=np.min(x)
	dx=float(xmax-xmin)/N
	bins=np.arange(N)*dx+xmin
	hist=[]
	for unbin in bins:
		index=np.where(np.logical_and(x >= unbin , x < unbin+dx))[0]
		hist.append(float(len(index))/ntot)
	return bins,np.array(hist)
###########################################################################################################
def frange(start,stop,step):
	vec=np.zeros((stop-start)/step)
	num=start
	for i,t in enumerate(vec):
		vec[i]=num
		num=num+step
	return vec
###########################################################################################################
def roundt(minutos,segundos):
	dif=minutos-10
	count=0
	minutseg=minutos+(float(segundos)/60.0)
	while dif > 0:
		dif=dif-10
		count=count+1
	if minutseg >=9 + (count*10):
		minutos=(count+1)*10
	else:
		minutos=count*10
	return minutos
###########################################################################################################
def writemlh(outputfile,horas,mlhs,station):
	r"""

	Write of mixed-layer file to txt file, using standard heading. For instance:

	**Parameters**

	**outputfile**: `string`
	    Output filename. Usually a 'txt'.
	**horas** : `numpy.narray-float`
	    Time vector as hourly decimals. 0., 0.166, ..., 23.83.
	**mlhs** : `numpy.narray-float`
	    Mixed-layer heights vector.
	**station*: `string`
		Station string

	:rtype: None

	*See Also*

	:ref:`secondary`.

	"""
	fout=open(outputfile,'w')
	fout.write("Ceilometer Vaisala CL31. 10 min averages in "+station+"\n")
	fout.write("MLH from Gradient method. Espectroscopia y Percepcion Remota, CCA-UNAM\n")
	fout.write("Version: 201801  "  )
	fout.write("http://www.atmosfera.unam.mx/espectroscopia/ceilo/\n")
	fout.write("Decimal.hour  MLH(m)\n")
	for i,unamlh in enumerate(mlhs):
		timeh=horas[i]
		fout.write("%.3f         %i \n" % (timeh,unamlh))
	fout.close()
###########################################################################################################
def writematrix(outputfile, matrix,zeta,hour_vec,station,date,runv):
	r"""

	Write of backscattering matrix to txt file, using standard heading. For instance:

	**Parameters**

	**outputfile**: `string`
	    Output filename. Usually a 'txt'.
	**matrix**: `numpy.nadarray`
	    Backscattering matrix mxn where m is the length of time vector, or number of decimal hours in the particular day and n is the length of height vector, usually 500 (10-5000 m every 10 m).
	**hour_vec** : `numpy.narray-float`
	    Time vector as hourly decimals. 0., 0.166, ..., 23.83.
	**date** : `string`
	    Date of measurement (typically %Y%m%d)
	**station*: `string`
		Station string

	:rtype: None

	*See Also*

	:ref:`writemlh`

	"""
	fout=open(outputfile,'w')
	fout.write("Datos de retrodispersion en "+ station + date+"\n" )
	fout.write("Ceilometro Vaisela CL31 \n")
	fout.write("Version del codigo: 201605\n"  )
	fout.write("http://www.atmosfera.unam.mx/espectroscopia/ceilo/\n")
	fout.write("Contacto: Espectroscopia y Percepcion Remota, CCA-UNAM\n")
	fout.write("Corrida de nombre "+str(runv)+'\n' )
	zstring="niveles:"
	for zval in zeta:
		zstring=zstring+" %i" % (zval)
	tstring ="horas: "
	for tval in hour_vec:
		tstring=tstring+" %.3f" % (tval)
	fout.write(zstring + "\n")
	fout.write(tstring +"\n")
	for i,vec in enumerate(matrix):
		for j,val in enumerate(vec):

			fout.write(str(val)+" ")
		fout.write("\n")
	fout.close()


#Funcion para calcular promedios horarios para un dia, o para un archivo.
#MLHAVERAGE.
def onedayavg(filename,horas):
	data= np.genfromtxt(filename,skip_header=4)
	time = data[:,0]
	mlh = data[:,1]
	indices=[]
	#Definicion de tiempo minimo, leido del archivo.
	tmin=math.floor(min(time))
	tmax=tmin+1
	#Definicion de tiempo maximo en el archivo.
	maximo=max(time)
	promedios=[]
	files= filename.split('/')[-1]
	promedios.append(files[0:8])
	for i,h in enumerate(horas):
		if tmin>horas[i]:
			promedios.append('')

	for i,tt in enumerate(time):

		if tt>=tmin and tt <tmax:
			indices.append(mlh[i])
			if tt == maximo and len(indices) !=0:
				avg=sum(indices)/len(indices)
				promedios.append(avg)

		else :
			if len(indices) !=0:
				avg=sum(indices)/len(indices)
			else:
				avg=' '
			promedios.append(avg)
			indices = []
			tmin= tmin+1
			tmax= tmax+1
			indices.append(mlh[i])



	return promedios
def readmlh(filename):
    r"""

    Write of backscattering matrix to txt file, using standard heading. For instance:

    **Parameters**

    **filename**:`string`
        Input filename. Usually a 'txt'.

    :rtype:time-array, mlh-array:  time and MLH vector.

    *See Also*

    :meth:`writemlh` , :meth:`readmatrixfile`

    """
    profil=np.genfromtxt(filename,skip_header=4)
    return profil[:,0],profil[:,1]
###########################################################################################################
def readmatrixfile(filename):
    r"""

    Write of backscattering matrix to txt file, using standard heading. For instance:

    **Parameters**

    **filename**: `string`
        Input filename. Usually a 'txt'.

    :rtype: z,tarr,allprf height and time vector and backscattering matrix.

    *See Also*

    :meth:`writemlh`

    """
    m=6
    y=8
    f = open(filename, 'r')
    for i in range(m):
        f.readline()

    z=np.array(f.readline().split()[1:],dtype=float)
    tarr=np.array(f.readline().split()[1:],dtype=float)
    allprf=np.genfromtxt(filename,skip_header=y)
    #	print tarr
    #	print allprf.shape
    return [z,tarr,allprf]
###########################################################################################################
def insertmatrix(filename,t):
	data= np.genfromtxt(filename,skip_header=4)
	time = data[:,0]
	mlh = data[:,1]
	height=0
	for i,tt in enumerate(time):
		if tt==t:

			height=mlh[i]
			break

	return height
###########################################################################################################
def runningMeanFast(x, N):
	r"""

	Running mean of array x over a window of size N.

	**Parameters**

	**x**: `np.array`
	    Numpy array, usually 1D, to average over a moving or running mean.
	**N**: `numpy.nadarray`
	    Size of moving average window.

	:rtype: `np.array` averaged with running mean.

    .. note::
        This script makes use of numpy.convolve.

	"""
	ravg=np.convolve(x, np.ones((N,))/N,mode='valid')[(N-1):]
	size=len(ravg)
	dif=len(x)-len(ravg)
	apendix=np.zeros(dif)
	counter=0
	for i,j in enumerate(apendix):
		if i == 0:
			apendix[i]=x[i]
		elif i == 1:
			apendix[i]=np.sum(x[i-counter:i+1])/2.0
		else:
			apendix[i]=np.sum(x[i-counter:i+1])/float(i+1)
		counter+=1
		#apendix[i]=np.sum(x[i-2:i+1])/3.0
	ravg=np.insert(ravg,0,apendix)
	#print len(ravg),len(x)
	#print ravg
	return ravg
#USOS EN CEILOV
def writenumofprof(outputfile,numofprof,t, estacion,date):
	r"""

	Write number of backscattering profiles used for every 10-min averaged window.

	**Parameters**

	**outputfile**: `string`
	    Output filename. Usually a 'txt'.
	**numofprof**: `int`
	    Number of profiles used for average
	**t** : `numpy.narray-float`
	    Time vector as hourly decimals. 0., 0.166, ..., 23.83.
	**date** : `string`
	    Date of measurement (typically %Y%m%d)
	**estacion*: `string`
		Station string

	:rtype: None

	*See Also*

    :meth:`writematrix`

	"""
	fout=open(outputfile,'w')
	fout.write("Datos de perfiles promediados "+ estacion + date[1:-6]+"\n" )
	fout.write("Ceilometro Vaisala CL31 \n")
	fout.write("Version del codigo: 2016 05 \n"  )
	fout.write("http://www.atmosfera.unam.mx/espectroscopia/ceilo/\n")
	fout.write("Contacto: Espectroscopia y Percepcion Remota, CCA-UNAM\n")
	tstring ="horas: "
	for tval in t:
		tstring=tstring+" %.3f" % (tval)
	fout.write(tstring +"\n")
	for i,prof in enumerate(numofprof):
		timeh=t[i]
		fout.write("%.3f         %i \n" % (timeh,prof))
	fout.close()
###########################################################################################################
def writeavgmatrix(outputfile,tvec,estacion,matrix,runv,averages):
	fout=open(outputfile,'w')
	fout.write('Matriz de datos diarios a promediar' +'\n')
	fout.write('Ceilometro Vaisala CL31 '+estacion+'\n')
	fout.write('Corrida correspondiente a '+str(runv)+'\n')
	tstring='Tiempo (horas):'
	avg=''
	for h,t in enumerate(tvec):
		tstring=tstring+" %.3f" % (t)
		avg=avg+str(averages[h])+' '
	fout.write(tstring + "\n")
	flistsize=matrix.shape
	tvec=flistsize[0]
	fvec=flistsize[1]
	for i in range(fvec):
		for j in range(tvec):
			point=matrix[j,i]
			fout.write(str(point)+' ')
		fout.write('\n')
	fout.write(avg+'\n')
	fout.close()
###########################################################################################################
#Usados en Avgmlh REDONDEANDO.
def insrtmatrxrnd(filename,t,trthval):
	data= np.genfromtxt(filename,skip_header=4)
	time = data[:,0]
	mlh = data[:,1]
	height=0
	for i,tt in enumerate(time):
		if tt > 23.3:
			base=2.0/6.0
		else:
			base=1.0/6.0
		if myround(tt,base)==t:
			if trthval is not False and int(mlh[i])<=60:
				height=0
			else:
				height=mlh[i]
			break
	return height
###########################################################################################################
def addtovecnd(filename, tvec):
    data = np.genfromtxt(filename, skip_header=4)
    time = data[:, 0]
    mlh = data[:, 1]
    for i, tt in enumerate(time):
        if tt > 23.3:
            base = 2.0 / 6.0
        else:
            base = 1.0 / 6.0
        if myround(tt, base) not in tvec:
            tvec.append(myround(tt, base))
    return tvec
###########################################################################################################
def myround(x, base):
    return base * round(float(x) / base)
def ipmthd(vec,lowlm,z):
	ipm=np.diff(vec)
	newmlh=np.argmin(ipm)
	mlh=z[newmlh+lowlm]
	return mlh
def algmlh(
    allprf, method, mlh, i, z, tarr, t, uplim, *, lowlim=10
):
    """
    Estimate MLH for time index i.

    allprf : array, shape (range, time)
    z : strictly increasing range-gate heights in metres
    lowlim : first included range-gate index (zero-based)
    uplim : last included range-gate index (zero-based)

    Supported methods: Gradient, WT, C2, IPF.
    """
    z = np.asarray(z, dtype=float)
    allprf = np.asarray(allprf)

    if z.ndim != 1 or not np.all(np.isfinite(z)):
        raise ValueError("z must be a finite, one-dimensional array")

    if not np.all(np.diff(z) > 0):
        raise ValueError("z must be strictly increasing")

    if allprf.ndim != 2 or allprf.shape[0] != len(z):
        raise ValueError("allprf must have shape (len(z), n_times)")

    if not isinstance(lowlim, (int, np.integer)) or not isinstance(
        uplim, (int, np.integer)
    ):
        raise TypeError("lowlim and uplim must be integer gate indices")

    if not 0 <= lowlim < uplim < len(z):
        raise ValueError("Require 0 <= lowlim < uplim < len(z)")

    if not 0 <= i < allprf.shape[1] or i >= len(mlh):
        raise IndexError("i is outside the profile or MLH array")

    if method not in ("Gradient", "WT", "C2", "IPF"):
        raise ValueError(f"Unsupported method: {method}")

    zmin = float(z[lowlim])
    zmax = float(z[uplim])
    fi = float(np.median(np.diff(z[lowlim:uplim + 1])))

    previous_available = i > 0 and np.isfinite(mlh[i - 1])

    def haar_height(upper):
        lower_m = int(np.ceil(zmin))
        upper_m = int(np.floor(upper))
        step_m = max(1, int(round(fi)))

        if upper_m <= lower_m:
            return np.nan

        _, height, _ = haarcovtransfm(
            allprf, z, i, "Auto",
            step_m, t, upper_m, lower_m,
        )
        return float(height)

    # Initial adjacent-gate gradient estimate.
    if method in ("Gradient", "C2"):
        vec = (
            allprf[lowlim + 1:uplim + 1, i]
            - allprf[lowlim:uplim, i]
        )

        if not np.isfinite(vec).any():
            mlh[i] = np.nan
            return mlh[i]

        # Ignore invalid adjacent-gate differences.
        vec = np.where(np.isfinite(vec), vec, np.nan)
        imin = np.nanargmin(vec)
        mlh[i] = z[lowlim + imin]

    if method == "WT":
        mlh[i] = haar_height(zmax)

    elif method == "IPF":
        mlh[i] = fit_ipf_profile(
            allprf[:, i],
            z,
            zmin=zmin,
            zmax=zmax,
        )

    elif method == "C2":
        near_floor = mlh[i] <= zmin + 50
        sudden_rise = (
            previous_available
            and mlh[i] - mlh[i - 1] > 200
        )

        if near_floor or sudden_rise:
            newmlh = haar_height(zmax)

            if previous_available and newmlh - mlh[i - 1] > 200:
                upper = zmax

                while upper - newmlh < 500 and upper > 2500:
                    next_upper = upper - 100

                    if next_upper <= zmin:
                        break

                    upper = next_upper
                    newmlh = haar_height(upper)

            if np.isfinite(newmlh):
                if mlh[i] > zmin + 50 or newmlh <= zmin + 50:
                    mlh[i] = (newmlh + mlh[i]) / 2
                else:
                    mlh[i] = newmlh

    return mlh[i]

def cloudfilter(allprf, tarr, z, datestring, *, profile_variance,
                zmin=200, zmax=4000):
    """Flag profiles with a pixel above the variance-weighted Eq. (1) threshold.

    Supply one instrument variance per backscatter column. The default height
    limits in metres follow the Ceilo screening window. Pass the profiles for
    the entire chosen statistical window together. Times are in decimal hours.
    Flags are 1 for a threshold exceedance and 0 otherwise. Missing pixels
    are omitted from the statistic and cannot trigger a flag.
    """
    signal = np.asarray(allprf, dtype=float)
    height = np.asarray(z, dtype=float)
    time = np.asarray(tarr, dtype=float)
    variance = np.asarray(profile_variance, dtype=float)
    if height.ndim != 1 or time.ndim != 1 or signal.shape != (height.size, time.size):
        raise ValueError("backscatter must have shape (len(z), len(tarr))")
    if variance.shape != time.shape:
        raise ValueError("supply one instrument variance per profile")

    region = signal[(height >= zmin) & (height <= zmax)]
    has_data = np.any(np.isfinite(region), axis=0)
    if np.any(has_data & (~np.isfinite(variance) | (variance < 0))):
        raise ValueError("profiles with backscatter require finite, nonnegative variance")
    weighted = region * variance
    finite = np.isfinite(weighted)
    pixels = weighted[finite]
    if pixels.size < 2:
        raise ValueError("the cloud-screening window needs at least two finite pixels")

    threshold = pixels.mean() + 3 * pixels.std(ddof=1)
    cloudy = np.any(finite & (weighted > threshold), axis=0)
    day = datetime.datetime.strptime(datestring, "%Y%m%d")
    times = [day + datetime.timedelta(minutes=round(float(hour) * 60))
             for hour in time[cloudy]]
    return times, cloudy.astype(int).tolist()


##########################################################################################
###LECTURA ESTANDAR DE PERFILES DE RETRODISPERSION
def readprofile(fl,tim):
	fle=open(fl,'r')
	for i in range(6):
		fle.readline()
	filename=fl.split('/')[1]
	#Check if filename is in UT-5 months.
	allprf=np.genfromtxt(fl,skip_header=8)
	z=np.array(fle.readline().split()[1:],dtype=float)
	tarr=np.array(fle.readline().split()[1:],dtype=float)
	fle.close()
	tarr=np.round(tarr,3)
	i,=np.where(tarr==tim)
	if len(i) == 0:
		return
	try:
		perfil=allprf[:,int(i[0])]
	except IndexError:
		return
	#print perfil
	#print perfil
	#print len(perfil)
	if len(allprf) == 250:
		for i in range(1,501,2):
			#print i
			perfil=np.insert(perfil,i,int(0))

	#print perfil
	try:
		return perfil
	except:
		pass

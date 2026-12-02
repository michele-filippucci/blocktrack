"""
______________________________________

||||||||      BLOCKTRACK      ||||||||


Author: Michele Filippucci, UniTN - IUSS Pavia
With the help and advice of: Paolo Davini, CNR-Isac

This code is a set of tools for the Lagrangian analysis of atmospheric blocking in the Northern Hemisphere.
"""

import numpy as np
import xarray as xr
from scipy.ndimage.measurements import label
from scipy.ndimage.measurements import center_of_mass
from tqdm import tqdm
import sys
import math

def Deseasonalize(data_arr):
  #remove the seasonality of the data by removing the monthly mean
  seasonal_mean = data_arr.groupby('time.dayofyear').mean(dim='time')
  total_mean = data_arr.mean(dim='time')
  deseasonalized_data_arr = data_arr.groupby('time.dayofyear') - seasonal_mean + total_mean
  return deseasonalized_data_arr

def Detrend(da, dim='time', deg=1):
  # detrend along a single dimension using a linear regression
  p = da.polyfit(dim=dim, deg=deg)
  fit = xr.polyval(da[dim], p.polyfit_coefficients)
  mean = da.mean(dim)
  return da - fit + mean

def Rolling_mean(data_arr):
  #compute the rolling mean
  rolling_mean = data_arr.rolling(time=90, center=True, min_periods=1).mean()
  return rolling_mean

def Area(boolarr,lat_lim=[0,90],lon_lim=[-180,180],grid=2.5):
  #This method calculate the area of a portion of a matrix in km^2.
  #This function can also compute the latitudinal and longitudinal extent of the blocking event. 
  #The portion of the matrix is given as a boolean array which is True 
  #where the area has to be calculated.
  #lon_lim and lat_lim lists define the boundaries of the original array
  #grid defines the dimension of a grid point.
  #! note that the array's dimensions order is (lat,lon)
  area = 0
  
  lon_len = len(boolarr[0,:])
  lat_len = len(boolarr[:,0])

  circearth = 40075
  for ilon in range(lon_len):
    for jlat in range(lat_len):
      if boolarr[jlat,ilon] == True:
        #area        
        area += np.cos(np.deg2rad(lat_lim[0] + jlat*grid))*(grid*circearth/360)**2
        
  return area
  
'''
OrderIndexes: This function is necessary for the tracking algorithm to work. Its purpose is to take a tracked matrix that is zero where there is no blocking
and that is = label where there is a labeled blocking event and re-order and re-assign the label so that they are unique and increasingly ordered.

Inputs:
arr : tracked matrix, Numpy Array

Returns:
arr: reordered tracked matrix, Numpy Array

'''

def OrderIndexes(arr):
  examined_idxs = []
  for t in tqdm(range(arr.shape[0])):
    today_idxs = np.unique(arr[t,:,:])
    #remove '0' from today indexes
    bool = today_idxs > 0
    today_idxs = today_idxs[bool]
    for idx in today_idxs:
      if idx in examined_idxs:
        arr[t,:,:][arr[t,:,:]==idx] = examined_idxs.index(idx)+1
      else:
        arr[t,:,:][arr[t,:,:]==idx] = len(examined_idxs)+1
        examined_idxs.append(idx)

  return arr

'''
CenterofMass: This function is based on the homonym scipy function and returns a list of xs (longitudes) and ys (latitudes) that are the center of mass coordinates for each time-step of the dataset.
NOTE: this method doesn't consider the sphericity of Earth, so the center of mass results slightly displaced north from its actual position.

Inputs:
tuple: tracked matrix, Numpy Array
label: label of the event, Integer
grid: grid dimension needed to convert the index in latitudes and longitudes., Float

Returns:
x: list of latitudinal positions of the center of mass, List
y: list of longitudinal positions of the center of mass, List
'''


def CenterofMass(tuple,label,grid=2.5):
  time = np.shape(tuple)[0]
  x = [] # lats
  y = [] # lons
  bool = tuple==label
  for t in range(time):
    if True in bool[t,:,:] and not True in bool[t,:,0]:
      cm = center_of_mass(bool[t,:,:])
      cm = np.array([cm[0]*grid,cm[1]*grid-180])
      x.append(cm[0])
      y.append(cm[1])
    if True in bool[t,:,0]: #this is the case of an event on the boundary
      #first we double the matrix and center it on the boundary
      shp = np.shape(bool[t,:,:])
      updt = np.zeros(shp*np.array((1,2)))
      updt[:,:shp[1]]=bool[t,:,:]
      updt[:,shp[1]:]=bool[t,:,:]
      bool[t,:,:] = updt[:,int(shp[1]/2):int(shp[1]*3/2)]
      cm = center_of_mass(bool[t,:,:])
      #we then have to translate the matrix 180 eastward
      if cm[1] < 180/grid:
        cm = np.array([cm[0]*grid,cm[1]*grid-180+180])
      else:
        if cm[1] >= 180/grid:
          cm = np.array([cm[0]*grid,cm[1]*grid-180-180])
      x.append(cm[0])
      y.append(cm[1])
      #this method is exact for even long-shape. When shape is odd there is
      #an error of 1.25 degrees.
  return [x,y]

def CenterofMass_singleday(boolarr,grid=2.5):
    if True in boolarr and not True in boolarr[:,0]:
      cm = center_of_mass(boolarr)
      cm = np.array([cm[0]*grid,cm[1]*grid-180])
    if True in boolarr[:,0]: #this is the case of an event on the boundary
      #first we double the matrix and center it on the boundary
      shp = np.shape(boolarr)
      updt = np.zeros(shp*np.array((1,2)))
      updt[:,:shp[1]]=boolarr
      updt[:,shp[1]:]=boolarr
      boolarr = updt[:,int(shp[1]/2):int(shp[1]*3/2)]
      cm = center_of_mass(boolarr)
      #we then have to translate the matrix 180 eastward
      if cm[1] < 180/grid:
        cm = np.array([cm[0]*grid,cm[1]*grid-180+180])
      else:
        if cm[1] >= 180/grid:
          cm = np.array([cm[0]*grid,cm[1]*grid-180-180])
    return cm
  

'''
DAV: This function computes the blocked grid points in a gridded dataset following the geopotential height gradient reversal index
described in Davini et al. (2012). The blocked grid points are marked with a '1' boolean value in a matrix with the same dimension
as the geopotential height that is '0' everywhere else. The matrix is stored in a copy dataset of the input dataset, which is then
given as an output.

Inputs:
dataset: input dataset that must contain the daily geopotential height at 500hPa in the area [-180,180]°lon [0,90]°lat. The rank of
the input data must be 2, Xarray Dataset
mer_gradient_filter: flag that determines whether the meridional gradient filter is applied, as described in Davini et al. 2012, 
Boolean

Returns:
dataset: the input dataset + the matrix defining the blocked grid points

'''

def DAV(dataset,
        mer_gradient_filter = False,
        tyrlis_correction = False,
        var_name = 'zg'
        ):
  
  print("__Starting a DAV process__")
  print("input: zg500 , mer_gradient_filter = " + str(mer_gradient_filter)+ ", tyrlis_correction = " + str(tyrlis_correction))
  
  #checking if dataset is right
  try:
    zg = dataset[var_name]
    string = "data successfully received"
  except:
    string = "zg variable was not found. Hint: check the content of your dataset."
    print(string)
    return 0

  #define XArray using the costructor for an appropriate output
  times = zg.coords["time"]
  lon = zg.coords["lon"]
  lat = zg.coords["lat"]

  #____CHECK GEOP HEIGHT____
  #ERA5 dataset uses geopotential, not height
  if zg.values[0,0,0] > 10000:
      zg = zg/9.80665

  #.values gives tuples
  #compute GHGS/GHGN
  GHGS = (+ zg.loc[:,30.0:75.0,:].values - zg.loc[:,15.0:60.0,:]).values/15.0
  GHGN = (- zg.loc[:,30.0:75.0,:].values + zg.loc[:,45.0:90.0,:]).values/15.0
  
  #look for grid points where the conditions for pIB are satisfied
  #using where function from xarray
  #first term is GHGN condition, second term is GHGS condition. Tuples are multiplied
  #(no matrix product)

  if tyrlis_correction == True:
    #GHGN[:,12:,:] -= 10
    GHGN[:,:,:] -= 10
  if mer_gradient_filter == False:
    TuplepIB = xr.where(GHGN < -10.0, 1.0, 0.0) * xr.where(GHGS > 0., 1.0 , 0.0)
  #filter for meridional gradient
  if mer_gradient_filter == True:
    GHGS2 = (+ zg.loc[:,15:60,:].values - zg.loc[:,0:45,:].values)/15.0
    TuplepIB = xr.where(GHGS2 < -5,1.0,0.0)*xr.where(GHGN < -10.0, 1.0, 0.0)*\
               xr.where(GHGS > 0., 1.0 , 0.0)
    
  #check = TuplepIB
  #define XArray using the costructor for an appropriate output
  DAV = xr.DataArray(data=np.zeros(zg.shape), 
                     dims=["time","lat","lon"],
                     coords = dict(time=dataset["time"],lat=dataset["lat"],lon=dataset["lon"]))
  #print(pIB)
  DAV.loc[:,30:75,:] = TuplepIB[:,:,:]  
  #print(pIB)
  dataset = dataset.assign(DAV=DAV)
  
  DAV_freq = sum(DAV)*100/DAV.values.shape[0]
  dataset = dataset.assign(DAV_freq = DAV_freq)
  return dataset
  
'''
GHA: This function computes the blocked grid points in a gridded dataset following the geopotential height anomaly index
described in Woollings et al. 2018. The blocked grid points are marked with a '1' boolean value in a matrix with the same dimension
as the geopotential height that is '0' everywhere else. The matrix is stored in a copy dataset of the input dataset, which is then
given as an output.

Inputs:
dataset: input dataset that must contain the daily geopotential height at 500hPa in the area [-180,180]°lon [0,90]°lat. The rank of
the input data must be 2, Xarray Dataset
multiplicative_threshold: a number that determines how large the anomaly should be in terms of sigmas 
(anomaly > multiplicative_threshold*sigma), Float

Returns:
dataset: the input dataset + the matrix defining the blocked grid points
'''

def GHA(dataset,
        multiplicative_threshold = 1.26,
        var_name = 'zg',
        ref_std = 0
        ):
  """
  ref_std = 0  -> threshold recomputed at every time step from the
                  anomaly distribution of the 90-day window centred on t
  ref_std > 0  -> fixed threshold multiplicative_threshold*ref_std (in m)
  """
  print("__Starting a GHA process__")
  print("input: zg500 , multiplicative threshold = " + str(multiplicative_threshold))
  bound_up=80
  bound_down=30
  #checking if dataset is right

  try:
    zg = dataset[var_name]
    string = "data successfully received"
  except:
    string = "zg variable was not found. Hint: check the content of your dataset."
    print(string)
    return 0

  #define XArray using the costructor for an appropriate output
  times = zg.coords["time"]
  lon = zg.coords["lon"]
  lat = zg.coords["lat"]

  #____CHECK GEOP HEIGHT____
  #ERA5 dataset uses geopotential, not height
  if zg.values[0,0,0] > 10000:
    zg = zg/9.80665
  #define zg and gha in the index domain.
  #converting everything to numpy array to optimize computational expense.
  zg_reduced=zg.loc[:,bound_down:bound_up,:].values
  gha_reduced=np.zeros(zg_reduced.shape)
  #define the domain of the reference distribution.
  zg_ref=zg.loc[:,bound_down:bound_up,:].values
  zg = zg.values

  for t in tqdm(range(45,len(times)-45)):
    #compute the anomalies with respect to a three months period for the index domain
    anomalies = zg_reduced[t,:,:] - np.mean(zg_reduced[t-45:t+45,:,:],axis=0)
    if ref_std == 0:
      #compute the reference anomaly distribution for the three months period
      #centred on t, and its standard deviation (recomputed at every t)
      anomalies_ref = zg_ref[t-45:t+45,:,:] - np.mean(zg_ref[t-45:t+45,:,:],axis=0)
      std_t = np.std(anomalies_ref,axis=(0,1,2))
    else:
      #fixed, user-supplied reference standard deviation
      std_t = ref_std
    #compare the anomalies at time t with the reference distribution.
    gha_reduced[t,:,:] = np.where(anomalies>multiplicative_threshold*std_t,1,0)

  gha = xr.DataArray(data=np.zeros(zg.shape),
                     dims=["time","lat","lon"],
                     coords = dict(time=dataset["time"],lat=dataset["lat"],lon=dataset["lon"]))
  gha.loc[:,bound_down:bound_up,:] = gha_reduced
  dataset = dataset.assign(GHA=gha)

  gha_freq = sum(gha)*100/gha.values.shape[0]
  dataset = dataset.assign(GHA_freq = gha_freq)
  return dataset

'''
MIX: This function computes the blocked grid points in a gridded dataset similarly to the hybrid IBI described in Madison et al. 2024. 
The blocked grid points are marked with a '1' boolean value in a matrix with the same dimension as the geopotential height that is 
'0' everywhere else. The matrix is stored in a copy dataset of the input dataset, which is then given as an output.

Inputs:
dataset: input dataset that must contain the daily geopotential height at 500hPa in the area [-180,180]°lon [0,90]°lat. The rank of
the input data must be 2, Xarray Dataset
multiplicative_threshold: a number that determines how large the anomaly should be in terms of sigmas 
(anomaly > multiplicative_threshold*sigma), Float

Returns:
dataset: the input dataset + the matrix defining the blocked grid points
'''

def MIX(dataset,
        multiplicative_threshold = 1.26,
        overlap_area = 15000 #can be between 0 and 1. 0 makes it same as Madison et al. 2024
        ):

  dav_diagnostic = DAV(dataset)['DAV'].values
  gha_diagnostic = GHA(dataset,multiplicative_threshold=1.26)['GHA'].values
  mix_diagnostic = np.zeros(dav_diagnostic.shape)
  #loop over time
  print("__Starting a MIX process__")
  print("input: zg500 , multiplicative threshold = " + str(multiplicative_threshold) + ", overlap_area [km^2] = " + str(overlap_area))
  for t in tqdm(range(dav_diagnostic.shape[0])):
    #label method from scipy.ndimage.measurements is used
    structure = [[0,1,0],\
                 [1,1,1],\
                 [0,1,0]] #this matrix defines what is defined as neighbour

    #neighbour points are labeled with the same sequential number
    dav_diagnostic[t,:,:],ncomponents=label(dav_diagnostic[t,:,:],structure)
    gha_diagnostic[t,:,:],ncomponents=label(gha_diagnostic[t,:,:],structure)
    
    for l in np.unique(dav_diagnostic[t,:,:]):
      if l!=0:
        #print('l'+str(l))
        bool_dav = np.where(dav_diagnostic[t,:,:]==l,1,0)
        for k in np.unique(gha_diagnostic[t,:,:]):
          #print('k'+str(k))
          if k!=0:
            bool_gha = np.where(gha_diagnostic[t,:,:]==k,1,0)
            bool_cross = bool_dav*bool_gha
            #print(bool_cross.shape)
            if np.any(bool_cross > 0):
              area_cross,lon_ext,lat_ext = Area(bool_cross)
              if area_cross > overlap_area:
                #print('found one')
                mix_diagnostic[t,:,:] += bool_gha            
            #count_dav = np.sum(bool_dav,axis=(0,1))
            #print(count_dav)
            #count_cross = np.sum(bool_dav*bool_gha,axis=(0,1))
            #print(count_cross)
            #if count_cross/count_dav > overlap:
              #print('found one')
              #mix_diagnostic[t,:,:] += bool_gha


  mix_dataarray = xr.DataArray(data=mix_diagnostic, 
                     dims=["time","lat","lon"],
                     coords = dict(time=dataset["time"],lat=dataset["lat"],lon=dataset["lon"]))
  
  dataset = dataset.assign(MIX=mix_dataarray)
  
  mix_freq = sum(mix_dataarray)*100/mix_dataarray.values.shape[0]
  dataset = dataset.assign(MIX_freq = mix_freq)
  return dataset  
  
'''
LWAA: This function computes the blocked grid points in a gridded dataset following an index similar to GHA but taking the 
Local Wave Activity as an input variable. The blocked grid points are marked with a '1' boolean value in a matrix with the same dimension
as the geopotential height that is '0' everywhere else. The matrix is stored in a copy dataset of the input dataset, which is then
given as an output.

Inputs:
dataset: input dataset that must contain the daily Local Wave Activity in the area [-180,180]°lon [0,90]°lat. The rank of
the input data must be 2, Xarray Dataset
multiplicative_threshold: a number that determines how large the anomaly should be in terms of sigmas 
(anomaly > multiplicative_threshold*sigma), Float

Returns:
dataset: the input dataset + the matrix defining the blocked grid points
'''

def LWAA(dataset,
        multiplicative_threshold = 1.26,
        lwa_name = 'lwa',
        ref_std = 0
        ):
  print("__Starting a LWA anomaly process__")
  print("input: zg500 , multiplicative threshold = " + str(multiplicative_threshold))
  bound_up=80
  bound_down=30
  #checking if dataset is right
  
  try:
  #add sign - to keep computatoins similar to zg
    if dataset[lwa_name].mean() > 0:
      lwa = dataset[lwa_name]
    if dataset[lwa_name].mean() <= 0:
      lwa = - dataset[lwa_name]
      print('lwa sign changed')
    string = "data successfully received"
  except:
    string = "lwa variable was not found. Hint: check the content of your dataset."
    print(string)
    return 0
  print(lwa.shape)
  #define XArray using the costructor for an appropriate output
  times = lwa.coords["time"]
  lon = lwa.coords["lon"]
  lat = lwa.coords["lat"]

  #define lwa and LWAA in the index domain.
  #converting everything to numpy array to optimize computational expense.
  lwa_reduced=lwa.loc[:,bound_down:bound_up,:].values
  lwaa_reduced=np.zeros(lwa_reduced.shape)
  #define the domain of the reference distribution.
  if ref_std == 0:
    print('ref_std automatically computed')
    lwa_ref=lwa.loc[:,45:80,:].values
    ref_std = lwa_ref.std()
  lwa = lwa.values
  
  for t in tqdm(range(45,len(times)-45)):
    #compute the anomalies with respect to a three months period for the index domain
    anomalies = lwa_reduced[t,:,:] - np.mean(lwa_reduced[t-45:t+45,:,:],axis=0)
    #compare the anomalies at time t with the reference distribution.
    lwaa_reduced[t,:,:] = np.where(anomalies>multiplicative_threshold*ref_std,1,0)
    
  lwaa = xr.DataArray(data=np.zeros(lwa.shape), 
                     dims=["time","lat","lon"],
                     coords = dict(time=dataset["time"],lat=dataset["lat"],lon=dataset["lon"]))
  lwaa.loc[:,bound_down:bound_up,:] = lwaa_reduced
  dataset = dataset.assign(LWAA=lwaa)
  
  lwaa_freq = sum(lwaa)*100/lwaa.values.shape[0]
  dataset = dataset.assign(LWAA_freq = lwaa_freq)
  return dataset


'''
LWAA_2: This is a simpler implementation than LWAA inspired to Barpanda et al. 2024. A grid point is identified 
as blocked when lwa exceeds a certain value (60ms-1 in litterature). The blocked grid points are marked with a '1' 
boolean value in a matrix with the same dimensions as the lwa that is '0' everywhere else. The matrix is stored in 
a copy dataset of the input dataset, which is then given as an output.

Inputs:
dataset: input dataset that must contain the daily Local Wave Activity in the area [-180,180]°lon [0,90]°lat. The rank of
the input data must be 2, Xarray Dataset
lwa_threshold: the lwa threshold 

Returns:
dataset: the input dataset + the matrix defining the blocked grid points
'''

def LWAA_2(dataset,
        lwa_threshold = 60,
        lwa_name = 'lwa',
        ):
  print("__Starting a LWA anomaly process__")
  print("input: " +lwa_name)
  bound_up=80
  bound_down=30
  #checking if dataset is right
  
  try:
  #add sign - to keep computatoins similar to zg
    if dataset[lwa_name].mean() > 0:
      lwa = dataset[lwa_name]
    if dataset[lwa_name].mean() <= 0:
      lwa = - dataset[lwa_name]
      print('lwa sign changed')
    string = "data successfully received"
  except:
    string = "lwa variable was not found. Hint: check the content of your dataset."
    print(string)
    return 0
  print(lwa.shape)
  #define XArray using the costructor for an appropriate output
  times = lwa.coords["time"]
  lon = lwa.coords["lon"]
  lat = lwa.coords["lat"]

  #define lwa and LWAA in the index domain.
  #converting everything to numpy array to optimize computational expense.
  lwa_reduced=lwa.loc[:,bound_down:bound_up,:].values
  #creating boolean np array
  lwaa_reduced = np.where(lwa_reduced>lwa_threshold,1,0)
    
  lwaa = xr.DataArray(data=np.zeros(lwa.shape), 
                     dims=["time","lat","lon"],
                     coords = dict(time=dataset["time"],lat=dataset["lat"],lon=dataset["lon"]))
  lwaa.loc[:,bound_down:bound_up,:] = lwaa_reduced
  dataset = dataset.assign(LWAA=lwaa)
  
  lwaa_freq = sum(lwaa)*100/lwaa.values.shape[0]
  dataset = dataset.assign(LWAA_freq = lwaa_freq)
  return dataset

'''
ContourTracking2D: This function performs the tracking of the blocking events. It takes as input the output dataset of any of 
the functions DAV, GHA or LWAA. It then returns a dataset similar to the input dataset but with an additional variable that
has the same dimensions as the geopotential height field and identifies each blocked grid cell with a label that is unique for
each blocking event. In addition to this, this function returns a dictionary object where all the characteristics of the blocking
events are stored.

Inputs:
dataset: input dataset that must be the output of any of the functions DAV, GHA or LWAA, Xarray Dataset
var_name: the name of the variable contained inside of the dataset ('DAV', 'GHA' or 'LWAA'), String
geop_name: the name of the geopotential height contained inside of the dataset. This is needed for computing the intensity, String
overlap: the overlap criteria sets the portion of area that two consecutive blocking days must share to be considered as the same
block. It must be in the range [0,1], Float
max_dist: the maximum distance the center of mass of a block can travel from one day to another to be considered as the same event.

Returns:
dataset: the input dataset + the tracked events matrix
dic: a list of dictionaries containing the features of the tracked events. The element 0 of the list is null and the index of the
other elements correspond to the label of the blocking event. The structure of one element of the list is the following:
dic[event_label]:
{'persistence': the number of days the blocking event lasts. Int,
'area': the areas of the blocking event during its life cycle. Float [km^2], 
'distance_traveled': the total distance traveled during the event life-cycle. Float [km], 
'track': the track of the center of mass of the blocking event. (xs (List),ys(List)), 
'date': the date of the first day of the blocking event. np.DataTime64 (first blocking day),
'intensity': the average magnitude of the geop height anomaly in the blocked area during the blocking life-cycle. Float [m], 
'dist_traveled': distance traveled during blocking life cycle. Float [km]}

'''


def ContourTracking2D(dataset,var_name = "DAV",geop_name='zg',overlap=0.5,grid=None):
  pIB_boolean = dataset[var_name]
  zg = dataset[geop_name]
  if zg.values[0,0,0] > 10000:
    zg = zg/9.80665
  zg_rollmean = Rolling_mean(zg).values
  #zg_clim = zg.mean(dim='time').values
  zg = zg.values
  #initialize the array for performing the tracking
  arr = pIB_boolean.values
  
  #initialiazing a blocking characteristics dictionary
  dic = []

  print("__Starting a Tracking process__")
  print("input: " + var_name)

  #loop over time
  #initialize some varaibles
  max_val = 0
  times = dataset.time.values
  #store the lat and lon dimensions for later computations.
  #more robust than arr.shape, as the order of coordinates may vary
  lastlat = len(dataset.lat.values) - 1
  lastlon = len(dataset.lon.values) - 1
  print("connected component analysis")
  for t in tqdm(range(len(times))):
    if t > 0:
      tmp = np.amax(arr[ t-1 ,:,:])
      if max_val < tmp: #update maximum value in matrix
        max_val = tmp
    #label method from scipy.ndimage.measurements is used
    structure = [[0,1,0],\
                 [1,1,1],\
                 [0,1,0]] #this matrix defines what is defined as neighbour

    #neighbour points are labeled with the same sequential number
    arr[t,:,:],ncomponents=label(arr[t,:,:],structure)
    arr[t,:,:] = xr.where(arr[t,:,:] > 0, arr[t,:,:] + max_val , arr[t,:,:])

    #making it periodic in longitude
    for j in range(0,lastlat+1):
      if arr[t,j,lastlon] > 0 and arr[t,j,0] > 0:
        arr[t,:,:] = np.where(arr[t,:,:] == arr[t,j,lastlon], arr[t,j,0], arr[t,:,:])

    """
    TRACKING IN TIME
    """
    if t > 0:
      try:
        diff = (times[t]-times[t-1])
        diff = int(diff)/(1e9*60*60*24)
      except:
        diff = (times[t]-times[t-1]).days
      bool1 = arr[t-1,:,:] > 0
      bool2 = arr[t,:,:] > 0
      comp1 = np.unique(arr[t-1,bool1])
      comp2 = np.unique(arr[t,bool2])
      for l1 in comp1:
        boolarr1 = arr[t-1,:,:] == l1
        for l2 in comp2:
          #first we use a filter for avoiding lagrangian tracking between distant days when the dataset is not continuous
          if diff > 1:
            break
            
          #then we find links between clusters from subsequent days
          boolarr2 = arr[t,:,:] == l2
          boolarr = boolarr1*boolarr2
          n = np.count_nonzero(boolarr)
          n_ex = np.count_nonzero(boolarr1)
          n_new = np.count_nonzero(boolarr2)
          
          #overlap criteria
          if n > n_ex*overlap: #overlap criterium
            #new label which is always different
            arr[t,:,:] = xr.where(boolarr2,l1,arr[t,:,:])
        if diff > 1:
          break

  print('rearranging indexes')
  arr[:,:,:] = OrderIndexes(arr[:,:,:])

  #create a dictionary where the number of items is equal to the number of labels + 1
  #add an empty first element to create correspondence between idx and label
  dic.append({})
  #find the idxs
  idxs = np.unique(arr)
  bool = idxs > 0
  idxs = idxs[bool].astype(int)
  #initialize the remaining dictionaries
  for l in idxs:
    dic.append({})
    #compute blocking events characteristics
  """
  CHARACTERISTICS MODULE
  """
  #initialize dictionary
  for l in idxs:
    dic[l]['persistence'] = 0
    dic[l]['area'] = []
    dic[l]['distance_traveled'] = []
    dic[l]['track'] = []
    dic[l]['date'] = ''
    dic[l]['intensity'] = []
    dic[l]['WBI'] = []

  print('calculating characteristics')
  print('persistence, track, date:')
  #PERSISTENCE MODULE
  past_events = []
  len_time = len(times)
  for t in tqdm(range(len_time)):
    bool = arr[t,:,:] > 0
    today_events = np.unique(arr[t,bool]).astype(int) #labels at day t
    for l in today_events:
      dic[l]['persistence'] += 1
      if l not in past_events:
        past_events.append(l)
        
        #100 is a safe value for making the algorithm a little more efficient, as there is probably no event longer than 100 days.
        dic[l]['track'] = CenterofMass(arr[t:min([t+100,len_time]),:,:],l,grid=grid) #center of mass traj
        ys,xs = dic[l]['track']
        dist = []

        #the distance computation is not perfect. If an event travels more than 90° in longitude, the distance may not be computed correctly.
        for i in range(len(xs)-1):
          lon2km_coeff = np.cos(np.deg2rad(np.mean([ys[i+1],ys[i]])))*111.320
          lat2km_coeff = 110.574
          if xs[i+1]*xs[i] >= 0: # same sign  
            dist.append((((xs[i+1]-xs[i])*lon2km_coeff)**2 + ((ys[i+1]-ys[i])*lat2km_coeff)**2)**0.5)
          if xs[i+1]*xs[i] < 0 and abs(xs[i])<=100: # different sign near 0°lon
            dist.append((((xs[i+1]-xs[i])*lon2km_coeff)**2 + ((ys[i+1]-ys[i])*lat2km_coeff)**2)**0.5)
          if xs[i+1]*xs[i] <= 0 and xs[i] > 90: # different sign -> right boundary of the domain
            dist.append((((xs[i+1]-(xs[i]-360))*lon2km_coeff)**2 + ((ys[i+1]-ys[i])*lat2km_coeff)**2)**0.5)
          if xs[i+1]*xs[i] <= 0 and xs[i] < -90: # different sign -> left boundary of the domain
            dist.append((((xs[i+1]-(xs[i]+360))*lon2km_coeff)**2 + ((ys[i+1]-ys[i])*lat2km_coeff)**2)**0.5)
        
        dic[l]['distance_traveled'] = dist
        dic[l]['date'] = times[t]
        dic[l]['time'] = t

  print('area, WBI and intensity')
  #AREA and LONGITUDINAL EXTENT MODULE
  for t in tqdm(range(len_time)):
    bool = arr[t,:,:] > 0
    today_events = np.unique(arr[t,bool]).astype(int)#remove '0' from the list
    for l in today_events:
      boolarr = arr[t,:,:] == l
      area = Area(boolarr,grid=grid)
      #the WBI is computed following Davini 2012.
      WBI = np.roll((np.roll(zg[t,:,:],int(7.5/grid),axis=1)-np.roll(zg[t,:,:],-int(7.5/grid),axis=1)),int(7.5/grid),axis=0)/(-15)
      #we average the WBI across the blocking area.
      dic[l]['WBI'].append(np.sum(WBI[boolarr])/np.sum(boolarr.flatten()))
      #the intensity is computed through the integrated anomaly associated to the blocked grid cells. 
      #the anomaly is computed with respect to a 90-day rolling mean to remove seasonality.
      an_tmp = zg[t,:,:]-zg_rollmean[t,:,:]
      dic[l]['intensity'].append(np.sum(an_tmp[boolarr])/np.sum(boolarr.flatten()))
      #updating area
      dic[l]['area'].append(area)
      
  print("number of labels: " + str(np.amax(arr)))
  
  #initialize coords for new .nc
  times = pIB_boolean.coords["time"].values
  lon = pIB_boolean.coords["lon"].values
  lat = pIB_boolean.coords["lat"].values

  #initialize dataset object for the new .nc
  DAV_tracked = xr.DataArray(0,coords=[times,lat,lon],dims = pIB_boolean.dims)
  DAV_tracked[:,:,:] = arr

  #assign new data_array to dataset
  dataset[var_name+"_tracked"] = DAV_tracked
  dataset[var_name] = xr.where(DAV_tracked>0,1,0)
  
  """
  Update DAV_freq (if present) after area and persistence filter are applied.
  """
  dataset[var_name + "_freq"] = xr.where(dataset[var_name+'_tracked']>0,1,0).mean(dim="time")*100

  #output data
  return dataset,dic

'''
FilterEvents: This function applies a set of filters to the blocking events detected through ContourTracking2D. It takes as an input
both the dataset and the dictionaries produced by the tracking algorithm and it updates them following a persistence, area and
distance_traveled criteria.

Inputs:
dataset: input dataset that must be the output ContourTracking2D, Xarray Dataset
var_name: the name of the variable contained inside of the dataset ('DAV', 'GHA' or 'LWAA'), String
pers_min: the minimum persistence that a blocking event must have, Int
min_avg_area: the minimum area of a blocking event in km^2, Float

Returns:
dataset: the fitered input dataset
dic: the filtered input dictionary
'''

def FilterEvents(ds,dic,var_name = "DAV",
                 pers_min = 5,min_avg_area = 500000):

  print("__Starting a Filtering process__")
  print("input: " + var_name + "_tracked")

  try:
    pIB_boolean = ds[var_name + "_tracked"].copy()
    #initialize the array for performing the tracking
    arr = pIB_boolean.values
  except:
    print("Error Code 1: dataset not valid. The variable " + var_name + "_tracked" + " cannot be found")
    return 1

  print('applying filters')
  to_retain = []
  l = 1
  for event in tqdm(dic[1:]): #skip the first empty element
    if event['persistence'] < pers_min or sum(event['area'])/len(event['area']) < min_avg_area:
        ti = event['time']
        tf = event['time'] + event['persistence']
        arr[ti:tf,:,:] = np.where(arr[ti:tf,:,:]==l,0,arr[ti:tf,:,:])
    else:
      to_retain.append(l)
    l+=1 #didn't use enumerate to use the progress bar.

  #update the dictionary
  dic_filtered = []
  dic_filtered.append({})
  for l,event in enumerate(dic):
    if l in to_retain:
      dic_filtered.append(event)

  print('rearranging indexes')
  arr = OrderIndexes(arr)

  print("number of labels: " + str(np.amax(arr)))
  print(len(to_retain))

  #initialize coords for new .nc
  times = ds["time"].values
  lon = ds["lon"].values
  lat = ds["lat"].values

  #initialize dataset object for the new .nc
  DAV_tracked = xr.DataArray(0,coords=[times,lat,lon],dims = pIB_boolean.dims)
  DAV_tracked[:,:,:] = arr

  ds_new = ds.copy()
  #assign new data_array to dataset
  ds_new[var_name+"_tracked"] = DAV_tracked
  
  """
  Update DAV_freq (if present) after area and persistence filter are applied.
  """
  ds_new[var_name + "_freq"] = xr.where(ds_new[var_name+"_tracked"]>0,1,0).mean(dim="time")*100

  #output data
  return ds_new,dic_filtered





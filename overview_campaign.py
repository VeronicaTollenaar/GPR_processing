import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from pyproj import Transformer
from osgeo import gdal
import rioxarray
import rasterio
from rasterio.plot import show
import os
from scipy.interpolate import RegularGridInterpolator
import glob
import geopandas
from shapely.geometry import LineString
from shapely.geometry import Point
import pykrige.kriging_tools as kt
from pykrige.ok import OrdinaryKriging
import xarray as xr

#os.add_dll_directory('C:://Users/ULB_admin/anaconda3/DLLs')
# set working directory
path = os.path.dirname(os.path.abspath(__file__))
os.chdir(path)

#%%
date = '18nov2024'
# set limits of region and resolution for interpolation
xmin = 740000.0
xmax =765000
ymin = 1765000.0
ymax = 1792000
resolution = 200 #meters

clip_data = True


#%%
# import all lines
# define path
path = r'../results/'
# list all files
all_files = glob.glob(os.path.join(path, '*.csv'))

# predefine empty list and empty geodataframe to generate shapefile of survey lines
li = []
all_lines = geopandas.GeoDataFrame(columns=['line'],geometry='line')
line_n = 0
for filename in all_files:
    df = pd.read_csv(filename, index_col=None)
    # transform coordinates to LineString and append to geodataframe
    line = df[['x','y']].values
    linestring = LineString(list(map(tuple,line)))
    newline = geopandas.GeoDataFrame({'line':linestring},index=[line_n],geometry='line')
    all_lines = geopandas.GeoDataFrame(pd.concat([all_lines,newline],ignore_index=True))
    # append separate datapoints to dataframe
    li.append(df)
    line_n = line_n + 1

all_data = pd.concat(li, axis=0, ignore_index=True)

#%%
# import additional data (AWI+Bedmap3)
# AWI data 2023
folder_AWI = '../data/Share_Blue_Ice/picks/20231204_02/'
filenames_AWI = glob.glob(os.path.join(folder_AWI, '*.csv')) 

for line_n_AWI in range(0,3):
    line_base = pd.read_csv(filenames_AWI[line_n_AWI],delimiter='\t')
    line_surface = pd.read_csv(filenames_AWI[line_n_AWI+3],delimiter='\t')
    line_merged = pd.merge(line_base,line_surface,on=("latitude","longitude"))
    # convert coordinates to epsg:3031
    transformer_latlon_to3031 = Transformer.from_crs("EPSG:4326","EPSG:3031")
    
    line_merged[['x','y']] = [transformer_latlon_to3031.transform(lat,lon) for lat,lon in line_merged[['latitude','longitude']].values]
    line_merged['thickness'] = (line_merged['twt_x']-line_merged['twt_y'])*1e9*0.167/2 # is this conversion correct?
    
    # append data to all_data
    all_data = pd.concat([all_data,line_merged[['x','y','thickness']]],axis=0,ignore_index=True)
    # append coordinates to all_lines
    # transform coordinates to LineString and append to geodataframe
    line = line_merged[['x','y']].values
    linestring = LineString(list(map(tuple,line)))
    newline = geopandas.GeoDataFrame({'line':linestring},index=[line_n],geometry='line')
    all_lines = geopandas.GeoDataFrame(pd.concat([all_lines,newline],ignore_index=True))
    line_n = line_n + 1
#%%
# #BEDMAP3 data (=AWI 2013 data)
# filename_AWI2013 = r'../data/Bedmap3_AWI2013/AWI_2013_GEA-IV_AIR_BM3_points.shp'
# points_AWI2013 = geopandas.read_file(filename_AWI2013)
# points_AWI2013_df = pd.DataFrame({'thickness':points_AWI2013['Med_thick'].values,'x':points_AWI2013['geometry'].x.values,'y':points_AWI2013['geometry'].y.values})

# #export AWI2013 data into csv format as to speed up reading later
# points_AWI2013_df.to_csv('../data/Bedmap3_AWI2013/AWI2013_csv_formatted.csv',index=False)

# add data to all data
filename_AWI2013_form = '../data/Bedmap3_AWI2013/AWI2013_csv_formatted.csv'
AWI2013_data = pd.read_csv(filename_AWI2013_form)
all_data = pd.concat([all_data,AWI2013_data],axis=0,ignore_index=True)

# add points to all_lines
points_all_lines = geopandas.points_from_xy(AWI2013_data['x'],AWI2013_data['y'])
points_all_lines_gdf = geopandas.GeoDataFrame({'line':points_all_lines},index=line_n+AWI2013_data.index.values,geometry='line')
all_lines = geopandas.GeoDataFrame(pd.concat([all_lines,points_all_lines_gdf],ignore_index=True))

#%%
if clip_data == True:
    all_data = all_data[(all_data['x']>xmin)&(all_data['x']<xmax)&(all_data['y']>ymin)&(all_data['y']<ymax)]

# display all data on map
# define colormap
max_thick_plot = 1000
colors = [(0,'white'),(50/max_thick_plot,'deepskyblue'),(50/max_thick_plot,'forestgreen'),(200/max_thick_plot,'yellow'),(200/max_thick_plot,'khaki'),(1,'gray')]

custom_cmap = mcolors.LinearSegmentedColormap.from_list('custom_cmap',colors)
norm = mcolors.TwoSlopeNorm(vmin=0,vcenter=200,vmax=1000)

#custom_cmap = 'Purples'
# plot data on map
plt.scatter(all_data['x'],all_data['y'],c=all_data['thickness'],cmap=custom_cmap)
plt.xlabel('x coordinate (m)')
plt.ylabel('y coordinate (m)')
plt.colorbar(label='thickness (m)')
plt.show()


#%%
# set dtype of data to float16
all_data['x'] = all_data['x'].astype('float32')
all_data['y'] = all_data['y'].astype('float32')
all_data['thickness'] = all_data['thickness'].astype('float32')

all_data = all_data[all_data['thickness'].notna()]

#%%
# interpolate thickness, display thickness and uncertainties on a map
gridx = np.arange(xmin,xmax,resolution)
gridy = np.arange(ymin,ymax,resolution)

OK = OrdinaryKriging(
    all_data['x'].values, 
    all_data['y'].values, 
    all_data['thickness'].values,
    variogram_model='linear', # can also be linear/gaussian/exponential/sphercal/power model/hole-effect model
    verbose=False,
    enable_plotting=False)

#%%
z,ss = OK.execute("grid",gridx,gridy)
OK.display_variogram_model(); plt.show()
#plt.imshow(z)
#plt.colorbar()
#plt.show()
#%%

interpolated_data = xr.Dataset(data_vars=dict(
    thickness=(['y','x'],z.filled(np.nan)),
    uncertainties=(['y','x'],np.sqrt(ss.filled(np.nan)))), # = std
    coords = dict(x=('x',gridx),
                  y=('y',gridy)))

#%%
interpolated_data['thickness'].plot(cmap=custom_cmap,vmin=0,vmax=1000)
plt.scatter(all_data['x'],all_data['y'],c=all_data['thickness'],cmap=custom_cmap,vmin=0,vmax=1000)
plt.show()

#%%
interpolated_data['uncertainties'].plot()
plt.show()


#%%
# export survey lines as shapefile
all_lines.to_file(f'../regional_results/all_lines_{date}.shp',crs='epsg:3031',driver='GeoJSON')
# export survey points as shapefile including thickness as attribute
geometry = [Point(xy) for xy in zip(all_data[['x','y']].values)]
all_points = geopandas.GeoDataFrame(all_data['thickness'],crs='epsg:3031',geometry=geometry)
all_points.to_file(f'../regional_results/all_points_{date}.shp',crs='epsg:3031',driver='GeoJSON')
# export interpolated thickness
interpolated_data.attrs['crs']='epsg:3031'
#interpolated_data.to_netcdf(f'../regional_results/interpolated_{date}.nc', engine='scipy')
interpolated_data.rio.to_raster(f'../regional_results/interpolated_{date}.nc')


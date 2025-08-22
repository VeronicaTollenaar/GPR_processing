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

#os.add_dll_directory('C:://Users/ULB_admin/anaconda3/DLLs')
# set working directory
path = os.path.dirname(os.path.abspath(__file__))
os.chdir(path)

#%%
# define filename
filename = 'DAT_0195_A1.PCK'

#%%
# read in data
data_path = '../../../../REFLEX64Bit/Test_Reflexw/ASCII/'

# define name of transect (date)
name_transect = filename[:-4]
data = pd.read_csv(data_path+filename,delimiter='\t',names=['lon','lat','elev','thickness','tracenumber'])
#%%
# define colormap
max_thick_plot = 800
colors = [(0,'white'),(50/max_thick_plot,'deepskyblue'),(50/max_thick_plot,'forestgreen'),(200/max_thick_plot,'yellow'),(200/max_thick_plot,'khaki'),(1,'gray')]

custom_cmap = mcolors.LinearSegmentedColormap.from_list('custom_cmap',colors)
norm = mcolors.TwoSlopeNorm(vmin=0,vcenter=200,vmax=1000)

#custom_cmap = 'Purples'



#%%
# convert coordinates to epsg:3031
transformer_latlon_to3031 = Transformer.from_crs("EPSG:4326","EPSG:3031")

data[['x','y']] = [transformer_latlon_to3031.transform(lat,lon) for lat,lon in data[['lat','lon']].values]

#%%
# plot data on map
plt.scatter(data['x'],data['y'],c=data['thickness'])
plt.xlabel('x coordinate (m)')
plt.ylabel('y coordinate (m)')
plt.colorbar(label='thickness (m)')
plt.show()


#%%
# plot transect
stepsizes = np.sqrt((data['x'].iloc[1:].values-data['x'].iloc[0:-1].values)**2
                                               +(data['y'].iloc[1:].values-data['y'].iloc[0:-1].values)**2)/1000
dist_along_transect = np.zeros(len(data))
for i in range(len(stepsizes)):
    dist_along_transect[i+1] = dist_along_transect[i] + stepsizes[i]

data['dist_along_transect'] = dist_along_transect

plt.plot(data['dist_along_transect'],data['elev'],label='surface')
plt.plot(data['dist_along_transect'],data['elev']-data['thickness'],label='bedrock MALA')
plt.plot()
plt.xlabel('distance along transect (km)')
plt.ylabel('elevation (m)')
plt.show()

#%%
# define buffer around area for plots
buffer = 2000 #m

#%%
# plot transect on satellite images
# function that opens LIMA images for a given location
def openJPGgivenbounds(xmin,ymin):
    # define arrays referring to names of LIMA subtiles
    cirref_xs = np.arange(-2700000, 2700000, 150000)
    cirref_ys = np.arange(-2700000, 2700000, 150000)
    # select names of LIMA subtiles corresponding to given coordinates
    cirref_x = cirref_xs[cirref_xs<xmin][-1]
    cirref_y = cirref_ys[cirref_ys<ymin][-1]
    # define list of zeros to make sure names include zeros
    name_zeros = list('0000000')
    # ensure a minus is included in namestring when given coordinates are negative
    if cirref_x < 0:
        name_zeros[7-len(str(abs(cirref_x))):] = list(str(abs(cirref_x)))
        name_x_abs = ''.join(list(name_zeros))
        name_x = '-'+name_x_abs
        name_zeros = list('0000000')
    else:
        name_zeros[7-len(str(abs(cirref_x))):] = list(str(abs(cirref_x)))
        name_x_abs = ''.join(list(name_zeros))
        name_x = '+'+name_x_abs
        name_zeros = list('0000000')
    if cirref_y < 0:
        name_zeros[7-len(str(abs(cirref_y))):] = list(str(abs(cirref_y)))
        name_y_abs = ''.join(list(name_zeros))
        name_y = '-'+name_y_abs
        name_zeros = list('0000000')
    else:
        name_zeros[7-len(str(abs(cirref_y))):] = list(str(abs(cirref_y)))
        name_y_abs = ''.join(list(name_zeros))
        name_y = '+'+name_y_abs
        name_zeros = list('0000000')
    # define full name of LIMA subtile
    name = 'CIRREF_'+'x'+name_x+'y'+name_y
    # try open LIMA subtile (for high latitudes no data exists)
    try:
        img = rasterio.open('../data/LIMA/'+name+'.jpg')
    except:
        print('no high resolution background image')
        img = 0
    # return image and lowerleft coordinates of image
    return(img,cirref_x,cirref_y)
 
# function to plot LIMA data
def plot_lima(min_x,max_x,min_y,max_y,axis_data):
    # define array to open images
    img_open_x = np.arange(min_x,max_x+0.05e6,0.15e6) #+0.15e6
    img_open_y = np.arange(min_y,max_y+0.05e6,0.15e6)
    # set limits of axes
    axis_data.set_xlim([min_x,max_x])
    axis_data.set_ylim([min_y,max_y])
    # loop over images that need to be opened and plotted to cover the given area
    for xs in img_open_x:
        for ys in img_open_y:
            backgr,_x,_y = openJPGgivenbounds(xs,ys)
            show(backgr.read(),ax=axis_data,transform=backgr.transform)
    # plot BIA outlines
    # gdf_smoothed_BIAs.plot(ax=axis_data,linewidth=0.8,
    #             facecolor="none",edgecolor='k')        
    # hide axes
    axis_data.axis('off')

fig,axs = plt.subplots(1,1,figsize=(18/2.54, 24/2.54))

min_x = data['x'].min()-buffer
max_x = data['x'].max()+buffer
min_y = data['y'].min()-buffer
max_y = data['y'].max()+buffer

# plot lima
plot_lima(min_x,max_x,min_y,max_y,axs)
 
# plot location of transect
plt.plot(data['x'],data['y'],color='magenta',linewidth=3) 

# adjust spacing
plt.subplots_adjust(top = 1, bottom = 0, right = 1, left = 0, 
            hspace = 0, wspace = 0.05)
plt.margins(0.1,0.1)
# save figure
plt.savefig(f'../figures/{name_transect}.png',bbox_inches='tight',
            pad_inches=0.01,dpi=300)
plt.show()

#%%
# compare to bedmachine and bedmap

# import bedmachine
bedmachine_path = '../data/BedMachineAntarctica-v3.nc'
bedmachine = rioxarray.open_rasterio(bedmachine_path)
# define interpolator
interpolator_bedmachine = RegularGridInterpolator((bedmachine.x.values,bedmachine.y.values),bedmachine.thickness.values[0,:,:].T,method='linear',bounds_error=False)

#%%
# import bedmap
bedmap_path = '../data/bedmap2_thickness.tif'
bedmap = rioxarray.open_rasterio(bedmap_path)
# define interpolator
interpolator_bedmap = RegularGridInterpolator((bedmap.x.values,bedmap.y.values),bedmap.values[0,:,:].T,method='linear',bounds_error=False)

#%%

data['bedmachine_thickness'] = [interpolator_bedmachine((x,y)) for x,y in data[['x','y']].values]

bedmachine_sel = bedmachine.sel(x=slice(data['x'].min()-buffer,data['x'].max()+buffer),
                                y=slice(data['y'].max()+buffer,data['y'].min()-buffer))
# plot 2d thickness of bedmachine
bedmachine_sel['thickness'].plot(cmap=custom_cmap,vmin=0,vmax=max_thick_plot)
plt.scatter(data['x'],data['y'],c=data['thickness'],cmap=custom_cmap,vmin=0,vmax=max_thick_plot)
plt.colorbar()
plt.title('compared to BEDMACHINE')
plt.show()


#%%

data['bedmap_thickness'] = [interpolator_bedmap((x,y)) for x,y in data[['x','y']].values]

bedmap_sel = bedmap.sel(x=slice(data['x'].min()-buffer,data['x'].max()+buffer),
                                y=slice(data['y'].max()+buffer,data['y'].min()-buffer))
# plot 2d thickness of bedmachine
bedmap_sel.plot(cmap=custom_cmap,vmin=0,vmax=max_thick_plot)
plt.scatter(data['x'],data['y'],c=data['thickness'],cmap=custom_cmap,vmin=0,vmax=max_thick_plot)
plt.colorbar()
plt.title('compared to BEDMAP')
plt.show()


#%%
plt.plot(data['dist_along_transect'],data['elev'],label='surface')
plt.plot(data['dist_along_transect'],data['elev']-data['thickness'],label='bedrock MALA')
plt.plot(data['dist_along_transect'],data['elev']-data['bedmachine_thickness'],label='bedrock bedmachine')
plt.plot(data['dist_along_transect'],data['elev']-data['bedmap_thickness'],label='bedrock bedmap')
plt.plot()
plt.xlabel('distance along transect (km)')
plt.ylabel('thickness (m)')
plt.legend()
plt.show()

#%%
# export data to specific folder
data.to_csv(f'../results/{name_transect}.csv',index=False)







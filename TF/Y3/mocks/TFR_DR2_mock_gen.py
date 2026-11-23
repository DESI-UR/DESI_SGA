#!/usr/bin/env python
# coding: utf-8

# # Generate a Mock Dataset
# 
# Generate a simulated TF dataset as follows:
# 
# * Merge the loa photometric + spectroscopic catalogs with the SGA2020 catalog.
# * Apply all photometric corrections used in the TF analysis.
# * Cross-match with one of the BGS mocks.
# * Apply photometric and morphological cuts used in the PV survey for late-type galaxies.
# * Generate mock rotational velocities using an inverted TFR best fit from the data.
# * Generate mock TFR distances. 

import os
import shutil
import h5py
import fitsio
import pickle
import healpy as hp
import pandas as pd
import numpy as np
import scipy as sp

from itertools import groupby

from csaps import csaps
from scipy.interpolate import PchipInterpolator, UnivariateSpline
from scipy.stats import binned_statistic
from scipy.odr import ODR, Model, RealData
from scipy.spatial import KDTree
from scipy.signal import fftconvolve

#- Global file path for PV analysis.
#  Set to the NERSC folder /global/cfs/cdirs/desi/science/td/pv by default.
#  Set it to something else if working offline.
pvpath = '/global/cfs/cdirs/desi/science/td/pv'
# pvpath = '/Users/sbenzvi/Documents/DESI/pv'
mockpath = os.path.join(pvpath, 'mocks')
tfmockpath = os.path.join(mockpath, 'DR2/TF_mocks/full_mocks')

from corner import corner
from hyperfit.linfit import LinFit
from hyperfit_v3 import MultiLinFit
from line_fits import hyperfit_line_multi

#- Path to TF_mocks: code for Blanton's k-corrections.
import sys
sys.path.append(tfmockpath)
import TF_photoCorrect as tfpc

from astropy import constants as const
from astropy import units as u
from astropy.io import fits
from astropy.table import Table
from astropy.cosmology import Planck18, FlatLambdaCDM, units
from astropy.coordinates import SkyCoord, Distance

from tqdm import tqdm
from glob import glob

from sklearn.covariance import EllipticEnvelope
from scipy.stats import chi2, norm

import matplotlib as mpl
import matplotlib.colors as colors
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

import logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

from argparse import ArgumentParser, ArgumentDefaultsHelpFormatter

# In[2]:


mpl.rc('font', size=11)


# In[3]:


#- Version info for mocks
tfr_version = 'v8a'
use_iron_mocks = False
use_loa_mocks = True
mock_version = 'v2.1'
mock_subversion = '3'

parser = ArgumentParser(description='TFR mock generation', formatter_class=ArgumentDefaultsHelpFormatter)
#parser.add_argument('mockfile')
parser.add_argument('-m', '--mock', dest='mock', type=int, choices=range(0, 25),
                    help='Mock number')
parser.add_argument('-r', '--realization', dest='realization', type=int, choices=range(0, 27),
                    help='Realization number')
parser.add_argument('-v', '--version', dest='version', default=f'{mock_version}.{mock_subversion}',
                    help='Mock version number')
args = parser.parse_args()

# ### Set up the Cosmology
# 
# Use a flat-$\Lambda$CDM fiducial cosmology with $H_0\equiv100$ km/s/Mpc and $\Omega_m=0.3151$.

# In[4]:


h = 1
cosmology = FlatLambdaCDM(H0=100*h, Om0=0.3151)


# ### Ellipse Fit Outlier Cut
# 
# Use this ellipse factor to decide where to define outliers in the TF sample. This is motivated by a $\chi^2$ search performed by Sara Moore using DR1 data.

# In[5]:


# ellipse_sigma = 2.86
ellipse_sigma = 5


# ### Utility Functions

# In[6]:


def downsample(mock: pd.DataFrame, size: int=100) -> pd.DataFrame:
    """Randomly downsample a mock catalog, without replacement, to some size.

    Parameters
    ----------
    mock: pandas.DataFrame
        Pandas table with a mock catalog.
    size: int
        Size of the final downsampled catalog.

    Returns
    -------
    newmock: pandas.DataFrame
        Downsampled Pandas table.
    """
    Nmock = len(mock)
    idx_downsample = np.random.choice(Nmock, size, replace=False)
    return mock.iloc[idx_downsample]

def profile_histogram(x, y, xbins, yerr=None, weights=None, median=False, weighted=False):
    """Compute a profile histogram from scattered data.

    Parameters
    ----------
    x : list or ndarray
        Ordinates (independent variable).
    y : list or ndarray
        Coordinates (dependent variable).
    xbins : list or ndarray
        Bin edges for the independent variable.
    yerr : list or ndarray
        Uncertainties on the dependent variable. Assumed independent.
    weights : list or ndarray
        If not None (and weighted=True), will use this instead of yerr to weight 
        the summary statistics.
    median : bool
        If true, compute median as central value; else, the (weighted) mean.
    weighted : bool
        Weight the summary statistics, either by the uncertainty in y or the 
        provided weights.

    Returns
    -------
    N : ndarray
        Unweighted counts per bin.
    h : ndarray
        Summary statistic (mean or median) of independent variable per bin.
    e : ndarray
        Uncertainty on the summary statistic per bin.
    """

    N = binned_statistic(x, y, bins=xbins, statistic='count').statistic

    if weighted:
        if (yerr is None) and (weights is None):
            raise ValueError('need to define either yerr or weights if using weighted fit.')

        if weights is None:
            # weight based on yerr
            w = 1/yerr**2
        else:
            w = weights
        W, H, E = binned_statistic(x, [w, w*y, w*y**2], bins=xbins, statistic='sum').statistic
        h = H/W
        e = 1/np.sqrt(W)
    else:
        mean, mean2 = binned_statistic(x, [y, y**2], bins=xbins, statistic='mean').statistic
        h = mean
        e = np.sqrt((mean2 - mean**2) / (N - 1))

    if median:
        h = binned_statistic(x, y, bins=xbins, statistic='median').statistic

    return N, h, e


# ## Current Y3 TFR Best Fit
# 
# TF Y3 best-fit parameters and covariances, corresponding to v3 of the TF Y3 catalog. This comes from the TFR calibration using redshift bins of width 0.005 from z=0.01 to z=0.10. We fit for 
# 
# $$
# M_r = a \log_{10}{\left(\frac{V_\mathrm{rot}}{V_0}\right)} + b_{i}
# $$
# 
# with intrinsic scatter $\sigma$ along the magnitude axis. 
# 
# The parameter vector includes the TFR slope $a$, bin intercepts $\{b_i\}$, and intrinsic scatter $\sigma$.

# In[7]:


tfrcatfile = os.path.join(pvpath, f'tfgalaxies/Y3/DESI-DR2_TF_pv_cat_{tfr_version}.fits')
tfrcat = Table.read(tfrcatfile)
tfr_params = fits.open(tfrcatfile)
#- Set minimum velocity uncertainty to 7 km/s.
# lowverr = tfrcat['V_0p4R26_ERR'] < 7.
# tfrcat['V_0p4R26_ERR'][lowverr] = 7.

tfrcat['logv_rot'] = np.log10(tfrcat['V_0p4R26'])
tfrcat['logv_rot_err'] = 0.434*tfrcat['V_0p4R26_ERR'] / tfrcat['V_0p4R26']


#- Added Aug 2026: cut the data to match the mocks, which only go out to z_cos=0.11
tfrcat = tfrcat[tfrcat['Z_DESI_CMB'] < 0.11]

tfrcat = tfrcat.to_pandas()


with open(os.path.join(pvpath, f'tfgalaxies/Y3/cov_ab_loa_jointTFR_ellipse_{tfr_version}.pickle'), 'rb') as tfr_file:
    cov_ab, tfr_samples, logV0, zmin, zmax, dz, zbins = pickle.load(tfr_file)

tf_par = np.median(tfr_samples, axis=1)
a, b, sigma = tf_par[0], tf_par[1:-1], tf_par[-1]



#- Read in the loa fullsweep and specprod catalogs.
sw_keys = ['targetid', 'survey', 'program', 'healpix', 'target_ra', 'target_dec',
           'z', 'zerr', 'zwarn', 'inbasiccuts', 'has_corrupt_phot',
           'mag_g', 'mag_r', 'mag_z',
           'mag_g_err', 'mag_r_err', 'mag_z_err',
           'morphtype', 'sersic', 'BA_ratio',
           'circ_radius', 'circ_radius_err', 'uncor_radius', 'SGA_id', 'radius_SB25']

loasweep = os.path.join(pvpath, 'redshift_data/Y3/loa_fullsweep_catalogue_z015.csv')
loa = pd.read_csv(loasweep, usecols=sw_keys)

#- Read in the spectroscopic production table generated by Caitlin Ross.
sp_keys = ['targetid', 'survey', 'program', 'healpix', 
           'deltachi2']

loaspec = os.path.join(pvpath, 'redshift_data/Y3/specprod_loa_healpix_z015.csv')
loasp = pd.read_csv(loaspec, usecols=sp_keys)

#- Cross-match the catalogs.
loa = pd.merge(loa, loasp, 
                left_on=['targetid', 'survey', 'program', 'healpix'],
                right_on=['targetid', 'survey', 'program', 'healpix'], how='inner')

#- Object selection from the spectro pipeline:
#  1. Valid SGA ID, which implicitly enforces a size selection.
#  2. Delta-chi2 > 25.
#  3. No redrock warnings.
select = (loa['SGA_id'] > 0) & \
         (loa['deltachi2'] >= 25) & \
         (loa['zwarn'] == 0)

loa = loa.drop(loa[~select].index)

#- Read the SGA catalog and match on SGA_ID.
#  This is needed to access R_26 and other quantities at the mag 26 isophote.
sgafile = '/global/cfs/cdirs/cosmo/data/sga/2020/SGA-2020.fits'
# sgafile = os.path.join(pvpath, 'redshift_data/Y3/SGA-2020.fits')
sgacat = Table.read(sgafile, 'ELLIPSE')
sgacat.rename_column('SGA_ID', 'SGA_id')
sgacat.rename_column('RA', 'SGA_ra')
sgacat.rename_column('DEC', 'SGA_dec')
sgacat = sgacat['SGA_ra', 'SGA_dec', 'SGA_id', 'BA', 'D26', 'G_MAG_SB26', 'G_MAG_SB26_ERR', 'R_MAG_SB26', 'R_MAG_SB26_ERR', 'Z_MAG_SB26', 'Z_MAG_SB26_ERR'].to_pandas()
sgacat = sgacat.drop(sgacat[sgacat['G_MAG_SB26'] < 0].index)
sgacat = sgacat.drop(sgacat[sgacat['R_MAG_SB26'] < 0].index)
sgacat = sgacat.drop(sgacat[sgacat['Z_MAG_SB26'] < 0].index)

loa = pd.merge(loa, sgacat, how='inner', on=['SGA_id'])


# In[14]:


#- Drop NaN
loa = loa.dropna()
# loa


# ### Keep only Galaxy Centers
# 
# The loa catalog may include some off-axis measurements of SGA galaxies that pass the spectroscopic cuts. Remove them with a cone-angle cut, comparing the SGA centers (from Tractor) to the target RA, Dec in DESI. The cut is
# 
# $$
# \frac{\angle(\mathbf{r}_\mathrm{SGA}, \mathbf{r}_\mathrm{fiber})}{D_{26}/2} < 0.1
# $$
# 
# See details in Kelly's [SGA selection notebook for loa](https://github.com/DESI-UR/DESI_SGA/blob/master/TF/Y3/v3/loa_rot_vel.ipynb).
# 
# Note that requiring a nonzero $m_{r,\mathrm{SB_{26}}}$ may remove all spectra not measured on galaxy centers, making this cut redundant.


coords_sga = SkyCoord(ra=loa['SGA_ra'], dec=loa['SGA_dec'], unit='degree')
coords_loa = SkyCoord(ra=loa['target_ra'], dec=loa['target_dec'], unit='degree')
sep2d = coords_loa.separation(coords_sga)
select = (2*sep2d.to_value('arcmin') / loa['D26']) < 0.1

loa = loa.drop(loa[~select].index)



# ## BGS Mock Catalog
# 
# Read in one of the mock catalog files and cross-match to loa.

#- There are 25 BGS mocks and (usually) 27 realizations per mock.
#  Pick one, it doesn't matter which.
if use_iron_mocks:
    mockfiles = sorted(glob(os.path.join(pvpath, f'mocks/BGS_base/{mock_version}/iron/BGS_PV_AbacusSummit_base*.hdf5')))
elif use_loa_mocks:
    # mockfiles = sorted(glob(os.path.join(pvpath, f'mocks/DR2/BGS_base/{mock_version}/loa/BGS_PV_AbacusSummit_base_*.hdf5')))
    mockfiles = sorted(glob(os.path.join(pvpath, f'mocks/DR2/BGS_loa/{mock_version}/loa/BGS_PV_AbacusSummit_spec_*.hdf5')))
else:
    mockfiles = sorted(glob(os.path.join(mockpath, f'DR2/BGS_base/{mock_version}/data/BGS_PV_AbacusSummit_base*.hdf5')))
n_mock = len(mockfiles)
# mockfile = mockfiles[np.random.randint(n_mock)]
# mockfile = mockfiles[0]

mockfile = os.path.join(pvpath, f'mocks/DR2/BGS_loa/{mock_version}/BGS_PV_AbacusSummit_spec_c000_ph{args.mock:03d}_r{args.realization:03d}.dat.hdf5')

print(f'Picked mock file {mockfile}.')

# In[18]:


#- Fill the catalog as a dictionary and convert to a Pandas table.
#  Here we follow the I/O from the FP generator (thanks Cullan).
mock = {}
with h5py.File(mockfile, 'r') as f:
    for key in f.keys():
        if key == 'vel':
            #- Pack the galaxy velocities into labeled vx, vy, vz
            mock['vx'] = f['vel'][:,0]
            mock['vy'] = f['vel'][:,1]
            mock['vz'] = f['vel'][:,2]
        else:
            mock[key] = f[key][()]

        # convert strings to unicode
        if key == 'survey' or key == 'program':
            mock[key] = mock[key].astype('U')

    #- Convert to a pandas table
    mock = pd.DataFrame.from_dict(mock)
    bgs_index = np.arange(len(mock))
    mock['BGS_INDEX'] = bgs_index

    #- Merge with loa on 4 keywords.
    #  NOTE: targetid, survey, program, and healpix are MISSING from the mocks in DR2/BGS_base/v2.0/data!
    if use_iron_mocks or use_loa_mocks:
        mock = mock.merge(loa, how='inner', on=['targetid', 'survey', 'program', 'healpix'])
    else:
        #- Cross-match on 3D position
        #  Q: use zcos from mock, or zobs?
        coords_mock = SkyCoord(ra=mock['ra'], dec=mock['dec'], distance=cosmology.comoving_distance(mock['zcos']), unit=['degree', 'degree', 'Mpc'])
        coords_loa = SkyCoord(ra=loa['target_ra'], dec=loa['target_dec'], distance=cosmology.comoving_distance(loa['z']), unit=['degree', 'degree', 'Mpc'])
        idx, sep, sep3d = coords_loa.match_to_catalog_3d(coords_mock)
        mock = pd.concat([mock.loc[idx].reset_index(drop=True), loa.reset_index(drop=True)], axis=1)



# ### Apply TF Selection Cuts to the Mocks
# 
# Here apply the late-type galaxy cuts defined in *Target Selection for the DESI Peculiar Velocity Survey*, C. Saulder+, MNRAS 525:1106, 2023. Note that several cuts are the complement of the early-type cuts for the FP sample.


mock_selection = {
    'initial catalog' : 0,
    'basic cuts' : 0,
    # '0.03 < z < 0.105' : 0,
    # 'b/a < cos(25°)' : 0,
    'morphtype' : 0,
    # 'NaN' : 0
}

#- Apply target selection
print(f'Size of cross-matched loa+mock catalog ..{len(mock):.>20d}')
mock_selection['initial catalog'] = len(mock)

#- Drop data that doesn't pass the photometric cuts
select = (mock['inbasiccuts'] == 0) | (mock['has_corrupt_phot'] == 1)
mock = mock.drop(mock[select].index)
mock_selection['basic cuts'] = len(mock)
print(f'Size after photometric cuts .........{len(mock):.>20d}')

#- Redshift range cut: remove?
# select = (mock['zobs'] > 0.03) & (mock['zobs'] <= 0.105)
# mock = mock[select]
# mock_selection['0.03 < z < 0.105'] = len(mock)
# print(f'Redshift selection: 0.03 < z < 0.105 {len(mock):.>20d}')

### July 2026: commenting this cut, because we find that large B/A objects exist in the data
###
# #- B/A ratio cut:
# select = mock['BA_ratio'] < np.cos(np.radians(25))
# mock = mock[select]
# mock_selection['b/a < cos(25°)'] = len(mock)
# print(f'Ratio b/a < cos(25 deg) .............{len(mock):.>20d}')

#- Morphology cuts:
select = (mock['morphtype'] == 'EXP') | ((mock['morphtype'] == 'SER') & (mock['sersic'] <= 2))
mock = mock[select]
mock_selection['morphtype'] = len(mock)
print(f'Morphology cuts: ....................{len(mock):.>20d}')

# #- Drop any rows with NaN
# mock = mock.dropna()
# mock_selection['NaN'] = len(mock)
# print(f'Drop NaN ............................{len(mock):.>20d}')


# ## Apply Dust and K-corrections
# 
# There are four photometric corrections that need to be applied.
# 
# 1. N vs. S imaging catalog photometric systematics.
# <!-- 2. $k$-corrections to $z=0.1$. -->
# 3. Global Milky Way dust corrections using the maps from Zhou+, 2024.
# 4. Per-galaxy internal dust corrections based on the galaxies' inclination angles.
# 
# The corrections, applied to the $r$-band magnitudes, are summed as
# 
# $$
# A_\mathrm{sys} + A_k + A_\mathrm{MW} + A_\mathrm{dust}
# $$

# ### Imaging Systematics

# In[26]:


#- Apply imaging survey systematics: compute photometric system (N or S)
#  Note that we need the RA,Dec of the *data*, not the mocks, because the corrections
#  are applied to the observed magnitudes from SGA (MAG_R_SB26, etc.).
c = SkyCoord(mock['target_ra'], mock['target_dec'], unit='degree')
isnorth = (c.galactic.b > 0) & (mock['target_dec'] > 32.375)
mock['photsys'] = 'S'
mock.loc[isnorth, 'photsys'] = 'N'

#- Adjust northern photometry to DECaLS
Asys, Asys_err = tfpc.BASS_corr(mock['photsys'])
mock['A_SYS'] = Asys
mock['A_SYS_ERR'] = Asys_err


# In[27]:


print(len(mock), len(mock.dropna()))
mock = mock.dropna()


# ### K Correction (we do not apply this correction)

# In[28]:


# #- This is based on the kcorrect package by Blanton (https://kcorrect.readthedocs.io/)
# #  Note that we need the RA,Dec of the *data*, not the mocks, because the corrections
# #  are applied to the observed magnitudes from SGA (MAG_R_SB26, etc.).
# select = mock['z'] > 0

# kc = tfpc.k_corr(mock['z'][select], 
#                 [mock['G_MAG_SB26'][select],     mock['R_MAG_SB26'][select],     mock['Z_MAG_SB26'][select]], 
#                 [mock['G_MAG_SB26_ERR'][select], mock['R_MAG_SB26_ERR'][select], mock['Z_MAG_SB26_ERR'][select]], 
#                 z_corr=0.1)

# Ak = np.zeros((len(mock), 3))
# Ak[select] = kc


# ### MW Dust Correction

# In[30]:


#- Compute MW dust corrections
#  Note that we need the RA,Dec of the *data*, not the mocks, because the corrections
#  are applied to the observed magnitudes from SGA (MAG_R_SB26, etc.).
dustmap = '/global/cfs/cdirs/desi/public/papers/mws/desi_dust/y2/v1/maps/desi_dust_gr_512.fits'
# dustmap = os.path.join(pvpath, 'redshift_data/Y3/desi_dust_gr_512.fits')
ebv = Table.read(dustmap)
Adust, Adust_err = tfpc.MW_dust(mock['target_ra'].values, mock['target_dec'].values, ebv)

#- Mask out NaNs
for i, band in enumerate('grz'):
    isnan_gal = np.isnan(Adust[i])
    if np.any(isnan_gal):
        logging.info(f'Removing NaN for MW dust correction, band {band}')
        Adust[i][isnan_gal] = 0
        Adust_err[i][isnan_gal] = 0


# #### Apply MW Dust and Imaging Systematics Corrections Prior to Internal Dust Correction

# In[31]:


#- Apply MW dust, k-corrections, and photometric systematic corrections to the data.
for i, band in enumerate('GRZ'):
    mock[f'{band}_MAG_SB26_tmp'] = mock[f'{band}_MAG_SB26'] - Adust[i] + Asys #+ Ak[:,i]
    mock[f'{band}_MAG_SB26_ERR_tmp'] = np.sqrt(mock[f'{band}_MAG_SB26_ERR']**2 + Adust_err[i]**2 + Asys_err**2)


# In[32]:


print(len(mock), len(mock.dropna()))
mock = mock.dropna()


# ### Internal Dust Correction 
# 
# Correct m_r for the internal galactic dust, assuming that as we look through higher inclinations we're viewing the galaxy through its dust lanes. Details in [this notebook by Kelly](https://github.com/DESI-UR/DESI_SGA/blob/master/TF/Y3/TF_loa_internal-dustCorr.ipynb).

# In[33]:


#- Kelly applies an empirical fit to the internal dust in each galaxy. Steps:
#   1. Apply "known" corrections (k-correction, MW dust).
#   2. Fit m_r_corr (corrected) vs spiral b/a
#   3. Zero out this linear dependence.

#- Set up a binned data set and perform the fit
m_bins = np.arange(10.75, 20, 0.25)
ba_bins = np.arange(0.1,1,0.1)
ba = 0.5*(ba_bins[1:] + ba_bins[:-1])
ba_err = 0.5*np.diff(ba_bins)

colors = { 'G':['Greens', 'tab:green'],
           'R':['Reds', 'tab:red'],
           'Z':['YlOrBr', 'tab:brown'] }
A_int_coeff = {}
A_int_coeff_err = {}

#- If true, downsample the mock to the size of the TFR catalog.
#  Then use this to compute the dust correction coefficients.
downsample_mock = True

#- To use B/A from Tractor: use "BA_ratio"
#  To use B/A from the SGA: use "BA"
ba_variable = 'BA' # 'BA_ratio'

for i, band in enumerate('GRZ'):
    print(i, band)

    if downsample_mock:
        Ntfr = len(tfrcat)
        magtab = downsample(mock[[ba_variable, f'{band}_MAG_SB26_tmp']], Ntfr)
    else:
        magtab = mock[[ba_variable, f'{band}_MAG_SB26_tmp']]
    print(len(magtab))

    m_median = np.median(magtab[f'{band}_MAG_SB26_tmp'])
    m_, _, _ = binned_statistic(magtab[ba_variable], magtab[f'{band}_MAG_SB26_tmp'], statistic='median', bins=ba_bins)
    n_bin, _, _ = binned_statistic(magtab[ba_variable], magtab[f'{band}_MAG_SB26_tmp'], statistic='count', bins=ba_bins)
    m_err, _, _ = binned_statistic(magtab[ba_variable], magtab[f'{band}_MAG_SB26_tmp'], statistic='std', bins=ba_bins)
    m_err /= np.sqrt(n_bin)
    print(m_err)

    linear_fit = lambda coeff, x: coeff[0]*x + coeff[1]
    model = Model(linear_fit)
    data = RealData(ba, m_ - m_median, sx=ba_err, sy=m_err)
    odr = ODR(data, model, beta0=[1, 1])

    result = odr.run()
    coeff = result.beta
    coeff_err = result.sd_beta
    A_int_coeff[band] = coeff
    A_int_coeff_err[band] = coeff_err

    print('Best fit:    ', coeff)
    print('uncertainty: ', coeff_err)


    #- Compute the internal dust correction
    A_int_band, A_int_err_band = tfpc.internal_dust(mock[ba_variable].values, coeff, coeff_err)

    #- Update the r-band magnitudes
    mock[f'{band}_MAG_SB26_CORR'] = mock[f'{band}_MAG_SB26_tmp'] - A_int_band
    mock[f'{band}_MAG_SB26_ERR_CORR'] = np.sqrt(mock[f'{band}_MAG_SB26_ERR_tmp']**2 + A_int_err_band**2)

    mock[f'A_INT_{band}'] = A_int_band
    mock[f'A_INT_ERR_{band}'] = A_int_err_band


print(len(mock), len(mock.dropna()))
mock = mock.dropna()


# ### Compare Mock and TFR Catalog Magnitudes
# 
# If the TFR catalog magnitudes are, on average, less bright than the mock magnitudes, shift and scale the mock distribution to match the data and their corresponding uncertainties.

def richardson_lucy_kernel_exact(p, q, iters=200):
    """
    Deconvolves q given the template p to find kernel k.
    Maintains strict normalization and handles zero bins safely.
    """
    p = p / p.sum()
    q = q / q.sum()

    # Initialize kernel uniformly
    k = np.ones_like(q) / len(q)
    p_flip = p[::-1]

    for _ in range(iters):
        # Forward model
        est = fftconvolve(p, k, mode='same')

        # Avoid division by zero only where q has data
        # If est is 0 but q is 0, ratio is 0. If est is 0 but q > 0, clip est.
        safe_est = np.where((est == 0) & (q > 0), 1e-15, est)
        ratio = np.where(q == 0, 0.0, q / safe_est)

        # Update step
        correction = fftconvolve(ratio, p_flip, mode='same')
        k *= correction

        # Re-normalize to keep it a valid PDF
        k_sum = k.sum()
        if k_sum > 0:
            k /= k_sum

    return k


rng = np.random.default_rng(42)

for band in ['G', 'R', 'Z']:
    err_col = f'{band}_MAG_SB26_ERR_CORR'
    mag_col = f'{band}_MAG_SB26_CORR'

    mock_var = mock[err_col]**2
    tfr_var = tfrcat[err_col]**2

    # 300 bins means 299 bin centers (sc)
    bins = np.linspace(
        min(mock_var.min(), tfr_var.min()),
        max(mock_var.max(), tfr_var.max()),
        300
    )
    sc = 0.5 * (bins[1:] + bins[:-1])
    bin_width = bins[1] - bins[0]

    p = np.histogram(mock_var, bins=bins)[0].astype(float)
    q = np.histogram(tfr_var, bins=bins)[0].astype(float)

    # Run high-accuracy deconvolution
    k = richardson_lucy_kernel_exact(p, q, iters=200)

    # --- PERFECT PHYSICAL COORDINATE ALIGNMENT ---
    mid_idx = len(k) // 2
    delta_var = (np.arange(len(k)) - mid_idx) * bin_width

    # Isolate positive changes in variance
    mask = delta_var >= 0
    delta_var_pos = delta_var[mask]

    # Remove tiny floating-point negative values from the kernel
    k_pos = np.clip(k[mask], 0.0, None)

    if k_pos.sum() == 0:
        raise ValueError(f"Extracted kernel for {band} has no positive variance components.")

    k_pos /= k_pos.sum()

    # Draw additional variance
    extra_var = rng.choice(delta_var_pos, size=len(mock), p=k_pos)

    # Save results
    mock[f'{err_col}_shifted'] = np.sqrt(mock_var + extra_var)
    mag_noise = rng.normal(0, np.sqrt(extra_var))
    mock[f'{mag_col}_shifted'] = mock[mag_col] + mag_noise


mock["R_MAG_SB26_CORR"] = mock["R_MAG_SB26_CORR_shifted"]
mock["G_MAG_SB26_CORR"] = mock["G_MAG_SB26_CORR_shifted"]
mock["Z_MAG_SB26_CORR"] = mock["Z_MAG_SB26_CORR_shifted"]

mock["R_MAG_SB26_ERR_CORR"] = mock["R_MAG_SB26_ERR_CORR_shifted"]
mock["G_MAG_SB26_ERR_CORR"] = mock["G_MAG_SB26_ERR_CORR_shifted"]
mock["Z_MAG_SB26_ERR_CORR"] = mock["Z_MAG_SB26_ERR_CORR_shifted"]

# ### Generate Absolute Magnitudes for TFR Fitting
# 
# Procedure:
# 1. Calculate $M_{r,\mathrm{cos}}$ using $z_\mathrm{cos}$ from the mocks. This explicitly excludes mock peculiar velocities.
# 1. Compute distance moduli $\mu$ for each *observed* redshift in the mocks, $z_\mathrm{obs}$.
# 1. Compute $M_{r,\mathrm{obs}}$ using $m_{r,\mathrm{SB26}}$ from cross-matched from data and the generated $\mu$.
# 1. Scatter $\log{V_\mathrm{rot}}$ by binning the Y3 data in magnitude ($M_{r,\mathrm{cos}}$), computing the $\log{v_\mathrm{rot}}$ CDF in each bin, and randomly sampling new values.

#- Shift the matched loa photometry from the loa redshift (z) to the cosmological redshift of the mock (zcos),
#  so that the apparent magnitudes include the mock peculiar velocities.
dmu_shift = cosmology.distmod(mock['zcos']).to_value('mag') - cosmology.distmod(mock['z']).to_value('mag')
mock['G_MAG_SB26_CORR'] = mock['G_MAG_SB26_CORR'] + dmu_shift
mock['R_MAG_SB26_CORR'] = mock['R_MAG_SB26_CORR'] + dmu_shift
mock['Z_MAG_SB26_CORR'] = mock['Z_MAG_SB26_CORR'] + dmu_shift

#- Use distmod with cosmological redshifts to compute a "true" absolute magnitude M_r(SB26).
#  Then compute a central value for rotational velocity using this "true" magnitude.

Mr_cos = mock['R_MAG_SB26_CORR'] - cosmology.distmod(mock['zcos']).to_value('mag')
Mg_cos = mock['G_MAG_SB26_CORR'] - cosmology.distmod(mock['zcos']).to_value('mag')
Mz_cos = mock['Z_MAG_SB26_CORR'] - cosmology.distmod(mock['zcos']).to_value('mag')

#- Compute an observed magnitude based on the PVs in the mock catalog.
mu_obs_mock = cosmology.distmod(mock['zobs']).to_value('mag')
mock['MU_OBS_MOCK'] = mu_obs_mock
Mr_obs_mock = (mock['R_MAG_SB26_CORR'] - mu_obs_mock).to_numpy()
Mr_obs_err_mock = mock['R_MAG_SB26_ERR_CORR'].to_numpy()

Mg_obs_mock = (mock['G_MAG_SB26_CORR'] - mu_obs_mock).to_numpy()
Mg_obs_err_mock = mock['G_MAG_SB26_ERR_CORR'].to_numpy()

Mz_obs_mock = (mock['Z_MAG_SB26_CORR'] - mu_obs_mock).to_numpy()
Mz_obs_err_mock = mock['Z_MAG_SB26_ERR_CORR'].to_numpy()

#- Bin R_ABSMAG_SB26. Merge any bins with < 50 datapoints, working from the ends of the magnitude range.
bins = np.arange(-26, -12 + 0.05, 0.05)
M_r_bins = [bins[0]]
for k in np.arange(1, len(bins)):
    select = (tfrcat['R_ABSMAG_SB26'] > M_r_bins[-1]) & (tfrcat['R_ABSMAG_SB26'] <= bins[k])    
    if np.sum(select) >= 50:
        M_r_bins.append(bins[k])
M_r_bins.append(bins[-1])
N_bins = len(M_r_bins)

# print(np.histogram(tfrcat['R_ABSMAG_SB26'], M_r_bins))

#- Loop through the magnitude bins and regenerate log(v_rot) by resampling the data.
#  Try to reduce resampling effects by using a smoothed version of the CDF of log(v_rot).
logvrot_mock = np.zeros_like(Mr_obs_mock)

use_weighted_fit = True

for k in tqdm(np.arange(0, N_bins-1)):
    # # TEST
    # if k > 5*N_bins//9:
    #     break

    M_r_min, M_r_max = M_r_bins[k], M_r_bins[k+1]

    #- Select TFR velocity data in this magnitude bin and compute the CDF of log(v_rot).
    i = (tfrcat['R_ABSMAG_SB26'] > M_r_min) & (tfrcat['R_ABSMAG_SB26'] <= M_r_max)
    logvrot_slice = tfrcat['logv_rot'][i].to_numpy()
    logvrot_err_slice = tfrcat['logv_rot_err'][i].to_numpy()

    if use_weighted_fit:
        #- Attempt to build a weighted CDF
        logvrot_bins = np.arange(1, 3.01, 0.01)
        logvrot_pdf_wt, logv_bins = np.histogram(logvrot_slice, bins=logvrot_bins, 
                                                 weights=np.ones_like(logvrot_err_slice)
                                                 # weights=1/logvrot_err_slice**2
                                                )
        logvrot_cdf = np.cumsum(logvrot_pdf_wt) / np.sum(logvrot_pdf_wt)

        logvrot_slice = 0.5*(logvrot_bins[1:] + logvrot_bins[:-1])

        #- Keep only the unique elements in the list
        idx = np.cumsum([len(list(g)) for k, g in groupby(logvrot_cdf)])[:-1]
        logvrot_cdf = logvrot_cdf[idx]
        logvrot_slice = logvrot_slice[idx]
        # print(logvrot_cdf.shape, logvrot_slice.shape)
    else:
        #- Default to the unweighted CDF
        logvrot_cdf = np.cumsum(logvrot_slice) / np.sum(logvrot_slice)

    #- Select mock data in this magnitude bin.
    j = (Mr_cos > M_r_min) & (Mr_cos <= M_r_max)
    # j = (Mr_obs_mock > M_r_min) & (Mr_obs_mock <= M_r_max)
    N_mock_slice = np.sum(j)
    un = np.random.uniform(size=N_mock_slice)
    logvrot_mock_slice = csaps(logvrot_cdf, np.sort(logvrot_slice), un).values
    logvrot_mock[j] = logvrot_mock_slice

    #- Apply a velocity cut of 10 to 1000 km/s.
    #  Regenerate any velocities that fall outside the valid range.
    #  Note that an intermediate variable is needed to manage the array slicing.
    bad_vrot = (logvrot_mock[j] < 1) | (logvrot_mock[j] > 3)
    while np.any(bad_vrot):
        N_regen = np.sum(bad_vrot)
        uni = np.random.uniform(size=N_regen)
        logvrot_mock_regen = logvrot_mock[j]
        logvrot_mock_regen[bad_vrot] = csaps(logvrot_cdf, np.sort(logvrot_slice), uni).values
        logvrot_mock[j] = logvrot_mock_regen
        bad_vrot = (logvrot_mock[j] < 1) | (logvrot_mock[j] > 3)

# - Finally, match mock values against the Y3 data to assign uncertainties on logvrot_mock and Mr_obs_mock.
#  Many ways to do this... here just copy the FP approach of grabbing the nearest neighbor in (log v, M_r)
#  from data and taking its uncertainty.
search_tree = KDTree(np.c_[tfrcat['logv_rot'], tfrcat['R_ABSMAG_SB26']])
search_tree.query([1.5, -20])
# _, idx = search_tree.query([[x, y] for (x,y) in zip(logvrot_mock, Mr_obs_mock)])
_, idx = search_tree.query([[x, y] for (x,y) in zip(logvrot_mock, Mr_cos)])


logvrot_err_mock = tfrcat['logv_rot_err'][idx].to_numpy()
Mr_obs_err_mock = mock['R_MAG_SB26_ERR_CORR'].to_numpy()


#  Re-scatter log(v_rot) so that the assigned uncertainties generate the scatter, as in the data.
#  The drawn values already contain the data's measurement scatter. In each magnitude bin, shrink each galaxy's
#  deviation from the bin mean by f = sqrt(1 - err^2/var_bin), removing on average its share of measurement noise,
#  then add new Gaussian noise with its assigned uncertainty. Regenerate any velocities outside 10-1000 km/s.
# for k in np.arange(0, N_bins-1):
#     M_r_min, M_r_max = M_r_bins[k], M_r_bins[k+1]

#     i = (tfrcat['R_ABSMAG_SB26'] > M_r_min) & (tfrcat['R_ABSMAG_SB26'] <= M_r_max)
#     j = ((Mr_cos > M_r_min) & (Mr_cos <= M_r_max)).to_numpy()
#     if np.sum(j) == 0 or np.sum(i) < 2:
#         continue

#     logvrot_mean = np.mean(tfrcat['logv_rot'][i])
#     logvrot_var = np.var(tfrcat['logv_rot'][i])

#     f = np.sqrt(np.clip(1 - logvrot_err_mock[j]**2 / logvrot_var, 0, 1))
#     logvrot_core = np.clip(logvrot_mean + f*(logvrot_mock[j] - logvrot_mean), 1, 3)
#     logvrot_mock_slice = logvrot_core + np.random.normal(0, logvrot_err_mock[j])

#     bad_vrot = (logvrot_mock_slice < 1) | (logvrot_mock_slice > 3)
#     while np.any(bad_vrot):
#         logvrot_mock_slice[bad_vrot] = logvrot_core[bad_vrot] + np.random.normal(0, logvrot_err_mock[j][bad_vrot])
#         bad_vrot = (logvrot_mock_slice < 1) | (logvrot_mock_slice > 3)

#     logvrot_mock[j] = logvrot_mock_slice

mock['LOGVROT_MOCK'] = logvrot_mock
mock['LOGVROT_ERR_MOCK'] = logvrot_err_mock

mock['R_ABSMAG_SB26_MOCK'] = Mr_obs_mock
mock['R_ABSMAG_SB26_ERR_MOCK'] = Mr_obs_err_mock
mock['R_ABSMAG_SB26_TRUE'] = Mr_cos

mock['G_ABSMAG_SB26_MOCK'] = Mg_obs_mock
mock['G_ABSMAG_SB26_ERR_MOCK'] = Mg_obs_err_mock
mock['G_ABSMAG_SB26_TRUE'] = Mg_cos

mock['Z_ABSMAG_SB26_MOCK'] = Mz_obs_mock
mock['Z_ABSMAG_SB26_ERR_MOCK'] = Mz_obs_err_mock
mock['Z_ABSMAG_SB26_TRUE'] = Mz_cos


# #### Apply Outlier Cuts
# 
# We define the main cosmology sample to be the objects that fall inside the best-fit ellipse of their respective redshift bins. We read in the best fit ellipse parameters from the DR2 data.


def ellipse_boolean(x, y, mean, cov, n_std=2):
    """
    Determine which points are outside of the ellipse defined by (mean, cov, n_std).

    Parameters
    ----------
    x, y : array-like
        Coordinates of points to test
    mean : array-like, shape (2,)
        Ellipse center
    cov : array-like, shape (2, 2)
        Ellipse covariance matrix
    n_std : float
        Number of standard deviations defining the ellipse

    Returns
    -------
    outlier_boolean : ndarray of bool
        True for points outside the ellipse
    """
    X = np.vstack([x, y]).T
    # mean = np.asarray(mean)
    # cov = np.asarray(cov)

    # Mahalanobis distance squared
    diff = X - mean
    inv_cov = np.linalg.inv(cov)
    mahal_sq = np.einsum('ij,jk,ik->i', diff, inv_cov, diff)

    boolean = mahal_sq > n_std**2
    return ~boolean

def mag_ellipse_boolean(z, x, y, ellipse_vals, n_std, absmag_cat):
    outlier_boolean = np.zeros(len(x), dtype=bool)
    ell_bins = np.arange(0.01, 0.1025, 0.005)
    zbin_indices = np.digitize(z, ell_bins, right=True)
    
    ##first bin and last bin
    for i in {0,len(ell_bins)}:
        bin_mask = (zbin_indices == i)
        mean = [ellipse_vals[i][0], ellipse_vals[i][1]]
        cov = [[ellipse_vals[i][2], ellipse_vals[i][3]],[ellipse_vals[i][4],ellipse_vals[i][5]]]
        # Outliers within each magnitude bun
        outlier_bin = ellipse_boolean(x[bin_mask], absmag_cat[bin_mask], mean, cov, n_std)
        # Write results back into global array
        outlier_boolean[bin_mask] = outlier_bin
        
    for i in range(1, len(ell_bins)):
    # for i in range(1, len(zbins)+1):
        bin_mask = (zbin_indices == i)

        mean = [ellipse_vals[i][0], ellipse_vals[i][1]]
        cov = [[ellipse_vals[i][2], ellipse_vals[i][3]],[ellipse_vals[i][4],ellipse_vals[i][5]]]

        # Outliers within each magnitude bun
        outlier_bin = ellipse_boolean(x[bin_mask], y[bin_mask], mean, cov, n_std)

        # Write results back into global array
        outlier_boolean[bin_mask] = outlier_bin
    return outlier_boolean

def plot_ellipse(mean, cov, ax, n_std=2.0, **kwargs):
    """
    Draw a confidence ellipse from mean and covariance.
    n_std=2 ~ 95% for 2D
    """
    eigvals, eigvecs = np.linalg.eigh(cov)
    order = eigvals.argsort()[::-1]
    eigvals, eigvecs = eigvals[order], eigvecs[:, order]

    angle = np.degrees(np.arctan2(*eigvecs[:,0][::-1]))

    width, height = 2 * n_std * np.sqrt(eigvals)

    ellipse = Ellipse(
        xy=mean,
        width=width,
        height=height,
        angle=angle,
        **kwargs
    )
    ax.add_patch(ellipse)


#### Read in the best-fit ellipse parameters
ellipse_params = Table.read(os.path.join(pvpath, 'tfgalaxies/Y3/TF_Y3_ellipse_fit_mr_0p01-0p1.fits'))


# #### Plot $M_{R,\mathrm{SB26}}$ for Mocks and TFR Data
# 
# Make a side-by-side comparison of the (downsampled) mock catalog and Y3 data.
# 
# Apply the quality cuts equally to both.

#- Plot Mr vs log(v_rot) for the various steps in the calculation.

# fig, axes = plt.subplots(1,2, figsize=(8,6), tight_layout=True, sharex=True, sharey=True)

Ntfr = len(tfrcat)
mock_downsample = downsample(mock, Ntfr)


idx_mock_good = mag_ellipse_boolean(mock_downsample['zobs'], mock_downsample['LOGVROT_MOCK'], mock_downsample['R_MAG_SB26_CORR'],
                                    ellipse_params, n_std=ellipse_sigma, absmag_cat=mock_downsample['R_ABSMAG_SB26_MOCK'])


# idx_tfr_goodv = alex_cuts_velocity(tfrcat, logv_name='logv_rot', distmod_name='MU_ZCMB')
# idx_tfr_notdwarf = alex_cuts_dwarf(tfrcat, rmag_name='R_MAG_SB26_CORR', distmod_name='MU_ZCMB')
# idx_tfr_good = idx_tfr_goodv & idx_tfr_notdwarf
idx_tfr_good = mag_ellipse_boolean(tfrcat['Z_DESI_CMB'], tfrcat['logv_rot'], tfrcat['R_MAG_SB26_CORR'],
                                   ellipse_params, n_std=ellipse_sigma, absmag_cat=tfrcat['R_ABSMAG_SB26'])



# #### Apply Quality Cuts to the Full Mock Sample


idx_mock_good = mag_ellipse_boolean(mock['zobs'], mock['LOGVROT_MOCK'], mock['R_MAG_SB26_CORR'],
                                    ellipse_params, n_std=ellipse_sigma, absmag_cat=mock['R_ABSMAG_SB26_MOCK'])

print(np.sum(idx_mock_good), len(mock))

# ### Fit the TFR and Compute Mock Distance Moduli
# 
# Fit $M_{r,\mathrm{obs,mock}}$ versus $\log{V_\mathrm{rot,mock}}$ to get a mock TFR.
# 
# Then compute the TF distance modulus as
# 
# $$
# \mu_\mathrm{mock} = m_{r,\mathrm{SB_{26}}} - M_{r,\mathrm{obs,mock}},
# $$
# 
# where the apparent magnitude is the quantity `R_MAG_SB26_CORR` used to compute magnitudes from the cosmological and observed redshift.

# #### Create a Synthetic Data Set for TFR Fitting

# In[53]:


mock_downsample = downsample(mock, Ntfr)

idx_mock_downsample_good = mag_ellipse_boolean(mock_downsample['zobs'], mock_downsample['LOGVROT_MOCK'], mock_downsample['R_MAG_SB26_CORR'],
                                    ellipse_params, n_std=ellipse_sigma, absmag_cat=mock_downsample['R_ABSMAG_SB26_MOCK'])

print(f'Nmock      = {len(mock_downsample):6d}\n'
      f'Nmock_cuts = {len(mock_downsample[idx_mock_downsample_good]):6d}\n'
      f'Ntfr       = {len(tfrcat):6d}\n'
      f'Ntfr_cuts  = {len(tfrcat[idx_tfr_good]):6d}\n'
      f'Ntfr_cal   = {np.sum(tfrcat["CAL"] == 1):6d}')


# In[54]:


zbin_idx = np.digitize(mock_downsample['zobs'], zbins, right=True)
for i in range(len(zbins) + 1):
    if i == 0:
        print(f'{i:2d}  z <= {zbins[i]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')
    elif i == len(zbins):
        print(f'{i:2d}  z > {zbins[i-1]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')
    else:
        print(f'{i:2d}  {zbins[i-1]:0.3f} < z <= {zbins[i]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')


# In[55]:


# Downsample the mock catalog to the size of the TFR calibration sample.
Ntfr_cal = np.sum(tfrcat['CAL'] == 1)

no_use = (zbin_idx == 0) | (zbin_idx == len(zbins))
mock_downsample = downsample(mock_downsample[idx_mock_downsample_good & ~no_use], size=Ntfr_cal)

zbin_idx = np.digitize(mock_downsample['zobs'], zbins, right=True)
for i in range(len(zbins) + 1):
    if i == 0:
        print(f'{i:2d}  z <= {zbins[i]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')
    elif i == len(zbins):
        print(f'{i:2d}  z > {zbins[i-1]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')
    else:
        print(f'{i:2d}  {zbins[i-1]:0.3f} < z <= {zbins[i]:0.3f}  {np.sum(zbin_idx == i):3d} galaxies')


# # In[56]:
# 
# 
# fig, axes = plt.subplots(1,2, figsize=(8,6), sharex=True, tight_layout=True)

# logV0 = 0

_zbin_ids = np.sort(np.unique(zbin_idx))
n_zbins = len(_zbin_ids)

# markers = 'sDv^<>'
# 
# colors = iter(plt.cm.viridis(np.linspace(0,1, n_zbins + 1)))

for j, _zbin_id in enumerate(_zbin_ids):
    select_zbin = np.isin(zbin_idx, _zbin_id)

    logv = mock_downsample['LOGVROT_MOCK'][select_zbin] #- logV0
    logv_err = mock_downsample['LOGVROT_ERR_MOCK'][select_zbin]

    mr26 = mock_downsample['R_MAG_SB26_CORR'][select_zbin]
    mr26_err = mock_downsample['R_MAG_SB26_ERR_CORR'][select_zbin]

    Mr26 = mock_downsample['R_ABSMAG_SB26_MOCK'][select_zbin]
    Mr26_err = mock_downsample['R_ABSMAG_SB26_ERR_MOCK'][select_zbin]

# #### Pack the Data and Fit with `MultiLinFit`

# In[57]:


bounds = [[-20, 0]]              # Bounds on a (slope)
bounds += n_zbins*[(-20, 20)]    # Bounds on b (intercepts: z-bins)
bounds += [(0,5)]                # Bounds on sigma

# logV0_mock = np.median(mock_downsample['LOGVROT_MOCK'])
# print(logV0_mock)
print(logV0)

datasets = [] # list of (2xN) arrays of the data
covs = []     # covariance of zero point and slope for each "cluster"

for j, _zbin_id in enumerate(_zbin_ids):
    select_zbin = np.isin(zbin_idx, _zbin_id)

    logv = mock_downsample['LOGVROT_MOCK'].to_numpy()[select_zbin] - logV0
    dlogv = mock_downsample['LOGVROT_ERR_MOCK'].to_numpy()[select_zbin]
    mr = mock_downsample['R_MAG_SB26_CORR'].to_numpy()[select_zbin]
    dmr = mock_downsample['R_MAG_SB26_ERR_CORR'].to_numpy()[select_zbin]

    N = len(logv)
    cov = np.empty((2, 2, N))
    for i in range(N):
        cov[:,:,i] = np.array([[dlogv[i]**2, 0.], [0., dmr[i]**2]])
    covs.append(cov)

    data = np.empty((2, N))
    data[0] = logv
    data[1] = mr
    datasets.append(data)

hf = MultiLinFit(datasets, covs, scatter=1)
pars, parscatter, lnpost = hf.optimize(bounds)


pars, parscatter


# #### Try the Fit using MCMC

## Use logV0 from data so we can directly compare the zero points
# Pack the calibration set into lists
logv, dlogv = [], []
mr, dmr = [], []
weights = []

# Loop over redshift bins
for j, _zbin_id in enumerate(_zbin_ids):
    select_zbin = np.isin(zbin_idx, _zbin_id)

    logv.append(mock_downsample['LOGVROT_MOCK'].to_numpy()[select_zbin] - logV0)
    dlogv.append(mock_downsample['LOGVROT_ERR_MOCK'].to_numpy()[select_zbin])
    mr.append(mock_downsample['R_MAG_SB26_CORR'].to_numpy()[select_zbin])
    dmr.append(mock_downsample['R_MAG_SB26_ERR_CORR'].to_numpy()[select_zbin])
    weights.append(np.ones_like(mock_downsample['LOGVROT_MOCK'][select_zbin]))


# In[60]:


# Number of redshift bins
bounds = [[-20, 0]]        # Bounds on a (slope)
bounds += n_zbins*[(-20, 20)]    # Bounds on b (intercepts: z-bins)
bounds += [(0,5)]          # Bounds on sigma

# logging.warning('Fit does not account for volume weights.')

results = hyperfit_line_multi(logv, mr, dlogv, dmr, bounds, weights=weights, scatter=1)

a_mcmc, b_mcmc, sigma_mcmc, cov_mcmc, mcmc_samples, hf = results
sigma_mcmc = sigma_mcmc.item()


# #### Plot the HyperFit Results

# In[61]:


m = len(logv)
values = np.median(mcmc_samples, axis=1)
sigmas = np.sqrt(np.diag(cov_mcmc))

multiple = 3.5

limits = []

for i in range(len(values)):
    limits.append([values[i] - multiple*sigmas[i], 
                   values[i] + multiple*sigmas[i]])


# #### Apply Velocity and Dwarf Identification to the Full Sample
idx_mock_good = mag_ellipse_boolean(mock['zobs'], mock['LOGVROT_MOCK'], mock['R_MAG_SB26_CORR'],
                                    ellipse_params, n_std=ellipse_sigma, absmag_cat=mock['R_ABSMAG_SB26_MOCK'])

mock['DWARF'] = np.zeros_like(mock['LOGVROT_MOCK'], dtype=bool)
mock.loc[~idx_mock_good, 'DWARF'] = True

mock['MAIN'] = np.zeros_like(mock['DWARF'], dtype=bool)
mock.loc[idx_mock_good, 'MAIN'] = True


len(mock), np.sum(mock['MAIN']) 


# In[74]:


# Identify zbins for all mock galaxies
zbin_idx = np.digitize(mock['zobs'], zbins, right=True)


# ### Compute TFR Distance Modulus
# 
# Using the "measured" apparent magnitude and the TFR-predicted absolute magnitude from the "calibration" above, compute the distance modulus:
# 
# $$
# \mu_\mathrm{TF} =  m_{r,\mathrm{SB_{26}}} - M_{r,\mathrm{TF}}.
# $$
# 
# Also compute the log distance ratio
# 
# $$
# \eta = \log{\left(\frac{D_z}{D_\mathrm{TFR}}\right)}
# $$

# In[75]:


#- Compute TF absolute magnitude and uncertainties using the MCMC from HyperFit.
#  Downsample the MCMC significantly for this quick calculation.

# Redshift bin centers:
zc = 0.5*dz + zbins[:-1]
mu_zc = cosmology.distmod(zc)

# Convert each redshift bin zero point to an abs mag
B_mcmc = b_mcmc - mu_zc.value

# Compute indices for intercepts.
# For galaxies outside the calibration range, assign them to the closest bin.
B_idx = zbin_idx - 1
B_idx[zbin_idx == 0] = 0
B_idx[zbin_idx == len(zbins)] = len(zbins) - 2

# Store mcmc variations for slopes and intercepts
idx = np.random.default_rng().choice(mcmc_samples.shape[1], size=1000, replace=False)
slopes = mcmc_samples[0, idx]
ZPs = mcmc_samples[1:-1, idx] - mu_zc[:,None].value

# Use the calibrated TFR to compute abs mag.
logV0_mock = np.median(mock['LOGVROT_MOCK'])
Mr_TF = a_mcmc * (mock['LOGVROT_MOCK'] - logV0) + B_mcmc[B_idx]

# Compute the uncertainty in TFR abs mag.
Mr_TF_err = np.zeros_like(Mr_TF)

V = 10**mock['LOGVROT_MOCK']
V_err = (1/0.434) * V * mock['LOGVROT_ERR_MOCK']

for i in tqdm(range(len(mock))):
    v_random = np.random.normal(V.iloc[i], V_err.iloc[i], size=1000)
    v_random_good = v_random[v_random > 0]
    logv_random = np.random.normal(mock['LOGVROT_MOCK'].iloc[i], mock['LOGVROT_ERR_MOCK'].iloc[i], size=1000)

    # Mr_stat = a_mcmc*(logv_random - logV0) + B_mcmc[B_idx[i]]
    # Mr_TF_err[i] = np.sqrt(np.nanstd(Mr_stat)**2 + sigma_mcmc**2)
    Ms = slopes[v_random > 0]*(np.log10(v_random_good) - logV0) + ZPs[B_idx[i],v_random > 0]
    Mr_TF_err[i] = np.sqrt(np.nanstd(Ms)**2 + sigma_mcmc**2)

# Mr_TF = a_mcmc * (logvrot_mock - logV0_mock) + b_mcmc
# a_sampled, b_sampled = mcmc_samples[0][::500], mcmc_samples[1][::500]
# Mr_TF_err = np.std(a_sampled * (logvrot_mock[:, np.newaxis] - logV0_mock) + b_sampled, axis=1)

mu_TF = mock['R_MAG_SB26_CORR'] - Mr_TF
mu_TF_err = np.sqrt(mock['R_ABSMAG_SB26_ERR_MOCK']**2 + Mr_TF_err**2)

mu_zcmb = cosmology.distmod(mock['zobs']).to_value('mag')
mu_zcos = cosmology.distmod(mock['zcos']).to_value('mag')

eta_true = 0.2 * (mu_zcmb - mu_zcos)
eta_mock = 0.2 * (mu_zcmb - mu_TF)
eta_err_mock = 0.2 * mu_TF_err

eta_true_comoving = np.log10(cosmology.comoving_distance(mock['zobs']) / cosmology.comoving_distance(mock['zcos']))
LightSpeed = const.c.to('km/s').value
pv_true = LightSpeed * (mock['zobs'] - mock['zcos']) / (1 + mock['zcos'])


# ## Write Output to FITS

{ 'a' : a_mcmc} | \
{ f'b{k+1}' : b_mcmc[k] for k in range(len(b_mcmc)) } | \
{ 'sigma' : sigma_mcmc } | \
{ 'ell_std' : ellipse_sigma }

outfile = os.path.join(pvpath, f'mocks/DR2/TF_mocks/full_mocks/{mock_version}.{mock_subversion}',
                       os.path.basename(mockfile).replace('.dat.hdf5', '.fits').replace('BGS_PV', 'TF').replace('spec', 'base'))
# outfile = os.path.join(pvpath, f'mocks/DR2/TF_test/scale5_Mr_shift/{mock_version}.{mock_subversion}',
#                        os.path.basename(mockfile).replace('.dat.hdf5', '.fits').replace('BGS_PV', 'TF').replace('spec', 'base'))


os.makedirs(os.path.dirname(outfile), exist_ok=True)

# outfile


# In[96]:


# hdr = fits.Header(dict(NTF=len(mock),
#                        a=a_mcmc,
#                        b=b_mcmc,
#                        sigma=sigma_mcmc,
#                        cov_aa=cov_mcmc[0][0],
#                        cov_ab=cov_mcmc[0][1],
#                        cov_as=cov_mcmc[0][2],
#                        cov_bb=cov_mcmc[1][1],
#                        cov_bs=cov_mcmc[1][2],
#                        cov_ss=cov_mcmc[2][2]))

hdr = fits.Header({ 'NTF' : len(mock) } | \
                  { 'a' : a_mcmc } | \
                  { f'b{k+1}' : b_mcmc[k] for k in range(len(b_mcmc)) } | \
                  { 'sigma' : sigma_mcmc} | \
                  { 'elpsstd' : ellipse_sigma } | \
                  { f'A_{band}' : A_int_coeff[band][0] for band in 'GRZ' } | \
                  { f'A_{band}_ERR' : A_int_coeff_err[band][0] for band in 'GRZ' } )      

col00 = fits.Column(name='BGS_INDEX',          format='D', array=mock['BGS_INDEX'].to_numpy())
col01 = fits.Column(name='RA',                 format='D', array=mock['ra'].to_numpy())
col02 = fits.Column(name='DEC',                format='D', array=mock['dec'].to_numpy())
col03 = fits.Column(name='ZOBS',               format='D', array=mock['zobs'].to_numpy())
col04 = fits.Column(name='ZCOS',               format='D', array=mock['zcos'].to_numpy())
col05 = fits.Column(name='vx',                 format='D', array=mock['vx'].to_numpy())
col06 = fits.Column(name='vy',                 format='D', array=mock['vy'].to_numpy())
col07 = fits.Column(name='vz',                 format='D', array=mock['vz'].to_numpy())
col08 = fits.Column(name='DWARF',              format='L', array=mock['DWARF'].to_numpy())
col09 = fits.Column(name='MAIN',               format='L', array=mock['MAIN'].to_numpy())
col10 = fits.Column(name='BA_RATIO',           format='D', array=mock[ba_variable].to_numpy())
col11 = fits.Column(name='PHOTSYS',            format='D', array=mock['A_SYS'].to_numpy())
col12 = fits.Column(name='PHOTSYS_ERR',        format='D', array=mock['A_SYS_ERR'].to_numpy())
col13 = fits.Column(name='A_INT_G',            format='D', array=mock['A_INT_G'].to_numpy())
col14 = fits.Column(name='A_INT_ERR_G',        format='D', array=mock['A_INT_ERR_G'].to_numpy())
col15 = fits.Column(name='A_INT_R',            format='D', array=mock['A_INT_R'].to_numpy())
col16 = fits.Column(name='A_INT_ERR_R',        format='D', array=mock['A_INT_ERR_R'].to_numpy())
col17 = fits.Column(name='A_INT_Z',            format='D', array=mock['A_INT_Z'].to_numpy())
col18 = fits.Column(name='A_INT_ERR_Z',        format='D', array=mock['A_INT_ERR_Z'].to_numpy())
col19 = fits.Column(name='LOGVROT',            format='D', array=mock['LOGVROT_MOCK'].to_numpy())
col20 = fits.Column(name='LOGVROT_ERR',        format='D', array=mock['LOGVROT_ERR_MOCK'].to_numpy())
col21 = fits.Column(name='G_MAG_SB26' ,        format='D', array=mock['G_MAG_SB26'].to_numpy())
col22 = fits.Column(name='G_MAG_SB26_ERR',     format='D', array=mock['G_MAG_SB26_ERR'].to_numpy())
col23 = fits.Column(name='R_MAG_SB26' ,        format='D', array=mock['R_MAG_SB26'].to_numpy())
col24 = fits.Column(name='R_MAG_SB26_ERR',     format='D', array=mock['R_MAG_SB26_ERR'].to_numpy())
col25 = fits.Column(name='Z_MAG_SB26' ,        format='D', array=mock['Z_MAG_SB26'].to_numpy())
col26 = fits.Column(name='Z_MAG_SB26_ERR',     format='D', array=mock['Z_MAG_SB26_ERR'].to_numpy())
col27 = fits.Column(name='G_ABSMAG_SB26' ,     format='D', array=mock['G_ABSMAG_SB26_MOCK'].to_numpy())
col28 = fits.Column(name='G_ABSMAG_SB26_ERR',  format='D', array=mock['G_ABSMAG_SB26_ERR_MOCK'].to_numpy())
col29 = fits.Column(name='G_ABSMAG_SB26_TRUE', format='D', array=mock['G_ABSMAG_SB26_TRUE'].to_numpy())
col30 = fits.Column(name='R_ABSMAG_SB26' ,     format='D', array=mock['R_ABSMAG_SB26_MOCK'].to_numpy())
col31 = fits.Column(name='R_ABSMAG_SB26_ERR',  format='D', array=mock['R_ABSMAG_SB26_ERR_MOCK'].to_numpy())
col32 = fits.Column(name='R_ABSMAG_SB26_TRUE', format='D', array=mock['R_ABSMAG_SB26_TRUE'].to_numpy())
col33 = fits.Column(name='Z_ABSMAG_SB26' ,     format='D', array=mock['Z_ABSMAG_SB26_MOCK'].to_numpy())
col34 = fits.Column(name='Z_ABSMAG_SB26_ERR',  format='D', array=mock['Z_ABSMAG_SB26_ERR_MOCK'].to_numpy())
col35 = fits.Column(name='Z_ABSMAG_SB26_TRUE', format='D', array=mock['Z_ABSMAG_SB26_TRUE'].to_numpy())
col36 = fits.Column(name='LOGDIST_TRUE',       format='D', array=eta_true_comoving)
col37 = fits.Column(name='LOGDIST_TRUE_DL',    format='D', array=eta_true)
col38 = fits.Column(name='LOGDIST',            format='D', array=eta_mock.to_numpy())
col39 = fits.Column(name='LOGDIST_ERR',        format='D', array=eta_err_mock.to_numpy())
col40 = fits.Column(name='PV_TRUE',            format='D', array=pv_true)
col41 = fits.Column(name='Y1_COMP',            format='D', array=mock['Y1_COMP'].to_numpy())
col42 = fits.Column(name='Y3_COMP',            format='D', array=mock['Y3_COMP'].to_numpy())
col43 = fits.Column(name='SGA_ID',             format='D', array=mock['SGA_ID'].to_numpy())

hdulist = fits.BinTableHDU.from_columns([col00, col01, col02, col03, col04, col05,
                                         col06, col07, col08, col09, col10,
                                         col11, col12, col13, col14, col15,
                                         col16, col17, col18, col19, col20,
                                         col21, col22, col23, col24, col25,
                                         col26, col27, col28, col29, col30,
                                         col31, col32, col33, col34, col35, col36,
                                         col37, col38, col39, col40, col41, col42, col43],
                                        header=hdr)
hdulist.writeto(outfile, overwrite=True)

shutil.chown(outfile, group='desi')

print(f'Output written to {outfile}')

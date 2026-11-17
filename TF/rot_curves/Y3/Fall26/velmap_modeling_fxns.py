import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u

def sin_i(ba, q0):
    """get inclination angle:
    Parameters
    -----------
    ba: axis ratio

    Returns
    -------
    sin of inclination angle
    """
    
    cos2 = (ba**2-q0**2)/(1-q0**2)
    if cos2 < 0:
        cos2 = 0
    return(np.sqrt(1-cos2))

def LOS_velocity(velocity, v_err, phi, BA):
    '''
    Calculate line-of-sight velocity from redshift
    or if you calculated this somewhere else and put it in your
    table you don't need this

    PARAMETERS
    ----------
    velocity: deprojected velocity in km/s
    v_err: uncertrainty
    phi: angle of fiber off axis in degreees
    BA: axis ratio

    RETURNS
    -------

    velocity and uncertainty in km/s
    '''
    
    inc = sin_i(BA, q0 = .2)

    cosphi = np.cos(np.radians(phi))
    
    deproj = inc * np.abs(cosphi)

    los_vel = velocity * deproj

    los_verr = v_err * deproj

    return los_vel, los_verr


def deproject(ra, dec, ra_cen, dec_cen, D26, BA):
    '''
    For a (ra, dec) coordinate, calculate r, theta in
    some coordinate system that doesn't require knowledge
    of the true position angle

    PARAMETERS
    ----------
    ra : right ascension in degrees
    dec : declination in degrees
    ra_cen : right ascension of center of galaxy in degrees
    ra_cen : declination of center of galaxy in degrees
    D26: SGA d26

    RETURNS
    -------
    r : distance in r/26
    theta: angular coordinate east of north in radians
    '''

    # calculate angular separation and position angle from center to fiber

    center_coords = SkyCoord(ra_cen, dec_cen, unit = u.degree)

    target_coords = SkyCoord(ra, dec, unit = u.degree)

    r = center_coords.separation(target_coords)

    # angle between center and fiber measured from vertical
    theta = center_coords.position_angle(target_coords)

    #adjust angular separation by inclination and get in units r26

    r_deproj = r / np.sqrt(1-sin_i(BA, q0=.2)**2)
    # np.sqrt(1-sin_i(BA, q0)**2)
    # sin_i(BA,q0)
    # * np.sqrt(1-sin_i(BA, q0)**2)

    r26 = D26/120 # units deg

    r_norm = r_deproj.value/r26 #unit r/r26

    return r_norm, theta

def v_tanh(r, vmax, rturn):
    '''
    calculates ROTATIONAL velocity at r using the hyperbolic tangent
    velocity model

    PARAMETERS
    ----------
    r : distance in r/26
    vmax : max velocity in km/s
    rturn : radius where velocity plateaus in r/26

    RETURNS
    -------
    v : velocity in km/s
    '''
    
    v_tanh = (vmax) * np.tanh(r/rturn)

    return v_tanh

def model_vel_map(params, ra, dec, D26, BA):
    '''
    create model LOS velocity map using tanh velocity model and given
    parameters

    PARAMETERS
    ----------
    params : list of parameters for fit
        ra_cen, dec_cen, PA, v_max, r_turn, vsys
    ra : right ascension in deg
    dec :  declination in deg
    D26 : d26 in arcmin
    BA : axis ratio

    RETURNS
    -------
    v_model : array of LOS velocities at ra, dec from model
    '''

    ra_cen, dec_cen, PA, v_max, r_turn, vsys = params
    
    # get ra, dec as distance in coord sys of galaxy
    # r, theta = deproject(....)
    r, theta = deproject(ra, dec, ra_cen, dec_cen, D26, BA)
    
    # create rotational velocity model in galaxy coordinate sys
    # using the deprojected radius r
    # rot_vel = v_tanh(r, ....)
    rot_vel = v_tanh(r, v_max, r_turn)

    # angle of fiber off major axis
    psi = PA - theta.value

    # using the rotation velocity model, use PA and inclination to
    # turn this into the LOS velocity model
    # v_model = ....
    v_model = vsys + rot_vel * sin_i(BA, q0 = .2) * np.cos(psi)

    return v_model


def chi2(params, ra, dec, v_data, v_err, D26, BA):
    '''
    chi2 fit
    Params
    ------
    params: ra_cen, dec_cen, PA, v_max, r_turn, vsys
    ra: RA of fiber
    dec: DEC of fiber
    v_data: rotational velocity from table
    v_err: rotational velocity error from table
    D26: D26 of galaxy
    BA: axis ratio of galaxy
    '''
    ra_cen, dec_cen, PA, v_max, r_turn, vsys = params
    
    # r, ang_offa = deproject(.....)

    # call the model_vel_map function here
    v_model = model_vel_map(params, ra, dec, D26, BA)

    return np.sum(((v_data-v_model)/v_err)**2)    # now this is comparing los velocity model to los velocity data


def chi2_reduced(chi2, num_data, num_params):
    """ Calculate reduced chi2
    Parameters
    ----------
    chi 2: chi 2 value

    num_data: number of data points

    num_params: number of parameters

    Output
    -----------
    Reduced chi2 value (chi 2 / (number of data points - number of free parameters))
    """
    dof = num_data - num_params
    return chi2/dof
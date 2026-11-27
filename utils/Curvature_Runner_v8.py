# Copyright 2020-2022 Anthony Rogers.  All rights reserved.
# Released under the Apache 2.0 license.
#
# Attribution: refactored into library functions (v6, March-May 2026) with
# the help of Claude, an AI assistant made by Anthropic, using the model
# Claude Sonnet 4.6 (model ID: claude-sonnet-4-6), working in Claude Code.
# The v7 changes (November 2026: full scalar temperature in plasma beta,
# gyroradius computed with q directly, FPI data gaps masked as NaN instead
# of linearly interpolated) and the v8 changes (November 2026: selectable
# output groups, electric field, electron v_perp, current density, HDF5
# output) were made with the model Claude Opus 5.5 (model ID:
# claude-opus-5-5).  Design decisions were reviewed and approved by the user.
"""
Curvature_Runner_v8
===================
Compute magnetic curvature and related plasma quantities at the MMS
tetrahedron mesocenter, and write a chosen subset of them to HDF5 and/or CSV.

Output groups
-------------
Pick what a run writes with ``--outputs`` (comma-separated).  ``core`` is
always written.  Groups that are not requested are not loaded or computed,
so e.g. EDP data is only fetched when ``efield`` is asked for.

    group          columns                                            default
    -------------  -------------------------------------------------  -------
    core           Rc(km), |curve|, Curvature_X/Y/Z(GSM),             always
                   b_x/b_y/b_z, |B|, sanity_flags
    curvature_err  error_Kx/Ky/Kz, error_Rc, error_|curve|,           yes
                   error_r/b_ratio
    div            div(B), error_div(B)                               yes
    gyro           R_gi(km), R_ge(km)                                 yes
    beta           beta_i, beta_e, beta_total                         yes
    density        n_i, n_e                                           yes
    v_perp_i       |v_perp_i|(km/s), v_perp_x/y/z                     yes
    curl_b         curlB_x/y/z, error_curlx/y/z, J_par,               no
                   J_perp_x/y/z, |J_perp|
    v_perp_e       |v_perp_e|(km/s), v_perp_e_x/y/z                   no
    efield         E_x, E_y, E_z                                      no
    temperature    T_par_i, T_perp_i, T_par_e, T_perp_e               no
    position       X_GSM(Re), Y_GSM(Re), Z_GSM(Re), R(Re), MLT(h)     no

    ``--outputs default`` (the default) is every group marked "yes";
    ``--outputs all`` is everything.  Mix freely: ``default,efield,curl_b``.
    ``--no-errors`` drops every error_* column and skips the uncertainty
    calculation (the slowest step, and the only one that needs DEFERR).

Units and coordinates
---------------------
    Curvature (1/km), b, curlB: GSM.   curlB in nT/km.
    J = curl(B)/mu_0 in nA/m^2 (1 nT/km = 795.8 nA/m^2), GSM;
        J_par = J . b_hat (signed), J_perp = J - J_par b_hat.
    v_perp_i, v_perp_e (km/s) and E (mV/m): GSE.
    T_par / T_perp (eV): FPI temppara / tempperp (each probe's moments are
        split about that probe's own B), averaged over the tetrahedron.
    Position: tetrahedron barycenter (mesocenter) from the FGM GSM
        positions, in Earth radii (1 Re = 6371.2 km); R = |r|.  MLT (hours)
        is 12 + atan2(y_SM, x_SM) * 12/pi of the averaged MEC SM position,
        interpolated from MEC's 30 s cadence.
    b_x/b_y/b_z are the tetrahedron average of the unit vector B/|B|; b_hat
        used for parallel/perpendicular splits is that average renormalised.
    E is the EDP DCE field (fast survey for srvy runs, burst for brst);
        samples with EDP quality < EDP_MIN_QUALITY are dropped, the four
        spacecraft are averaged, and it is bin-averaged (or interpolated, if
        coarser than FGM) onto the FGM time grid.
    All FPI- and EDP-derived columns are NaN across data gaps (see
    interp_gapped) and wherever any spacecraft lacks data.

File formats
------------
``--format hdf`` (default), ``csv`` or ``both``.  HDF5 files are written by
pandas/PyTables in 'table' format, key ``'curvature'``, blosc:lz4
compression, data columns as float32 (``--hdf-float64`` keeps float64; the
Time index is always float64 Unix seconds).  A month of survey data is
roughly 1/7 the size of the CSV.  Run parameters and units are stored with
the table (see "run_info" below).

Loading the output in a Python / IPython session
------------------------------------------------
    import pandas as pd

    # whole file (Time index in Unix seconds, as for the CSV)
    df = pd.read_hdf('CurveGSM_2017-06-01--2017-07-01_v8.h5', 'curvature')

    # only a time window -- reads just those rows, fast even for a month
    import datetime as dt
    t0 = dt.datetime(2017, 6, 15, 1, 30, tzinfo=dt.timezone.utc).timestamp()
    t1 = dt.datetime(2017, 6, 15, 2, 30, tzinfo=dt.timezone.utc).timestamp()
    df = pd.read_hdf(path, 'curvature', where='index >= t0 & index <= t1')
    #   (where= can refer to local variables like t0/t1; it cannot contain
    #    arithmetic such as 'index > 1.5e9 + 10')

    # only some columns
    df = pd.read_hdf(path, 'curvature', columns=['Rc(km)', 'beta_i', 'b_x'])

    # what's in the file and how it was made
    with pd.HDFStore(path, 'r') as store:
        print(store.get_storer('curvature').attrs.run_info)

    # or use the helper in this module (CSV or HDF5, optional window/columns)
    from mms_curvature.utils.Curvature_Runner_v8 import load_output
    df = load_output(path, start='2017-06-15T01:30', stop='2017-06-15T02:30')

    # convert float32 columns back to float64 if a calculation needs it
    df = df.astype('float64')

Both mms_event_plot and combine_runner accept .h5 paths directly.

Command line
------------
    cd ~/op_code
    python3 -m mms_curvature.utils.Curvature_Runner_v8 -y \
        --start 2017-06-01 --stop 2017-07-01 --outputs default,efield
    python3 -m mms_curvature.utils.Curvature_Runner_v8 --list-outputs

Requires PyTables (``tables``) for HDF5 output.
"""

import argparse
import copy
import datetime as _dt
import os
import time
import numpy as np
import pandas as pd
from mms_curvature.mms_curvature import mms_Grad, mms_Curvature, mms_CurlB, mms_DivB
from mms_curvature.mms.mms_load_data_shims import mms_load_fgm, mms_load_fpi, mms_load_ancillary, mms_load_edp, mms_load_mec


# FPI-derived quantities are set to NaN wherever interpolation would bridge a
# gap longer than FPI_GAP_FACTOR times the source's median sample spacing
# (fast survey: 3 x 4.5 s = 13.5 s, so one dropped sample is still
# interpolated, two or more are not).
FPI_GAP_FACTOR = 3.0


def interp_gapped(x_new, x, y, gap_factor=None):
    '''
    Drop-in replacement for np.interp(x_new, x, y) that returns NaN instead
    of bridging data gaps.

    A point in x_new is NaN when the two source samples bracketing it are
    more than max_gap = gap_factor * median(diff(x)) apart, or when it lies
    more than one median spacing outside [x[0], x[-1]].  Points that land
    exactly on a source sample keep that sample's value.  NaN in y
    propagates as in np.interp.

    inputs:
    x_new:      times to interpolate onto
    x, y:       source times (sorted) and values, as for np.interp
    gap_factor: multiple of the median spacing treated as a gap
                (default FPI_GAP_FACTOR)

    outputs:
    y_new:      float array aligned with x_new
    '''
    if gap_factor is None:
        gap_factor = FPI_GAP_FACTOR
    x_new = np.asarray(x_new, dtype=float)
    x = np.asarray(x, dtype=float)
    y_new = np.interp(x_new, x, y).astype(float)
    if x.size < 2:
        y_new[:] = np.nan
        return y_new
    dt = np.median(np.diff(x))
    max_gap = gap_factor * dt
    hi = np.clip(np.searchsorted(x, x_new), 0, x.size - 1)
    lo = np.clip(hi - 1, 0, x.size - 1)
    exact = x[hi] == x_new
    bridged = (x[hi] - x[lo]) > max_gap
    outside = (x_new < x[0] - dt) | (x_new > x[-1] + dt)
    y_new[(bridged & ~exact) | outside] = np.nan
    return y_new


def mesoGyroradius(fpidata, fpirate, t_master=None, bmag=None):
    '''
    Calculates the average gyroradius in the tetrahedron, assumed to be
    representative of the gyroradius at the mesocenter.  Uses FPI data.

    inputs:
    fpidata:    dict of pre-loaded FPI moments data as returned by load_fpi_data
    fpirate:    FPI data rate string ('fast' or 'brst'), as returned by load_fpi_data
    t_master:   Time series for the magnetic field data, assumed from
                mms_curvature.Curvature
    bmag:       |B| aligned with t_master.  Assumed from mms_curvature.Curvature

    outputs:
    (r_i, r_e) -- 2-element structure aligned with t_master time series where:
        r_i:        average gyroradius of ions (assumed protons) in meters
        r_e:        average gyroradius of electrons in meters
    '''

    me = 9.1094e-31     # electron mass in kilograms
    mp = 1.6726e-27     # proton mass in kg; used as proxy for all ions
    q  = 1.602177e-19   # elementary charge in Coulombs

    # Extract time and T_perp for probes 1-3 (always present)
    ion_times  = []
    ion_tperp  = []
    elec_times = []
    elec_tperp = []
    for probe in ['1', '2', '3']:
        ion_times.append(fpidata['mms' + probe + '_dis_tempperp_' + fpirate]['x'])
        ion_tperp.append(fpidata['mms' + probe + '_dis_tempperp_' + fpirate]['y'])
        elec_times.append(fpidata['mms' + probe + '_des_tempperp_' + fpirate]['x'])
        elec_tperp.append(fpidata['mms' + probe + '_des_tempperp_' + fpirate]['y'])

    mitime = ion_times[0]   # master ion time (mms1)
    metime = elec_times[0]  # master electron time (mms1)

    # Interpolate probes 2 and 3 onto mms1 time grid
    for i in range(1, 3):
        ion_tperp[i]  = interp_gapped(mitime, ion_times[i],  ion_tperp[i])
        elec_tperp[i] = interp_gapped(metime, elec_times[i], elec_tperp[i])

    # Include mms4 if it was successfully loaded
    if 'mms4_dis_tempperp_' + fpirate in fpidata:
        ion_tperp4  = interp_gapped(mitime, fpidata['mms4_dis_tempperp_' + fpirate]['x'],
                                         fpidata['mms4_dis_tempperp_' + fpirate]['y'])
        tiperp = np.average([ion_tperp[0],  ion_tperp[1],  ion_tperp[2],  ion_tperp4],  axis=0)
    else:
        tiperp = np.average([ion_tperp[0],  ion_tperp[1],  ion_tperp[2]],  axis=0)
    if 'mms4_des_tempperp_' + fpirate in fpidata:
        elec_tperp4 = interp_gapped(metime, fpidata['mms4_des_tempperp_' + fpirate]['x'],
                                          fpidata['mms4_des_tempperp_' + fpirate]['y'])
        teperp = np.average([elec_tperp[0], elec_tperp[1], elec_tperp[2], elec_tperp4], axis=0)
    else:
        teperp = np.average([elec_tperp[0], elec_tperp[1], elec_tperp[2]], axis=0)

    # Interpolate averaged T_perp to t_master and calculate gyroradii.
    # Assumes tperp in eV and bmag in nT; result is in meters.
    tiperp_m = interp_gapped(t_master, mitime, tiperp)
    teperp_m = interp_gapped(t_master, metime, teperp)

    # r = sqrt(2 m k_B T_perp) / (q B); with T in eV, k_B*T [J] = T * q
    r_i = np.sqrt(2 * mp * q * tiperp_m) / (q * bmag * 1e-9)
    r_e = np.sqrt(2 * me * q * teperp_m) / (q * bmag * 1e-9)

    return (r_i, r_e)


def calc_plasma_beta(fpidata, fpirate, t_master, Bmag_0):
    '''
    Calculate ion, electron, and total plasma beta averaged across the
    MMS tetrahedron, using pre-loaded FPI moments and FGM field magnitude.

    Beta is the ratio of plasma thermal pressure to magnetic pressure:
        beta = (n * k_B * T) / (B^2 / 2*mu_0)

    T is the full scalar temperature, T = (T_para + 2*T_perp) / 3, built
    per probe from the FPI temppara / tempperp moments (eV) before
    averaging.  Density and temperature are averaged across all available
    probes; mms4 is included automatically if present in fpidata.

    FPI data gaps on any probe (see interp_gapped / FPI_GAP_FACTOR) give
    NaN rather than a straight-line interpolation across the gap.

    inputs:
    fpidata:    dict of pre-loaded FPI moments data as returned by load_fpi_data
    fpirate:    FPI data rate string ('fast' or 'brst'), as returned by load_fpi_data
    t_master:   master time series aligned with Bmag_0 (from calc_nominal)
    Bmag_0:     mean |B| in nT aligned with t_master (from calc_nominal)

    outputs:
    (beta_i, beta_e, beta_total, ni, ne) -- arrays aligned with t_master
    '''
    mu0 = 4 * np.pi * 1e-7   # permeability of free space (H/m)
    q   = 1.602177e-19        # elementary charge (C)

    def _probe_average(species):
        '''
        Return (times, n_avg, T_avg) for species 'dis' or 'des': density and
        scalar temperature for each available probe interpolated onto the
        mms1 time grid, then averaged across probes.
        '''
        probes = ['1', '2', '3']
        if 'mms4_' + species + '_numberdensity_' + fpirate in fpidata:
            probes.append('4')
        master_t = fpidata['mms1_' + species + '_numberdensity_' + fpirate]['x']
        n_list = []
        t_list = []
        for p in probes:
            pref = 'mms' + p + '_' + species + '_'
            n_var  = fpidata[pref + 'numberdensity_' + fpirate]
            tpar   = fpidata[pref + 'temppara_'      + fpirate]
            tperp  = fpidata[pref + 'tempperp_'      + fpirate]
            n_list.append(interp_gapped(master_t, n_var['x'], n_var['y']))
            tpar_i  = interp_gapped(master_t, tpar['x'],  tpar['y'])
            tperp_i = interp_gapped(master_t, tperp['x'], tperp['y'])
            t_list.append((tpar_i + 2 * tperp_i) / 3)
        return master_t, np.average(n_list, axis=0), np.average(t_list, axis=0)

    mi_t, ni_avg, ti_avg = _probe_average('dis')   # cm^-3, eV
    me_t, ne_avg, te_avg = _probe_average('des')   # cm^-3, eV

    # Interpolate averaged quantities to t_master
    ni = interp_gapped(t_master, mi_t, ni_avg)
    ti = interp_gapped(t_master, mi_t, ti_avg)
    ne = interp_gapped(t_master, me_t, ne_avg)
    te = interp_gapped(t_master, me_t, te_avg)

    # Magnetic pressure (Pa): B in nT -> SI
    P_mag = (Bmag_0 * 1e-9)**2 / (2 * mu0)

    # Plasma pressure (Pa): n in cm^-3 -> SI, T in eV -> J
    P_ion  = (ni * 1e6) * (ti * q)
    P_elec = (ne * 1e6) * (te * q)

    beta_i     = P_ion  / P_mag
    beta_e     = P_elec / P_mag
    beta_total = (P_ion + P_elec) / P_mag

    return beta_i, beta_e, beta_total, ni, ne


def calc_temperatures(fpidata, fpirate, t_master):
    '''
    Parallel and perpendicular temperatures for ions and electrons,
    averaged across the MMS tetrahedron.

    inputs:
    fpidata:    dict of pre-loaded FPI moments as returned by load_fpi_data
    fpirate:    FPI data rate string ('fast' or 'brst')
    t_master:   master time series (from calc_nominal)

    outputs:
    dict {'T_par_i', 'T_perp_i', 'T_par_e', 'T_perp_e': (n,) arrays}, eV,
    aligned with t_master; NaN where any probe's FPI data has a gap.
    '''
    out = {}
    for species, tag in (('dis', 'i'), ('des', 'e')):
        probes = ['1', '2', '3']
        if 'mms4_' + species + '_temppara_' + fpirate in fpidata:
            probes.append('4')
        master_t = fpidata['mms1_' + species + '_temppara_' + fpirate]['x']
        for comp, name in (('temppara', 'T_par_'), ('tempperp', 'T_perp_')):
            vals = [interp_gapped(master_t, fpidata['mms' + p + '_' + species + '_' + comp + '_' + fpirate]['x'],
                                  fpidata['mms' + p + '_' + species + '_' + comp + '_' + fpirate]['y'])
                    for p in probes]
            out[name + tag] = interp_gapped(t_master, master_t, np.average(vals, axis=0))
    return out


R_EARTH_KM = 6371.2


def load_mec_sm(trange, no_update=False):
    '''
    Load MEC spacecraft positions in SM (km) for all probes, survey rate.
    Probes that fail to load are dropped with a message.

    outputs:
    dict {probe: (times, r_sm (n, 3) km)}
    '''
    mec = {}
    for probe in ['1', '2', '3', '4']:
        try:
            data, _ = mms_load_mec(trange=trange, probe=probe, data_rate='srvy', level='l2',
                                   datatype='ephts04d', varformat=r'.*_mec_r_sm$',
                                   time_clip=True, no_update=no_update)
            v = data['mms' + probe + '_mec_r_sm']
        except Exception as exc:
            print(f'Error loading mms{probe} MEC data ({exc}).  Dropping mms{probe} from MLT.')
            continue
        mec[probe] = (np.asarray(v['x'], dtype=float), np.asarray(v['y'], dtype=float)[:, 0:3])
    if not mec:
        raise RuntimeError('No MEC data could be loaded for any probe.')
    return mec


def calc_position(rm_0, t_master, mec_sm):
    '''
    Mesocenter position in Earth radii and magnetic local time.

    inputs:
    rm_0:       (n, 3) tetrahedron barycenter, km GSM (from calc_nominal)
    t_master:   master time series
    mec_sm:     dict from load_mec_sm

    outputs:
    dict {'X_GSM(Re)', 'Y_GSM(Re)', 'Z_GSM(Re)', 'R(Re)', 'MLT(h)': (n,) arrays}
    '''
    r = np.asarray(rm_0, dtype=float)[:, 0:3] / R_EARTH_KM
    sm = np.average([np.stack([interp_gapped(t_master, t, xyz[:, d]) for d in range(3)], axis=1)
                     for t, xyz in mec_sm.values()], axis=0)
    mlt = np.mod(12.0 + np.degrees(np.arctan2(sm[:, 1], sm[:, 0])) / 15.0, 24.0)
    return {'X_GSM(Re)': r[:, 0], 'Y_GSM(Re)': r[:, 1], 'Z_GSM(Re)': r[:, 2],
            'R(Re)': np.linalg.norm(r, axis=1), 'MLT(h)': mlt}


def unit_vectors(v):
    '''Normalise an (n, 3) array of vectors row-wise (NaN rows stay NaN).'''
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v, axis=1)[:, np.newaxis]


def calc_perp_velocity(fpidata, fpirate, t_master, b_hat, species='dis'):
    '''
    Bulk velocity component perpendicular to B for ions or electrons,
    averaged across the MMS tetrahedron.

        v_perp = v - (v . b_hat) b_hat

    inputs:
    fpidata:    dict of pre-loaded FPI moments as returned by load_fpi_data
    fpirate:    FPI data rate string ('fast' or 'brst')
    t_master:   master time series (from calc_nominal)
    b_hat:      (n, 3) B direction in GSE aligned with t_master; it is
                renormalised here, so an average of unit vectors is fine
    species:    'dis' (ions) or 'des' (electrons)

    outputs:
    (v_perp_mag, v_perp) -- |v_perp| (n,) and v_perp (n, 3), km/s, GSE.
    NaN where any probe's FPI data has a gap (see interp_gapped).
    '''
    probes = ['1', '2', '3']
    if 'mms4_' + species + '_bulkv_gse_' + fpirate in fpidata:
        probes.append('4')
    master_t = fpidata['mms1_' + species + '_bulkv_gse_' + fpirate]['x']

    v_vals = []
    for p in probes:
        var = fpidata['mms' + p + '_' + species + '_bulkv_gse_' + fpirate]
        v_vals.append(np.stack([interp_gapped(master_t, var['x'], var['y'][:, dim])
                                for dim in range(3)], axis=1))
    v_avg = np.average(v_vals, axis=0)          # (n_fpi, 3), km/s

    v_master = np.stack([interp_gapped(t_master, master_t, v_avg[:, dim])
                         for dim in range(3)], axis=1)

    b_hat = unit_vectors(b_hat)
    v_dot_b = np.sum(v_master * b_hat, axis=1)
    v_perp = v_master - v_dot_b[:, np.newaxis] * b_hat
    return np.linalg.norm(v_perp, axis=1), v_perp


def calc_current_density(curl_0, bm_0):
    '''
    Current density from curl(B) via Ampere's law (displacement current
    neglected), split into parts parallel and perpendicular to B.

        J = curl(B) / mu_0,   J_par = J . b_hat,   J_perp = J - J_par b_hat

    inputs:
    curl_0: (n, 3) curl of B in nT/km, GSM (from calc_nominal)
    bm_0:   (n, 3) mean unit vector of B, GSM (renormalised here)

    outputs:
    (J, J_par, J_perp) in nA/m^2: (n, 3), (n,), (n, 3)
    '''
    mu0 = 4 * np.pi * 1e-7
    # nT/km -> T/m is 1e-12; A/m^2 -> nA/m^2 is 1e9
    J = np.asarray(curl_0, dtype=float) * (1e-12 / mu0) * 1e9
    b_hat = unit_vectors(bm_0)
    J_par = np.sum(J * b_hat, axis=1)
    J_perp = J - J_par[:, np.newaxis] * b_hat
    return J, J_par, J_perp


def bin_average(t_new, t, y):
    '''
    Average samples (t, y) into bins centred on t_new, each one median
    t_new spacing wide.  For downsampling a faster series (e.g. 32 S/s EDP
    onto 16 S/s FGM) without aliasing.  NaN samples are ignored; bins with
    no valid samples are NaN, so data gaps stay gaps.

    inputs:
    t_new:  (m,) bin centres (sorted)
    t:      (n,) sample times (sorted)
    y:      (n,) or (n, k) sample values

    outputs:
    (m,) or (m, k) array of bin means
    '''
    t_new = np.asarray(t_new, dtype=float)
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    one_d = y.ndim == 1
    if one_d:
        y = y[:, np.newaxis]
    half = 0.5 * np.median(np.diff(t_new))
    i0 = np.searchsorted(t, t_new - half, side='left')
    i1 = np.searchsorted(t, t_new + half, side='left')
    good = np.isfinite(y)
    csum = np.vstack([np.zeros((1, y.shape[1])), np.cumsum(np.where(good, y, 0.0), axis=0)])
    ccnt = np.vstack([np.zeros((1, y.shape[1])), np.cumsum(good, axis=0)])
    sums = csum[i1] - csum[i0]
    cnts = ccnt[i1] - ccnt[i0]
    with np.errstate(invalid='ignore', divide='ignore'):
        out = np.where(cnts > 0, sums / cnts, np.nan)
    return out[:, 0] if one_d else out


def resample_to_master(t_master, t, y):
    '''
    Put (t, y) onto t_master: bin_average when the source is sampled faster
    than t_master, otherwise interp_gapped.  y may be (n,) or (n, k).
    '''
    y = np.asarray(y, dtype=float)
    if np.median(np.diff(t)) < np.median(np.diff(t_master)):
        return bin_average(t_master, t, y)
    if y.ndim == 1:
        return interp_gapped(t_master, t, y)
    return np.stack([interp_gapped(t_master, t, y[:, k]) for k in range(y.shape[1])], axis=1)


def calc_efield(edpdata, t_master):
    '''
    Tetrahedron-averaged electric field on t_master.

    inputs:
    edpdata:    dict {probe: (times, E)} from load_edp_data; E is (n, 3)
                mV/m GSE with low-quality samples already set to NaN
    t_master:   master time series (from calc_nominal)

    outputs:
    E (len(t_master), 3), mV/m, GSE.  NaN wherever any loaded probe has no
    valid EDP data in that bin (gaps, bad quality).
    '''
    per_probe = [resample_to_master(t_master, t, E) for t, E in edpdata.values()]
    return np.average(per_probe, axis=0)


def generate_filename(trange, prefix, suffix, ext=''):
    '''
    Generate a sane output filename from trange, prefix, and suffix.

    inputs:
    trange:     2-element list of start/end time strings
    prefix:     path and filename prefix string ('~' is expanded)
    suffix:     filename suffix string (before the extension)
    ext:        extension to append, e.g. '.csv' or '.h5' (default: none)

    outputs:
    filename:   full output filename string
    '''
    if len(trange[0]) > 10 or len(trange[1]) > 10:
        name = (prefix
                + trange[0][:10] + "_" + trange[0][11:13] + trange[0][14:16]
                + "--"
                + trange[1][:10] + "_" + trange[1][11:13] + trange[1][14:16]
                + suffix)
    else:
        name = prefix + trange[0][:10] + "--" + trange[1][:10] + suffix
    return os.path.expanduser(name) + ext


def load_fgm_data(trange, data_rate, num_probes=4, no_update=False):
    '''
    Load FGM position and magnetic field data for all probes.

    inputs:
    trange:     2-element list of start/end time strings
    data_rate:  'srvy' or 'brst'
    num_probes: number of MMS probes to load (default 4)
    no_update:  if True, use only locally cached files (default False)

    outputs:
    (pos_times, b_times, pos_values, b_values) -- each a list of length
    num_probes containing the time and value arrays for each probe
    '''
    fgmdata = mms_load_fgm(trange=trange, probe=['1', '2', '3', '4'], data_rate=data_rate, time_clip=True, no_update=no_update)[0]
    pos_times  = [None] * num_probes
    b_times    = [None] * num_probes
    pos_values = [None] * num_probes
    b_values   = [None] * num_probes
    gse_values = [None] * num_probes
    for probe in range(num_probes):
        key = 'mms' + str(probe + 1) + '_fgm_'
        pos_times[probe]    = np.copy(fgmdata[key + 'r_gsm_' + data_rate + '_l2']['x'])
        b_times[probe]      = np.copy(fgmdata[key + 'b_gsm_' + data_rate + '_l2']['x'])
        pos_values[probe]   = np.copy(fgmdata[key + 'r_gsm_' + data_rate + '_l2']['y'])
        b_values[probe]     = np.copy(fgmdata[key + 'b_gsm_' + data_rate + '_l2']['y'])
        gse_values[probe]   = np.copy(fgmdata[key + 'b_gse_' + data_rate + '_l2']['y'])


    return pos_times, b_times, pos_values, b_values, gse_values


def load_fpi_data(trange, data_rate, level='l2', no_update=False):
    '''
    Load FPI moments (dis-moms, des-moms) for all probes.  Probes 1-3 are
    always loaded; probe 4 is attempted and silently dropped on failure.

    inputs:
    trange:     2-element list of start/end time strings
    data_rate:  'srvy' or 'brst'
    level:      data level (default 'l2')
    no_update:  if True, use only locally cached files (default False)

    outputs:
    (fpidata, fpirate) where:
        fpidata:    merged dict of all successfully loaded FPI variables
        fpirate:    FPI data rate string used ('fast' or 'brst')
    '''
    fpirate = 'fast' if data_rate == 'srvy' else data_rate
    fpidata = {}
    for probe in ['1', '2', '3']:
        data, _ = mms_load_fpi(trange=trange, probe=probe, data_rate=fpirate, level=level,
                               datatype=['dis-moms', 'des-moms'], time_clip=True, no_update=no_update)
        fpidata.update(data)
    try:
        data4, _ = mms_load_fpi(trange=trange, probe='4', data_rate=fpirate, level=level,
                                datatype=['dis-moms', 'des-moms'], time_clip=True, no_update=no_update)
        fpidata.update(data4)
    except:
        print('Error loading mms4 FPI data.  Will drop mms4 from this dataset.')
    return fpidata, fpirate


# EDP samples below this quality flag are dropped (3 good, 2 ok / use with
# caution, 1 bad, 0 no data).  Fast-survey DCE is almost entirely quality 2.
EDP_MIN_QUALITY = 2


def load_edp_data(trange, data_rate, level='l2', no_update=False, min_quality=None):
    '''
    Load EDP DCE electric field (GSE) and its quality flag for all probes.
    Probes that fail to load are dropped with a message.

    inputs:
    trange:      2-element list of start/end time strings
    data_rate:   'srvy' (uses EDP 'fast') or 'brst'
    level:       data level (default 'l2')
    no_update:   if True, use only locally cached files (default False)
    min_quality: samples with quality below this are set to NaN
                 (default EDP_MIN_QUALITY)

    outputs:
    edpdata:     dict {probe: (times, E)}, E (n, 3) float64 mV/m GSE
    '''
    if min_quality is None:
        min_quality = EDP_MIN_QUALITY
    edprate = 'fast' if data_rate == 'srvy' else data_rate
    edpdata = {}
    for probe in ['1', '2', '3', '4']:
        try:
            data, _ = mms_load_edp(trange=trange, probe=probe, data_rate=edprate, level=level,
                                   datatype='dce', varformat=r'.*_edp_(dce_gse|quality)_.*',
                                   get_support_data=True, time_clip=True, no_update=no_update)
            e = data['mms' + probe + '_edp_dce_gse_' + edprate + '_' + level]
            q = data['mms' + probe + '_edp_quality_' + edprate + '_' + level]
        except Exception as exc:
            print(f'Error loading mms{probe} EDP data ({exc}).  Dropping mms{probe} from E.')
            continue
        E = np.array(e['y'], dtype=float)
        qual = np.interp(e['x'], q['x'], np.asarray(q['y'], dtype=float))
        E[qual < min_quality] = np.nan
        edpdata[probe] = (np.asarray(e['x'], dtype=float), E)
    if not edpdata:
        raise RuntimeError('No EDP data could be loaded for any probe.')
    return edpdata


def load_positional_uncertainty(trange, num_probes, t_master, no_update=False):
    '''
    Load DEFERR ancillary positional uncertainty data and interpolate onto
    t_master -- the authoritative time grid produced by calc_nominal --
    following the same component-wise np.interp approach used by mms_Grad_RV
    for magnetic field data.  Each probe's DEFERR array is interpolated
    directly without first converting the per-probe list to a numpy array,
    avoiding inhomogeneous-shape failures when probes have different numbers
    of DEFERR time points.

    inputs:
    trange:     2-element list of start/end time strings
    num_probes: number of MMS probes
    t_master:   master time array as returned by calc_nominal
    no_update:  if True, use only locally cached files (default False)

    outputs:
    outRerr:    array of shape (num_probes, len(t_master), 4) with positional
                uncertainty in kilometers, aligned with t_master
    '''
    deferr_in = mms_load_ancillary(probe=['1', '2', '3', '4'], anc_product='deferr', trange=trange, time_clip=True, no_update=no_update)
    Rerr_arr = [None] * num_probes
    for probe in range(1, num_probes + 1):
        Rerr_arr[probe - 1] = deferr_in[0]["MMS" + str(probe) + "_DEFERR"].to_numpy()

    # Interpolate each probe's DEFERR component-wise directly onto t_master.
    # Rerr_arr[bird] is kept as a list of per-probe arrays to avoid the
    # inhomogeneous-shape issue that arises from np.asarray() when probe
    # DEFERR arrays have differing lengths.
    outRerr = np.ndarray((num_probes, len(t_master), 4))
    for bird in range(num_probes):
        for dim in range(4):
            outRerr[bird, :, dim] = np.interp(t_master, Rerr_arr[bird][:, 0], Rerr_arr[bird][:, dim])

    # Convert positional uncertainty from meters to kilometers
    return 1e-3 * outRerr


def calc_nominal(pos_times, pos_values, b_times, b_values):
    '''
    Calculate nominal (zero-uncertainty) gradient, curvature, curl, and
    divergence products.

    inputs:
    pos_times:  list of position time arrays (one per probe)
    pos_values: list of position value arrays (one per probe)
    b_times:    list of magnetic field time arrays (one per probe)
    b_values:   list of magnetic field value arrays (one per probe)

    outputs:
    (grad_0n, grad_0f, bm_0, Bmag_0, rm_0, t_master, curve_0, curl_0, div_0, sanity_flags)
        grad_0n:      gradient of normalized B
        grad_0f:      gradient of full (unnormalized) B
        bm_0:         mean normalized B vector
        Bmag_0:       mean |B|
        rm_0:         mesocenter position
        t_master:     master time series
        curve_0:      curvature vector
        curl_0:       curl of B
        div_0:        divergence of B
        sanity_flags: int8 array (N,); bitwise OR of flags from both mms_Grad calls.
                      0=all checks passed, 1=divB failed, 2=curlB failed, 3=both failed.
    '''
    grad_0n, bm_0, Bmag_0, rm_0, t_master, flags_n = mms_Grad(
        postimes=pos_times, posvalues=pos_values, magtimes=b_times, magvalues=b_values,
        normalize=True, return_flags=True)
    _out_f = mms_Grad(
        postimes=pos_times, posvalues=pos_values, magtimes=b_times, magvalues=b_values,
        normalize=False, return_flags=True)
    grad_0f  = _out_f[0]
    flags_f  = _out_f[-1]
    sanity_flags = flags_n | flags_f
    curve_0 = mms_Curvature(grad_0n, bm_0)
    curl_0  = mms_CurlB(grad_0f)
    div_0   = mms_DivB(grad_0f)
    return grad_0n, grad_0f, bm_0, Bmag_0, rm_0, t_master, curve_0, curl_0, div_0, sanity_flags


def calc_positional_uncertainty(pos_times, pos_values, b_times, b_values, outRerr,
                                t_master, grad_0n, grad_0f, curve_0, curl_0, div_0):
    '''
    Compute squared uncertainty contributions from positional errors (DEFERR).
    Each probe's position is perturbed by +/- its uncertainty in each spatial
    dimension and the resulting change in each product is accumulated.

    outRerr is assumed to be aligned with t_master (as returned by
    load_positional_uncertainty).  pos_values are resampled to t_master
    before perturbations are applied so that all arrays share a common grid.

    inputs:
    pos_times:  list of position time arrays (one per probe)
    pos_values: list of nominal position value arrays (one per probe)
    b_times:    list of magnetic field time arrays (one per probe)
    b_values:   list of magnetic field value arrays (one per probe)
    outRerr:    positional uncertainty array (num_probes, len(t_master), 4) in km
    t_master:   master time array from calc_nominal
    grad_0n:    nominal gradient of normalized B
    grad_0f:    nominal gradient of full B
    curve_0:    nominal curvature vector
    curl_0:     nominal curl of B
    div_0:      nominal divergence of B

    outputs:
    (r_uncertainty_grad_n, r_uncertainty_curve, r_uncertainty_grad_f,
     r_uncertainty_curl, r_uncertainty_div) -- summed squared deviations for
     each product due to positional uncertainty
    '''
    num_probes = len(pos_values)
    r_uncertainty_grad_n = np.zeros_like(grad_0n)
    r_uncertainty_curve  = np.zeros_like(curve_0)
    r_uncertainty_grad_f = np.zeros_like(grad_0f)
    r_uncertainty_curl   = np.zeros_like(curl_0)
    r_uncertainty_div    = np.zeros_like(div_0)

    # Resample each probe's position to t_master so it is consistent with outRerr
    master_pos_times = [t_master] * num_probes
    pos_on_master = [np.zeros((len(t_master), 3)) for _ in range(num_probes)]
    for probe in range(num_probes):
        for dim in range(3):
            pos_on_master[probe][:, dim] = np.interp(t_master, pos_times[probe], pos_values[probe][:, dim])

    tpos = copy.deepcopy(pos_on_master)
    for probe in range(num_probes):
        for spatial_dim in range(3):
            for sign in [-1, 1]:
                tpos[probe][:, spatial_dim] = np.add(
                    pos_on_master[probe][:, spatial_dim],
                    np.multiply(outRerr[probe, :, spatial_dim + 1], sign))

                grad_in, bm_i = mms_Grad(postimes=master_pos_times, posvalues=tpos, magtimes=b_times, magvalues=b_values, normalize=True)[:2]
                grad_if = mms_Grad(postimes=master_pos_times, posvalues=tpos, magtimes=b_times, magvalues=b_values, normalize=False)[0]
                curve_i = mms_Curvature(grad_in, bm_i)
                curl_i  = mms_CurlB(grad_if)
                div_i   = mms_DivB(grad_if)

                r_uncertainty_grad_n = np.add(np.power(np.subtract(grad_in, grad_0n), 2), r_uncertainty_grad_n)
                r_uncertainty_curve  = np.add(np.power(np.subtract(curve_i, curve_0), 2), r_uncertainty_curve)
                r_uncertainty_grad_f = np.add(np.power(np.subtract(grad_if, grad_0f), 2), r_uncertainty_grad_f)
                r_uncertainty_curl   = np.add(np.power(np.subtract(curl_i,  curl_0),  2), r_uncertainty_curl)
                r_uncertainty_div    = np.add(np.power(np.subtract(div_i,   div_0),   2), r_uncertainty_div)

                tpos = copy.deepcopy(pos_on_master)

    return r_uncertainty_grad_n, r_uncertainty_curve, r_uncertainty_grad_f, r_uncertainty_curl, r_uncertainty_div


def calc_magnetometer_uncertainty(pos_times, pos_values, b_times, b_values,
                                  grad_0n, grad_0f, curve_0, curl_0, div_0,
                                  mag_uncertainty=0.1):
    '''
    Compute squared uncertainty contributions from magnetometer measurement
    errors.  Each probe's B field is perturbed by +/- mag_uncertainty in each
    spatial dimension and the resulting change in each product is accumulated.

    inputs:
    pos_times:       list of position time arrays (one per probe)
    pos_values:      list of position value arrays (one per probe)
    b_times:         list of magnetic field time arrays (one per probe)
    b_values:        list of nominal magnetic field value arrays (one per probe)
    grad_0n:         nominal gradient of normalized B
    grad_0f:         nominal gradient of full B
    curve_0:         nominal curvature vector
    curl_0:          nominal curl of B
    div_0:           nominal divergence of B
    mag_uncertainty: magnetometer measurement uncertainty in nT (default 0.1)

    outputs:
    (b_uncertainty_grad_n, b_uncertainty_curve, b_uncertainty_grad_f,
     b_uncertainty_curl, b_uncertainty_div) -- summed squared deviations for
     each product due to magnetometer uncertainty
    '''
    num_probes = len(b_values)
    b_uncertainty_grad_n = np.zeros_like(grad_0n)
    b_uncertainty_curve  = np.zeros_like(curve_0)
    b_uncertainty_grad_f = np.zeros_like(grad_0f)
    b_uncertainty_curl   = np.zeros_like(curl_0)
    b_uncertainty_div    = np.zeros_like(div_0)

    tb = copy.deepcopy(b_values)
    for probe in range(num_probes):
        for spatial_dim in range(3):
            for delta in [-mag_uncertainty, mag_uncertainty]:
                tb[probe][:, spatial_dim] = np.add(b_values[probe][:, spatial_dim], delta)

                grad_in, bm_i = mms_Grad(postimes=pos_times, posvalues=pos_values, magtimes=b_times, magvalues=tb, normalize=True)[:2]
                grad_if = mms_Grad(postimes=pos_times, posvalues=pos_values, magtimes=b_times, magvalues=tb, normalize=False)[0]
                curve_i = mms_Curvature(grad_in, bm_i)
                curl_i  = mms_CurlB(grad_if)
                div_i   = mms_DivB(grad_if)

                b_uncertainty_grad_n = np.add(np.power(np.subtract(grad_in, grad_0n), 2), b_uncertainty_grad_n)
                b_uncertainty_curve  = np.add(np.power(np.subtract(curve_i, curve_0), 2), b_uncertainty_curve)
                b_uncertainty_grad_f = np.add(np.power(np.subtract(grad_if, grad_0f), 2), b_uncertainty_grad_f)
                b_uncertainty_curl   = np.add(np.power(np.subtract(curl_i,  curl_0),  2), b_uncertainty_curl)
                b_uncertainty_div    = np.add(np.power(np.subtract(div_i,   div_0),   2), b_uncertainty_div)

                tb = copy.deepcopy(b_values)

    return b_uncertainty_grad_n, b_uncertainty_curve, b_uncertainty_grad_f, b_uncertainty_curl, b_uncertainty_div


def combine_uncertainties(r_uncertainty_grad_n, r_uncertainty_curve, r_uncertainty_grad_f,
                          r_uncertainty_curl, r_uncertainty_div,
                          b_uncertainty_grad_n, b_uncertainty_curve, b_uncertainty_grad_f,
                          b_uncertainty_curl, b_uncertainty_div):
    '''
    Combine positional and magnetometer squared uncertainties into total
    RSS uncertainty estimates for each product.

    inputs:
    r_uncertainty_*: squared positional uncertainty arrays from calc_positional_uncertainty
    b_uncertainty_*: squared magnetometer uncertainty arrays from calc_magnetometer_uncertainty

    outputs:
    (sum_uncertainty_grad_n, sum_uncertainty_grad_f, sum_uncertainty_curve,
     sum_uncertainty_curl, sum_uncertainty_div, uncertainty_rb_ratio_n)
    '''
    sum_uncertainty_grad_n = np.sqrt(np.add(r_uncertainty_grad_n, b_uncertainty_grad_n))
    sum_uncertainty_grad_f = np.sqrt(np.add(r_uncertainty_grad_f, b_uncertainty_grad_f))
    sum_uncertainty_curve  = np.sqrt(np.add(r_uncertainty_curve,  b_uncertainty_curve))
    sum_uncertainty_curl   = np.sqrt(np.add(r_uncertainty_curl,   b_uncertainty_curl))
    sum_uncertainty_div    = np.sqrt(np.add(r_uncertainty_div,    b_uncertainty_div))
    uncertainty_rb_ratio_n = np.divide(
        np.linalg.norm(r_uncertainty_grad_n, axis=(1, 2)),
        np.linalg.norm(b_uncertainty_grad_n, axis=(1, 2)))
    return (sum_uncertainty_grad_n, sum_uncertainty_grad_f, sum_uncertainty_curve,
            sum_uncertainty_curl, sum_uncertainty_div, uncertainty_rb_ratio_n)


# ---------------------------------------------------------------------------
# Output groups
# ---------------------------------------------------------------------------

OUTPUT_GROUPS = {
    'core':          ['Rc(km)', '|curve|', 'Curvature_X(GSM)', 'Curvature_Y(GSM)', 'Curvature_Z(GSM)',
                      'b_x', 'b_y', 'b_z', '|B|', 'sanity_flags'],
    'curvature_err': ['error_Kx', 'error_Ky', 'error_Kz', 'error_Rc', 'error_|curve|', 'error_r/b_ratio'],
    'div':           ['div(B)', 'error_div(B)'],
    'gyro':          ['R_gi(km)', 'R_ge(km)'],
    'beta':          ['beta_i', 'beta_e', 'beta_total'],
    'density':       ['n_i', 'n_e'],
    'v_perp_i':      ['|v_perp_i|(km/s)', 'v_perp_x', 'v_perp_y', 'v_perp_z'],
    'curl_b':        ['curlB_x', 'curlB_y', 'curlB_z', 'error_curlx', 'error_curly', 'error_curlz',
                      'J_par', 'J_perp_x', 'J_perp_y', 'J_perp_z', '|J_perp|'],
    'v_perp_e':      ['|v_perp_e|(km/s)', 'v_perp_e_x', 'v_perp_e_y', 'v_perp_e_z'],
    'efield':        ['E_x', 'E_y', 'E_z'],
    'temperature':   ['T_par_i', 'T_perp_i', 'T_par_e', 'T_perp_e'],
    'position':      ['X_GSM(Re)', 'Y_GSM(Re)', 'Z_GSM(Re)', 'R(Re)', 'MLT(h)'],
}
DEFAULT_GROUPS = ['core', 'curvature_err', 'div', 'gyro', 'beta', 'density', 'v_perp_i']
FPI_GROUPS = {'gyro', 'beta', 'density', 'v_perp_i', 'v_perp_e', 'temperature'}

COLUMN_UNITS = {
    'Rc(km)': 'km', '|curve|': '1/km', 'Curvature_X(GSM)': '1/km', 'Curvature_Y(GSM)': '1/km',
    'Curvature_Z(GSM)': '1/km', 'b_x': 'unitless (GSM)', 'b_y': 'unitless (GSM)', 'b_z': 'unitless (GSM)',
    '|B|': 'nT', 'sanity_flags': '0 ok, 1 divB fail, 2 curlB fail, 3 both',
    'error_Kx': '1/km', 'error_Ky': '1/km', 'error_Kz': '1/km', 'error_Rc': 'km',
    'error_|curve|': '1/km', 'error_r/b_ratio': 'unitless', 'div(B)': 'nT/km', 'error_div(B)': 'nT/km',
    'R_gi(km)': 'km', 'R_ge(km)': 'km', 'beta_i': 'unitless', 'beta_e': 'unitless', 'beta_total': 'unitless',
    'n_i': 'cm^-3', 'n_e': 'cm^-3', '|v_perp_i|(km/s)': 'km/s', 'v_perp_x': 'km/s (GSE)',
    'v_perp_y': 'km/s (GSE)', 'v_perp_z': 'km/s (GSE)', 'curlB_x': 'nT/km (GSM)', 'curlB_y': 'nT/km (GSM)',
    'curlB_z': 'nT/km (GSM)', 'error_curlx': 'nT/km', 'error_curly': 'nT/km', 'error_curlz': 'nT/km',
    'J_par': 'nA/m^2', 'J_perp_x': 'nA/m^2 (GSM)', 'J_perp_y': 'nA/m^2 (GSM)', 'J_perp_z': 'nA/m^2 (GSM)',
    '|J_perp|': 'nA/m^2', '|v_perp_e|(km/s)': 'km/s', 'v_perp_e_x': 'km/s (GSE)', 'v_perp_e_y': 'km/s (GSE)',
    'v_perp_e_z': 'km/s (GSE)', 'E_x': 'mV/m (GSE)', 'E_y': 'mV/m (GSE)', 'E_z': 'mV/m (GSE)',
    'T_par_i': 'eV', 'T_perp_i': 'eV', 'T_par_e': 'eV', 'T_perp_e': 'eV',
    'X_GSM(Re)': 'Re (GSM)', 'Y_GSM(Re)': 'Re (GSM)', 'Z_GSM(Re)': 'Re (GSM)', 'R(Re)': 'Re',
    'MLT(h)': 'hours (from SM)',
}


def parse_outputs(spec):
    """
    Turn an --outputs string such as 'default,efield' into an ordered list
    of group names.  'default' and 'all' expand; 'core' is always included.
    """
    names = [x.strip() for x in str(spec).split(',') if x.strip()] or ['default']
    chosen = {'core'}
    for n in names:
        if n == 'default':
            chosen.update(DEFAULT_GROUPS)
        elif n == 'all':
            chosen.update(OUTPUT_GROUPS)
        elif n in OUTPUT_GROUPS:
            chosen.add(n)
        else:
            raise ValueError(f"unknown output group '{n}'; choose from default, all, "
                             + ", ".join(OUTPUT_GROUPS))
    return [g for g in OUTPUT_GROUPS if g in chosen]


def output_columns(groups, no_errors=False):
    """Ordered list of columns for the chosen groups (sanity_flags last)."""
    cols = []
    for g in groups:
        cols += [c for c in OUTPUT_GROUPS[g] if not (no_errors and c.startswith('error_'))]
    cols.remove('sanity_flags')
    return cols + ['sanity_flags']


def describe_outputs():
    """Text table of the output groups (used by --list-outputs and --help)."""
    lines = ["Output groups ('core' is always written; * = in 'default'):"]
    for g, cols in OUTPUT_GROUPS.items():
        mark = '*' if g in DEFAULT_GROUPS else ' '
        lines.append(f"  {mark} {g:14s} " + ", ".join(cols))
    return "\n".join(lines)


def build_dataframe(t_master, columns, products):
    """
    Assemble the output DataFrame.

    inputs:
    t_master:   master time series (index, Unix seconds)
    columns:    ordered column names to write (from output_columns)
    products:   dict {column name: (n,) array} holding at least those columns

    outputs:
    curvedf:    DataFrame indexed by Time
    """
    missing = [c for c in columns if c not in products]
    if missing:
        raise KeyError(f"internal: no data computed for columns {missing}")
    curvedf = pd.DataFrame({c: products[c] for c in columns}, index=t_master)
    curvedf.index.name = "Time"
    return curvedf


# ---------------------------------------------------------------------------
# Saving and loading
# ---------------------------------------------------------------------------

HDF_KEY = 'curvature'


def save_results(curvedf, basename, formats=('hdf',), hdf_float64=False, run_info=None):
    """
    Save the results to HDF5 and/or CSV.

    inputs:
    curvedf:     DataFrame from build_dataframe
    basename:    output path without extension (from generate_filename)
    formats:     any of 'hdf', 'csv'
    hdf_float64: keep float64 data columns in HDF5 (default: float32)
    run_info:    dict stored with the HDF5 table as attrs.run_info

    outputs:
    list of written file paths
    """
    written = []
    if 'csv' in formats:
        path = basename + '.csv'
        print("Writing File: " + path)
        curvedf.to_csv(path)
        written.append(path)
    if 'hdf' in formats:
        path = basename + '.h5'
        print("Writing File: " + path)
        out = curvedf
        if not hdf_float64:
            out = curvedf.astype({c: 'float32' for c in curvedf.columns
                                  if curvedf[c].dtype == np.float64})
        out.to_hdf(path, key=HDF_KEY, mode='w', format='table',
                   complevel=5, complib='blosc:lz4')
        with pd.HDFStore(path, 'a') as store:
            store.get_storer(HDF_KEY).attrs.run_info = dict(run_info or {})
        written.append(path)
    return written


def _to_unix(t):
    """Unix seconds from a number or anything pandas.Timestamp accepts (naive = UTC)."""
    if t is None or isinstance(t, (int, float, np.integer, np.floating)):
        return t
    ts = pd.Timestamp(t)
    if ts.tzinfo is None:
        ts = ts.tz_localize('UTC')
    return ts.timestamp()


def load_output(path, start=None, stop=None, columns=None, key=None):
    """
    Load a runner output file (.h5 or .csv) into a DataFrame indexed by
    Unix-second Time, optionally limited to a time window and columns.

    inputs:
    path:        .h5 / .hdf5 / .csv file
    start, stop: window limits, Unix seconds or anything pandas.Timestamp
                 accepts (naive = UTC); None = open-ended
    columns:     list of column names, or None for all
    key:         HDF5 key (default 'curvature', or the only key in the file,
                 so v6 '.h5' files saved with key 'df' also load)

    For HDF5 the window is read with a PyTables query, so only those rows
    are read.  For CSV the whole file is read and then sliced.
    """
    path = os.path.expanduser(str(path))
    t0, t1 = _to_unix(start), _to_unix(stop)
    if path.endswith(('.h5', '.hdf5', '.hdf')):
        if key is None:
            with pd.HDFStore(path, 'r') as store:
                keys = [k.lstrip('/') for k in store.keys()]
            key = HDF_KEY if HDF_KEY in keys else keys[0]
        terms = []
        if t0 is not None:
            terms.append('index >= t0')
        if t1 is not None:
            terms.append('index <= t1')
        return pd.read_hdf(path, key, where=' & '.join(terms) or None, columns=columns)
    if columns is None:
        df = pd.read_csv(path, index_col=0)
    else:
        time_col = pd.read_csv(path, nrows=0).columns[0]
        df = pd.read_csv(path, index_col=0, usecols=[time_col, *columns])
    if t0 is not None:
        df = df[df.index >= t0]
    if t1 is not None:
        df = df[df.index <= t1]
    return df


# ---------------------------------------------------------------------------
# Interactive parameter confirmation
# ---------------------------------------------------------------------------

def _prompt(label, current):
    """Display current value of a parameter and return user input or current value."""
    response = input(f"  {label} [{current}]: ").strip()
    return response if response else current


def _prompt_bool(label, current):
    """Display current boolean parameter and return user-confirmed value."""
    display = 'y' if current else 'n'
    response = input(f"  {label} [{display}] (y/n): ").strip().lower()
    if response == '':
        return current
    return response == 'y'


def _confirm_parameters(params):
    """
    Display current run parameters and allow the user to confirm or modify
    each one interactively.  Returns the (possibly updated) parameter dict.
    """
    def show(title, p):
        print(f"\n--- {title} ---")
        for k in ('trange', 'data_rate', 'prefix', 'suffix', 'outputs', 'no_errors',
                  'format', 'hdf_float64', 'no_update'):
            print(f"  {k:12s}: {p[k]}")

    show("Run Parameters", params)
    print("\n" + describe_outputs())
    print("\nPress Enter to keep each value, or type a new one.")
    p = dict(params)
    p['trange']    = [_prompt("trange start", p['trange'][0]), _prompt("trange end", p['trange'][1])]
    p['data_rate'] = _prompt("data_rate (srvy/brst)", p['data_rate'])
    p['prefix']    = _prompt("prefix", p['prefix'])
    p['suffix']    = _prompt("suffix", p['suffix'])
    while True:
        p['outputs'] = _prompt("outputs", p['outputs'])
        try:
            parse_outputs(p['outputs'])
            break
        except ValueError as exc:
            print("   ", exc)
    p['no_errors'] = _prompt_bool("no_errors", p['no_errors'])
    while True:
        p['format'] = _prompt("format (hdf/csv/both)", p['format'])
        if p['format'] in ('hdf', 'csv', 'both'):
            break
        print("    choose hdf, csv or both")
    p['hdf_float64'] = _prompt_bool("hdf_float64", p['hdf_float64'])
    p['no_update']   = _prompt_bool("no_update", p['no_update'])
    show("Confirmed Parameters", p)
    print()
    return p


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='MMS Curvature Runner v8',
        epilog=describe_outputs(),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-y', '--no-prompt', action='store_true',
                        help='Accept all defaults and run without interactive prompts')
    parser.add_argument('--no-update', action='store_true',
                        help='Use only locally cached data files; do not download updates')
    parser.add_argument('--start', help="trange start, e.g. 2017-05-01 (overrides the default)")
    parser.add_argument('--stop', help="trange end, e.g. 2017-06-01 (overrides the default)")
    parser.add_argument('--data-rate', choices=['srvy', 'brst'], help="data rate (overrides the default)")
    parser.add_argument('--prefix', help="output path + filename prefix (overrides the default)")
    parser.add_argument('--suffix', help="output filename suffix before the extension (overrides the default)")
    parser.add_argument('--outputs', help="comma-separated output groups (default: 'default'); see below")
    parser.add_argument('--no-errors', action='store_true',
                        help="omit all error_* columns and skip the uncertainty calculation")
    parser.add_argument('--format', choices=['hdf', 'csv', 'both'], help="output file format (default: hdf)")
    parser.add_argument('--hdf-float64', action='store_true',
                        help="store HDF5 data columns as float64 instead of float32")
    parser.add_argument('--list-outputs', action='store_true', help="list the output groups and exit")
    args = parser.parse_args()

    if args.list_outputs:
        print(describe_outputs())
        return

    ####################################################
    # Default parameters
    params = {
        'trange':      ['2017-06-01', '2017-07-01'],
        'data_rate':   'srvy',
        'prefix':      "~/Work/v6.2/CurveGSM_",
        'suffix':      "_v8",
        'outputs':     'default',
        'no_errors':   False,
        'format':      'hdf',
        'hdf_float64': False,
        'no_update':   False,
    }
    num_probes = 4
    ####################################################

    # Command-line overrides (also shown as the defaults when prompting)
    if args.start:       params['trange'][0]   = args.start
    if args.stop:        params['trange'][1]   = args.stop
    if args.data_rate:   params['data_rate']   = args.data_rate
    if args.prefix:      params['prefix']      = args.prefix
    if args.suffix:      params['suffix']      = args.suffix
    if args.outputs:     params['outputs']     = args.outputs
    if args.no_errors:   params['no_errors']   = True
    if args.format:      params['format']      = args.format
    if args.hdf_float64: params['hdf_float64'] = True
    if args.no_update:   params['no_update']   = True

    try:
        parse_outputs(params['outputs'])
    except ValueError as exc:
        parser.error(str(exc))

    if not args.no_prompt:
        params = _confirm_parameters(params)

    trange, data_rate, no_update = params['trange'], params['data_rate'], params['no_update']
    groups = parse_outputs(params['outputs'])
    no_errors = params['no_errors']
    columns = output_columns(groups, no_errors)
    groups = [g for g in groups if any(c in columns for c in OUTPUT_GROUPS[g])]   # drop emptied groups
    formats = ('hdf', 'csv') if params['format'] == 'both' else (params['format'],)

    need_fpi = bool(FPI_GROUPS.intersection(groups))
    need_edp = 'efield' in groups
    need_mec = 'position' in groups
    need_err = any(c.startswith('error_') for c in columns)

    print("Output groups: " + ", ".join(groups) + ("  (no error columns)" if no_errors else ""))
    timeStart = time.strftime("%H:%M:%S", time.localtime())
    print("Files Loading:")
    basename = generate_filename(trange, params['prefix'], params['suffix'])

    pos_times, b_times, pos_values, b_values, gse_values = load_fgm_data(trange, data_rate, num_probes, no_update=no_update)
    print("Time started: ", timeStart)
    print("Time FGM Loaded: ", time.strftime("%H:%M:%S", time.localtime()))

    if need_fpi:
        fpidata, fpirate = load_fpi_data(trange, data_rate, no_update=no_update)
        print("Time FPI Loaded: ", time.strftime("%H:%M:%S", time.localtime()))
    if need_edp:
        edpdata = load_edp_data(trange, data_rate, no_update=no_update)
        print("Time EDP Loaded: ", time.strftime("%H:%M:%S", time.localtime()))
    if need_mec:
        mec_sm = load_mec_sm(trange, no_update=no_update)
        print("Time MEC Loaded: ", time.strftime("%H:%M:%S", time.localtime()))

    calc_start_time = time.strftime("%H:%M:%S", time.localtime())
    print("Calculating Curvature:")
    grad_0n, grad_0f, bm_0, Bmag_0, rm_0, t_master, curve_0, curl_0, div_0, sanity_flags = calc_nominal(
        pos_times, pos_values, b_times, b_values)

    curve_norm = np.linalg.norm(curve_0, axis=1)
    products = {
        'Rc(km)': 1 / curve_norm, '|curve|': curve_norm,
        'Curvature_X(GSM)': curve_0[:, 0], 'Curvature_Y(GSM)': curve_0[:, 1], 'Curvature_Z(GSM)': curve_0[:, 2],
        'b_x': bm_0[:, 0], 'b_y': bm_0[:, 1], 'b_z': bm_0[:, 2], '|B|': Bmag_0,
        'sanity_flags': sanity_flags,
        'div(B)': div_0,
        'curlB_x': curl_0[:, 0], 'curlB_y': curl_0[:, 1], 'curlB_z': curl_0[:, 2],
    }

    if need_err:
        print("Collecting positional uncertainties...")
        outRerr = load_positional_uncertainty(trange, num_probes, t_master, no_update=no_update)
        r_unc = calc_positional_uncertainty(
            pos_times, pos_values, b_times, b_values, outRerr, t_master,
            grad_0n, grad_0f, curve_0, curl_0, div_0)
        b_unc = calc_magnetometer_uncertainty(
            pos_times, pos_values, b_times, b_values,
            grad_0n, grad_0f, curve_0, curl_0, div_0)
        (sum_uncertainty_grad_n, sum_uncertainty_grad_f,
         sum_uncertainty_curve, sum_uncertainty_curl,
         sum_uncertainty_div, uncertainty_rb_ratio_n) = combine_uncertainties(*r_unc, *b_unc)
        # |curve| error: (k . dk) / |k|, as in v7 build_dataframe
        curve_mag_error = np.sqrt(np.square(np.sum(curve_0 * sum_uncertainty_curve, axis=1))
                                  / np.square(curve_norm))
        products.update({
            'error_Kx': sum_uncertainty_curve[:, 0], 'error_Ky': sum_uncertainty_curve[:, 1],
            'error_Kz': sum_uncertainty_curve[:, 2],
            'error_Rc': curve_mag_error / np.power(curve_norm, 2), 'error_|curve|': curve_mag_error,
            'error_r/b_ratio': uncertainty_rb_ratio_n,
            'error_curlx': sum_uncertainty_curl[:, 0], 'error_curly': sum_uncertainty_curl[:, 1],
            'error_curlz': sum_uncertainty_curl[:, 2], 'error_div(B)': sum_uncertainty_div,
        })
    calc_end_time = time.strftime("%H:%M:%S", time.localtime())
    print("Done calculating Curvature.")

    if 'curl_b' in groups:
        print("Calculating current density...")
        J, J_par, J_perp = calc_current_density(curl_0, bm_0)
        products.update({'J_par': J_par, 'J_perp_x': J_perp[:, 0], 'J_perp_y': J_perp[:, 1],
                         'J_perp_z': J_perp[:, 2], '|J_perp|': np.linalg.norm(J_perp, axis=1)})

    if 'gyro' in groups:
        print("Calculating gyroradii...")
        r_i, r_e = mesoGyroradius(fpidata=fpidata, fpirate=fpirate, t_master=t_master, bmag=Bmag_0)
        products.update({'R_gi(km)': r_i / 1000, 'R_ge(km)': r_e / 1000})   # m -> km

    if 'beta' in groups or 'density' in groups:
        print("Calculating plasma beta and density...")
        beta_i, beta_e, beta_total, ni, ne = calc_plasma_beta(fpidata=fpidata, fpirate=fpirate,
                                                              t_master=t_master, Bmag_0=Bmag_0)
        products.update({'beta_i': beta_i, 'beta_e': beta_e, 'beta_total': beta_total,
                         'n_i': ni, 'n_e': ne})

    if 'v_perp_i' in groups or 'v_perp_e' in groups:
        # mean B direction in GSE, for comparison with FPI bulkv (GSE)
        bn = []
        for bird in range(num_probes):
            g = gse_values[bird]
            mag = g[:, 3:4] if g.shape[-1] == 4 else np.linalg.norm(g, axis=1)[:, np.newaxis]
            bn.append(g[:, 0:3] / mag)
        b_gse = np.mean([np.stack([np.interp(t_master, b_times[k], bn[k][:, d]) for d in range(3)], axis=1)
                         for k in range(num_probes)], axis=0)
        for species, grp, names in (
                ('dis', 'v_perp_i', ('|v_perp_i|(km/s)', 'v_perp_x', 'v_perp_y', 'v_perp_z')),
                ('des', 'v_perp_e', ('|v_perp_e|(km/s)', 'v_perp_e_x', 'v_perp_e_y', 'v_perp_e_z'))):
            if grp in groups:
                print(f"Calculating perpendicular {'ion' if species == 'dis' else 'electron'} velocity...")
                vmag, vperp = calc_perp_velocity(fpidata, fpirate, t_master, b_gse, species=species)
                products.update(dict(zip(names, (vmag, vperp[:, 0], vperp[:, 1], vperp[:, 2]))))

    if 'temperature' in groups:
        print("Calculating temperatures...")
        products.update(calc_temperatures(fpidata, fpirate, t_master))

    if need_mec:
        print("Calculating position and MLT...")
        products.update(calc_position(rm_0, t_master, mec_sm))

    if need_edp:
        print("Calculating electric field...")
        E = calc_efield(edpdata, t_master)
        products.update({'E_x': E[:, 0], 'E_y': E[:, 1], 'E_z': E[:, 2]})
        print(f"  E field probes used: {', '.join('mms' + p for p in edpdata)}")

    curvedf = build_dataframe(t_master, columns, products)

    run_info = {
        'runner': 'Curvature_Runner_v8',
        'created_utc': _dt.datetime.now(_dt.timezone.utc).isoformat(timespec='seconds'),
        'trange': list(trange), 'data_rate': data_rate,
        'groups': groups, 'no_errors': no_errors,
        'hdf_float64': params['hdf_float64'],
        'fpi_gap_factor': FPI_GAP_FACTOR, 'edp_min_quality': EDP_MIN_QUALITY,
        'edp_probes': sorted(edpdata) if need_edp else [],
        'mec_probes': sorted(mec_sm) if need_mec else [],
        'units': {c: COLUMN_UNITS.get(c, '') for c in columns},
        'index': 'Time, Unix seconds (UTC), float64',
    }
    save_results(curvedf, basename, formats=formats, hdf_float64=params['hdf_float64'], run_info=run_info)

    print("Time started: ", timeStart)
    print("Grad(B) products calculation start: ", calc_start_time)
    print("Grad(B) products calculation end:   ", calc_end_time)
    print("Time finished: ", time.strftime("%H:%M:%S", time.localtime()))


if __name__ == '__main__':
    main()

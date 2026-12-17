# -*- coding: utf-8 -*-
"""
Created on Wed Dec 16 09:15:07 2026

@author: HD280793
"""

import pandas as pd
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t

### How to use this program :  ###
# excel_file = 'path.xlsx'
# data = import_data(excel_file)
# res = kgeo_determination(data, 8)
# res.to_excel('res.xlsx')

def import_data(excel_file) : 
    """
    Import spectral and broadband irradiance measurements
    from an Excel file.

    Parameters
    ----------
    excel_file : str
        Path to the Excel file (e.g., 'path/file.xlsx').
        
        Expected file structure:
            
            - First column: wavelength (nm), starting from row 4.
            - First row: distance from the reference measurement
            position (cm). Reference measurement columns must
            have a distance of 0.
            - Second row: illumination condition identifier
            (string or number). This identifier associates each
            irradiance measurement with its reference irradiance.
            - Third row: broadband irradiance over the PAR range
            (µW/cm²).
            - Subsequent rows: spectral irradiance at each
            wavelength (µW/cm²/nm).

        Reference measurement columns must be placed before
        the additional measurement columns.

    Returns
    -------
    data : pd.DataFrame
    Imported irradiance data.
    """
    return (pd.read_excel(excel_file, header = None))

def Geometric_attenuation_model (z_cm, i0, kgeo):
    """
    Predict irradiance using the exponential geometric
    attenuation model.

    Parameters
    ----------
    z_cm : np.ndarray
        Distances from the reference measurement position (cm).

    i0 : float or np.ndarray
        Reference irradiance (µW/cm² for broadband irradiance
                              or µW/cm²/nm for spectral irradiance).

    kgeo : float
        Geometric attenuation coefficient (m^-1).

    Returns
    -------
    i : np.ndarray
        Predicted irradiance at each measurement position,
        expressed in the same units as i0.
    """
    #convert z into meter
    return i0 * np.exp(-kgeo * z_cm / 100)

def residuals_geometric_attenuation (params, z_cm, i0, i_exp):
    """
    Calculate the residuals between experimental and predicted
    irradiance values.

    Parameters
    ----------
    params : np.ndarray
        Array containing the geometric attenuation coefficient
        to be estimated (m^-1).
        
    z_cm : np.ndarray
        Distances from the reference measurement position (cm).

    i0 : float or np.ndarray
        Reference irradiance.

    i_exp : np.ndarray
        Experimental irradiance at each measurement position.

    Returns
    -------
    residuals : np.ndarray
        Differences between experimental and predicted
        irradiance values.
    """
    return i_exp - Geometric_attenuation_model(z_cm, i0, params[0])

def parameter_uncertainty(res, alpha=0.05):
   
    """
    Estimate the standard error and approximate confidence interval
    of a fitted parameter using the Jacobian matrix returned by
    scipy.optimize.least_squares.
    
    The covariance matrix is approximated using the local
    linearization of the nonlinear least-squares model.
    
    Parameters
    ----------
    res : scipy.optimize.OptimizeResult
        Result of the nonlinear least-squares optimization.
        
    alpha : float, optional
        Significance level of the confidence interval.
        The confidence level is given by (1 - alpha).
        The default is 0.05, corresponding to a 95% confidence
        interval.

    Returns
    -------
    SE : float
        Standard error of the estimated parameter.
        
    IC_inf : float
        Lower bound of the approximate confidence interval.

    IC_sup : float
        Upper bound of the approximate confidence interval.

    Notes
    -----
    This approximation assumes independent residuals with constant
    variance and a locally identifiable parameter.
    
    Uncertainty associated with the input variables is not
    explicitly propagated.
    
    The function returns NaN values if the residual degrees of
    freedom are insufficient or if the covariance matrix cannot
    be estimated.
    """

    n = len(res.fun) # Number of residuals (experimental observations).
    p = len(res.x) # Number of fitted parameters.
    dof = n - p # Residual degrees of freedom.
    
    # The residual variance cannot be estimated without
    # positive residual degrees of freedom.
    
    if dof <= 0:
        return np.nan, np.nan, np.nan

    # Jacobian matrix of the residuals with respect to
    # the fitted parameters, evaluated at the optimum.    
    J = res.jac

    # Estimate the residual variance from the residual
    # sum of squares divided by the degrees of freedom.
    sigma2 = np.sum(res.fun**2) / dof

    # Gauss-Newton approximation of the information matrix
    # before scaling by the residual variance.
    JTJ = J.T @ J
    # Check whether the matrix is invertible.
    # A rank-deficient matrix prevents covariance estimation.
    if np.linalg.matrix_rank(JTJ) < p:
        return np.nan, np.nan, np.nan

    # approximated covariance matrix
    covariance = sigma2 * np.linalg.inv(JTJ)

    # Standard errror
    SE = np.sqrt(covariance[0, 0])

    # Critical value of Student's t-distribution.
    t_crit = t.ppf(1 - alpha / 2, dof)

    # Lower and upper bounds of the approximate
    # two-sided confidence interval.    
    IC_inf = res.x[0] - t_crit * SE
    IC_sup = res.x[0] + t_crit * SE

    return SE, IC_inf, IC_sup

def determination_coefficient(i_exp, i_pred):
    """
    Calculate the coefficient of determination (R²).

    Parameters
    ----------
    i_exp : np.ndarray
        Experimental irradiance values.
    i_pred : np.ndarray
        Predicted irradiance values.

    Returns
    -------
    r2 : float
        Coefficient of determination.
        Returns NaN if the experimental variance is zero.
    """

    ss_res = np.sum((i_exp - i_pred)**2)
    ss_tot = np.sum((i_exp - np.mean(i_exp))**2)

    if ss_tot == 0:
        return np.nan

    return 1 - ss_res / ss_tot

def kgeo_determination(data, nb_i0):
    """
    Estimate the apparent broadband and wavelength-dependent
    geometric attenuation coefficients using nonlinear
    least-squares optimization.

    Parameters
    ----------
    data : pd.DataFrame
        Irradiance data imported using the import_data function.

    nb_i0 : int
        Number of reference irradiance columns, corresponding
        to the different illumination conditions.

    Returns
    -------
    results : pd.DataFrame
        Estimated geometric attenuation coefficients,
        standard errors, approximate confidence intervals,
        coefficients of determination, and numbers of
        measurements used for parameter estimation.
        """
    id_i0_ref = data.iloc[1, 1:nb_i0+1].astype("string").str.strip() #Extract reference illumination identifiers.
    id_i0_mes = data.iloc[1, nb_i0+1:].astype("string").str.strip() #Extract reference illumination identifiers.
    
    #Check for duplicate reference illumination identifiers.
    
    ref_valid = id_i0_ref.notna() & id_i0_ref.ne("").fillna(False)
    positions_ref = pd.Series(
        np.flatnonzero(ref_valid.to_numpy(dtype=bool)),
        index=id_i0_ref[ref_valid],
    )
    if positions_ref.index.has_duplicates:
        doublons = positions_ref.index[positions_ref.index.duplicated()].unique()
        raise ValueError(f"Duplicate reference illumination identifiers : {doublons.tolist()}")
        
    #Check whether each measurement is associated with a reference irradiance.
    
    positions_mes = id_i0_mes.map(positions_ref).to_numpy(
        dtype=float, na_value=np.nan
    )
    associe = np.isfinite(positions_mes)
    if not associe.any():
        raise ValueError("No measurement identifier matches a reference illumination identifier")

    ids_absents = id_i0_mes.iloc[np.flatnonzero(~associe)].fillna("(vide)")
    if not ids_absents.empty:
        print(f"Measurement columns ignored due to missing reference irradiance : {ids_absents.unique().tolist()}")
        
    
    z_cm = pd.to_numeric(data.iloc[0, nb_i0+1:], errors="coerce").to_numpy(dtype=float) #Extract measurement distances.
    
    i_exp_brut = pd.to_numeric(data.iloc[2, nb_i0+1:], errors="coerce").to_numpy(dtype=float) # Extract experimental broadband irradiance values.
    
    wavelength = pd.to_numeric(data.iloc[3 :, 0], errors="coerce").to_numpy(dtype=float) # Extract wavelength values.
    
    #Associate each measurement with its reference irradiance.
    # Assign the appropriate reference irradiance to each
    # experimental irradiance measurement.
    i0_ref = pd.to_numeric(data.iloc[2, 1 : nb_i0+1], errors="coerce").to_numpy(dtype=float)
    # Identify the corresponding reference column for each
    # measurement column.
    i0_mes = np.full(positions_mes.shape, np.nan) 
    # Assign the appropriate reference irradiance to each
    # experimental irradiance measurement.
    i0_mes[associe] = i0_ref[positions_mes[associe].astype(int)]
    
    results = [] 
    # Initial guess for the geometric attenuation coefficient (m^-1).
    initial_guess = 20
    
    
    #Estimating the apparent geometric attenuation coefficient 
    
    #Select valid data for parameter estimation.
    valid = (
        np.isfinite(z_cm) & (z_cm > 0)
        & np.isfinite(i0_mes) & (i0_mes > 0)
        & np.isfinite(i_exp_brut)
    )
    
    if np.count_nonzero(valid) < 2:
        raise ValueError(
            "At least two valid measurement points are required "
            "to estimate the geometric attenuation coefficient "
            "and its uncertainty."
            )
        
    # Exclude missing or non-finite values, non-positive reference
    # irradiance values, and measurements at the reference position.
    
    z_valid, i0_valid, i_exp_valid = z_cm[valid],i0_mes[valid], i_exp_brut[valid]
    
    # Nonlinear least-squares optimization.
    
    res = least_squares(
        residuals_geometric_attenuation,
        x0=[initial_guess],
        args=(z_valid, i0_valid, i_exp_valid),
        bounds=(0, np.inf),
        method="trf",
    )
    
    # Extract the estimated geometric attenuation coefficient.
    kgeo = res.x[0] 
    i_pred = Geometric_attenuation_model (z_valid, i0_valid, i_exp_valid)
    se, ic_inf, ic_sup = parameter_uncertainty(res)
    
    r2 = determination_coefficient(i_exp_valid, i_pred)

    # Store the apparent broadband geometric attenuation coefficient.
    results.append({
        "Wavelength (nm)": "PAR",
        "kgeo (m^-1)": kgeo,
        "SE (m^-1)": se,
        "Lower CI (m^-1)": ic_inf,
        "Upper CI (m^-1)": ic_sup,
        "R2": r2,
        "Number of measurements": len(i_exp_valid)
        })
    
    #Estimate the geometric attenuation coefficient at each wavelength.
    for idx_lambda, lambda_ in enumerate (wavelength) :
        print (f"Processing wavelength {lambda_}")
        
        i_exp_lambda = pd.to_numeric(data.iloc[idx_lambda + 3 , nb_i0+1:], errors="coerce").to_numpy(dtype=float) #Extract experimental irradiance at the current wavelength.
        
        #Associating the measured data with the reference irradiance at the studied wavelength
        # Assign the appropriate reference irradiance to each
        # experimental irradiance measurement.
        i0_ref_lambda = pd.to_numeric(data.iloc[idx_lambda + 3, 1 : nb_i0+1], errors="coerce").to_numpy(dtype=float)
        # Identify the corresponding reference column for each
        # measurement column.
        i0_lambda = np.full(positions_mes.shape, np.nan) 
        # Assign the appropriate reference irradiance to each
        # experimental irradiance measurement.
        i0_lambda[associe] = i0_ref_lambda[positions_mes[associe].astype(int)]
        
        #checking the valid data for the minimization 
        valid = (
            np.isfinite(z_cm) & (z_cm > 0)
            & np.isfinite(i0_lambda) & (i0_lambda > 0)
            & np.isfinite(i_exp_lambda)
        )
        if np.count_nonzero(valid) < 2:
            print(f"Insufficient valid data at {lambda_} nm.")
            continue
        # Exclude missing or non-finite values, non-positive reference
        # irradiance values, and measurements at the reference position.
        
        z_valid, i0_valid, i_exp_valid = z_cm[valid], i0_lambda[valid], i_exp_lambda[valid]
        
        # Nonlinear least-squares optimization.
        
        res = least_squares(
            residuals_geometric_attenuation,
            x0=[initial_guess],
            args=(z_valid, i0_valid, i_exp_valid),
            bounds=(0, np.inf),
            method="trf",
        )
        
        # The kgeo found by residues minimization
        kgeo = res.x[0] 
        initial_guess = kgeo #Use the previously estimated coefficient as the initial guess for the next optimization.
        i_pred = Geometric_attenuation_model (z_valid, i0_valid, i_exp_valid)
        se, ic_inf, ic_sup = parameter_uncertainty(res)
        r2 = determination_coefficient(i_exp_valid, i_pred)

        # Store the wavelength-dependent geometric attenuation coefficient.
        results.append({
            "Wavelength (nm)": lambda_,
            "kgeo (m^-1)": kgeo,
            "SE (m^-1)": se,
            "Lower CI (m^-1)": ic_inf,
            "Upper CI (m^-1)": ic_sup,
            "R2": r2,
            "Number of measurements": len(i_exp_valid)
            })
        
    return pd.DataFrame(results)
        
        
        
        
        
        
        
        
    
    
    
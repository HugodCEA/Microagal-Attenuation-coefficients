# -*- coding: utf-8 -*-
"""
Created on Wed Dec 16 11:34:22 2026

@author: HD280793
"""


import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import t

### How to use this program :  ###

# excel_file_kgeo = 'H:/Travail thèse/CSI/article/toute les data/kgeo spectral.xlsx'
# excel_file_attenuation_data = 'H:/Travail thèse/CSI/article/toute les data/all raw data nies 227.xlsx'
# data_kgeo = import_kgeo(excel_file_kgeo)
# data_attenuation =import_data(excel_file_attenuation_data)
# results, R2_glob = ka_determination (data_attenuation, data_kgeo)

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
            - First row: Biomass concentration (g/L)
            - second row: distance from the reference measurement
            position (cm). 
            - Third row: illumination condition identifier
            (string or number). This identifier associates each
            irradiance measurement with its reference irradiance.
            - Subsequent rows: spectral irradiance at each
            wavelength (µW/cm²/nm).
            
        Each measurement column must contain the biomass
        concentration, measurement position, illumination
        condition identifier, and corresponding irradiance
        spectrum.
        
        For each combination of biomass concentration and
        illumination condition, the measurement at the smallest
        distance is used as the reference irradiance.

    Returns
    -------
    data : pd.DataFrame
    Imported irradiance data.
    """
    return (pd.read_excel(excel_file, header = None))

def import_kgeo(excel_file_kgeo):
    """
    Import the previously estimated kgeo from an excel file
    from an Excel file.

    Parameters
    ----------
    excel_file_kgeo : str
        Path to the Excel file (e.g., 'path/file.xlsx').
        
        Expected file structure:
            
            -First column: wavelength (nm)
            -Second column: kgeo associated with the wavelength (m-1)
            -third column: lower bound of the 95% confidence interval of kgeo associated with the wavelength (m-1)
            -fourth column: upper bound of the 95% confidence interval of kgeo associated with the wavelength (m-1)
        
        The file must also contain a row identified as "PAR"
        in the first column, containing the apparent broadband
        geometric attenuation coefficient and its associated
        confidence bounds.
    Returns
    -------
    data : pd.DataFrame
    Imported kgeo data.
    """

    return (pd.read_excel(excel_file_kgeo, header = None))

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

def algal_attenuation_model (X, z_cm, i0, ka, kgeo):
    """
    Predict irradiance in a microalgal suspension using a
    modified Beer-Lambert model accounting for both geometric
    and algal attenuation.

    Parameters
    ----------
    X : np.ndarray
        Biomass concentration (g.L-1).
        
    z_cm : np.ndarray
        Distances from the reference measurement position (cm).
        
    i0 : float or np.ndarray
        Reference irradiance (µW/cm² for broadband irradiance
                              or µW/cm²/nm for spectral irradiance).
        
    ka : float
        algal attenuation coefficient (m2/kg).
        
    kgeo : float
        Geometric attenuation coefficient (m^-1).

    Returns
    -------
    i : np.ndarray
        Predicted irradiance at each measurement position,
        expressed in the same units as i0.
    Notes
    -----
    The model assumes that geometric and algal attenuation
    are additive and that the suspension is homogeneous.
        
    """
    #convert z into meter
    z = z_cm/100
    # Biomass concentration in g/L is numerically equivalent
    # to biomass concentration in kg/m³.
    # Both ka * X and kgeo are therefore expressed in m^-1.
    
    I_calc = i0*np.exp(-(ka*X+kgeo)*z)
    
    return I_calc

def residuals_algal_attenuation (params, X, z_cm, i0, iexp, kgeo):
    """
    Calculate the residuals between experimental and predicted
    irradiance values in a microalgal suspension.

    Parameters
    ----------
    params : np.ndarray
        Array containing the algal attenuation coefficient
        to be estimated (m2/kg).
        
    X : np.ndarray
        Biomass concentration (g.L-1). 
    z_cm : np.ndarray
        Distances from the reference measurement position (cm).

    i0 : float or np.ndarray
        Reference irradiance.

    iexp : np.ndarray
        Experimental irradiance at each measurement position.
        
    kgeo : float
        Previously estimated geometric attenuation coefficient
        Geometric attenuation coefficient (m^-1).

    Returns
    -------
    residuals : np.ndarray
        Differences between experimental and predicted
        irradiance values.
    """
    ka = params[0]
    
    icalc = algal_attenuation_model (X, z_cm, i0, ka, kgeo)
    
    return (iexp-icalc)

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

def algal_attenuation_uncertainty(res, z_cm, I_pred,
                                 kgeo, kgeo_lower, kgeo_upper):
    """
    Estimate the uncertainty of the algal attenuation coefficient,
    accounting for uncertainty in the geometric attenuation coefficient.

    Parameters
    ----------
    res : scipy.optimize.OptimizeResult
        Result of the nonlinear least-squares optimization.

    z_cm : np.ndarray
        Optical path lengths from the reference measurement
        position (cm).

    I_pred : np.ndarray
        Predicted irradiance values.

    kgeo : float
        Geometric attenuation coefficient (m^-1).

    kgeo_lower : float
        Lower confidence bound of the geometric attenuation
        coefficient (m^-1).

    kgeo_upper : float
        Upper confidence bound of the geometric attenuation
        coefficient (m^-1).

    Returns
    -------
    se_ka : float
        Standard error of the algal attenuation coefficient,
        conditional on the value of kgeo (m²/kg).

    uncertainty_lower : float
        Lower bound of the combined uncertainty interval (m²/kg).

    uncertainty_upper : float
        Upper bound of the combined uncertainty interval (m²/kg).

    Notes
    -----
    Uncertainty propagation relies on a local Gauss-Newton
    approximation and assumes independent uncertainty contributions.

    The combined uncertainty bounds do not necessarily correspond
    to an exact 95% confidence interval.
    """

    ka = res.x[0]

    # Estimate the uncertainty of ka for a fixed value of kgeo.
    se_ka, ci_lower, ci_upper = parameter_uncertainty(res)

    # Jacobian of the residuals with respect to ka.
    jac_ka = res.jac[:, 0]

    # Analytical derivative of the residuals with respect to kgeo.
    jac_kgeo = I_pred * z_cm / 100

    # Gauss-Newton approximation for the fitted parameter.
    info_ka = jac_ka @ jac_ka

    # Check whether uncertainty propagation is possible.
    if (
        info_ka <= 0
        or not np.isfinite(se_ka)
        or not np.isfinite([kgeo_lower, kgeo_upper]).all()
        or not kgeo_lower <= kgeo <= kgeo_upper
    ):
        return se_ka, np.nan, np.nan

    # Half-width of the conditional confidence interval.
    ci_half_width = ci_upper - ka

    # Local sensitivity of the estimated ka to changes in kgeo.
    sensitivity = -(jac_ka @ jac_kgeo) / info_ka

    # Propagate the geometric attenuation confidence bounds.
    variations = sensitivity * (
        np.array([kgeo_lower, kgeo_upper]) - kgeo
    )

    # Combine the two uncertainty contributions in quadrature.
    uncertainty_lower = ka - np.hypot(
        ci_half_width, variations.min()
    )

    uncertainty_upper = ka + np.hypot(
        ci_half_width, variations.max()
    )

    return se_ka, uncertainty_lower, uncertainty_upper

def ka_determination (data, data_kgeo):
    
    """
    Estimate wavelength-dependent and apparent broadband
    algal attenuation coefficients using nonlinear
    least-squares optimization.

    The spectrally averaged algal attenuation coefficient
    is calculated from the wavelength-dependent coefficients.

    Geometric attenuation is accounted for using previously
    estimated geometric attenuation coefficients.
    
    Parameters
    ----------
    data : pd.DataFrame
        Spectral irradiance measurements imported using the
        import_data function.

    data_kgeo : pd.DataFrame
        Wavelength-dependent geometric attenuation coefficients
        and associated confidence bounds imported using the
        import_kgeo function.

    Returns
    -------
    results : pd.DataFrame
        Estimated wavelength-dependent, spectrally averaged,
        and apparent broadband algal attenuation coefficients
        (m²/kg).

        The table also contains conditional standard errors,
        combined uncertainty bounds, coefficients of
        determination, and numbers of measurements used
        for parameter estimation, where applicable.

    R2_glob : float
        Global coefficient of determination calculated from
        all valid experimental and predicted spectral
        irradiance values.

    Notes
    -----
    The estimation is restricted to the photosynthetically
    active radiation (PAR) range, from 400 to 700 nm.
    
    Measurements are grouped by biomass concentration and
    illumination condition. The measurement at the smallest
    distance within each group is used as the reference.
    
    Geometric attenuation coefficients are linearly interpolated
    onto the wavelength grid of the experimental irradiance data.

    Algal attenuation coefficients are independently estimated
    at each wavelength using the Trust Region Reflective
    algorithm with a non-negativity constraint.

    Uncertainty bounds are approximated by combining the
    conditional uncertainty of the fitted algal attenuation
    coefficient and the propagated uncertainty associated
    with the geometric attenuation coefficient.

    The propagation relies on a local linear approximation
    and assumes independent uncertainty contributions.

    Uncertainties associated with biomass concentration,
    measurement position, and reference irradiance are not
    explicitly propagated.
    
    The spectrally averaged algal attenuation coefficient
    is calculated as the arithmetic mean of the
    wavelength-dependent coefficients.

    Its uncertainty bounds are obtained by averaging the
    corresponding wavelength-dependent uncertainty bounds.
    These bounds do not necessarily represent a 95%
    confidence interval of the spectrally averaged coefficient.

    The apparent broadband algal attenuation coefficient
    is estimated from irradiance values integrated over
    the PAR range using the trapezoidal rule.

    The wavelength grid must be regularly spaced for the
    arithmetic spectral averaging approach.
    """
    
    # ------------------------------------------------------------------
    # Input data conversion
    # ------------------------------------------------------------------
    par_mask = (
        data_kgeo.iloc[:, 0]
        .astype("string")
        .str.strip()
        .str.upper()
        .eq("PAR")
        .fillna(False)
        )

    if par_mask.sum() != 1:
        raise ValueError(
            "The geometric attenuation dataset must contain "
            "exactly one PAR row."
            )

    kgeo_app, kgeo_app_lower, kgeo_app_upper = (
        pd.to_numeric(
           data_kgeo.loc[par_mask].iloc[0, 1:4],
           errors="coerce"
           ).to_numpy(dtype=float)
        )   

    if not np.isfinite(kgeo_app) or kgeo_app < 0:
        raise ValueError(
            "Invalid apparent geometric attenuation coefficient."
            )
        
    data_kgeo = (
        data_kgeo.iloc[:, :4]
        .apply(pd.to_numeric, errors="coerce")
        .to_numpy(dtype=float)
        )

    data = data.to_numpy()
    
    # ------------------------------------------------------------------
    # Experimental data extraction and preprocessing
    # ------------------------------------------------------------------
    wavelengths = data[3:, 0].astype(float)
    X = data[0, 1:].astype(float)
    z = data[1, 1:].astype(float)
    incident_id = (
        pd.Series(data[2, 1:])
        .astype("string")
        .str.strip()
        .to_numpy()
        )
    values = data[3:, 1:].astype(float)
    
    # Restrict the analysis to the PAR wavelength range
    # (400-700 nm).
    mask_lambda = np.isfinite(wavelengths) & (wavelengths >= 400) & (wavelengths <= 700)
    wavelengths = wavelengths[mask_lambda]
    values = values[mask_lambda, :]
    
    # Sort spectral data by increasing wavelength.
    order = np.argsort(wavelengths)
    
    wavelengths = wavelengths[order]
    values = values[order, :]

    # Check the spectral grid before integration.
    if len(wavelengths) < 2:
        raise ValueError("Insufficient spectral data.")

    if np.any(np.diff(wavelengths) <= 0):
        raise ValueError("Duplicate wavelength values.")

    if not (
            np.isclose(wavelengths[0], 400, atol =0.5, rtol=0)
            and np.isclose(wavelengths[-1], 700, atol =0.5, rtol=0)
        ):
        raise ValueError(
            "Spectral data must cover the full PAR range "
            "from 400 to 700 nm."
            )
    
    # Set negative irradiance values caused by measurement
    # noise to zero
    values = np.clip(values, 0, None) 
    
    # ------------------------------------------------------------------
    #Geometric attenuation coefficients
    # ------------------------------------------------------------------
    # Extract the apparent broadband geometric attenuation
    # coefficient and its confidence bounds.
    valid_geom = np.isfinite(data_kgeo[:, 0]) & np.isfinite(data_kgeo[:, 1])
    data_kgeo = data_kgeo[valid_geom]

    if len(data_kgeo) == 0:
        raise ValueError("No exploitable data for kgeo")

    data_kgeo = data_kgeo[np.argsort(data_kgeo[:, 0])]
    
    # Interpolate geometric attenuation coefficients onto the
    # wavelength grid of the algal irradiance measurements.
    # Do not extrapolate beyond the available spectral range.
    kgeo = np.interp(
        wavelengths,
        data_kgeo[:, 0],
        data_kgeo[:, 1],
        left=np.nan,
        right=np.nan
        )
    #IC inf
    kgeo_inf = np.interp(
        wavelengths, data_kgeo[:, 0], data_kgeo[:, 2], left=np.nan, right=np.nan
    )
    #IC sup
    kgeo_sup = np.interp(
        wavelengths, data_kgeo[:, 0],data_kgeo[:, 3], left=np.nan, right=np.nan
    )
    
    # ------------------------------------------------------------------
    # Reference irradiance assignment
    # ------------------------------------------------------------------
    
    # Initialize arrays containing the optical path length
    # and reference irradiance associated with each measurement.
    
    z_alga = np.full_like(z, np.nan, dtype=float)
    
    I0_alga = np.full_like(values, np.nan, dtype=float)
    
    # Identify measurements suitable for parameter estimation.
    mask_alga_use = np.zeros(len(X), dtype=bool)
    
    # Create a metadata table to group measurements by biomass
    # concentration and illumination condition.
    
    metadata = pd.DataFrame({
        "X": X,
        "incident": incident_id,
        "z": z,
        "index": np.arange(len(X))
    })
    
    # Identify the reference measurement independently for
    # each biomass concentration and illumination condition.
    
    for (X_group, incident_group), group in metadata.groupby(
        ["X", "incident"],
        sort=False
    ):
        index = group["index"].to_numpy(dtype=int)
    
        if len(index) < 2:
            print(
                f"data ignored : "
                f"X={X_group}, intensity={incident_group}, "
                f"only {len(index)} points."
            )
            continue
    
        z_group = z[index]
        valid_z = np.isfinite(z_group)
    
        if not np.any(valid_z):
            continue
    
        valid_indexes = index[valid_z]
    
        # Select the measurement closest to the light source
        # as the reference measurement for each combination
        # of biomass concentration and illumination condition.
        ref_idx = valid_indexes[
            np.argmin(z[valid_indexes])
        ]
    
        z0 = z[ref_idx]
    
        # Extract the reference irradiance spectrum for the current group.
        I0_alga_group = values[:, ref_idx].copy()
    
        # Exclude the reference measurement from the fitting dataset.
        index_to_keep = valid_indexes[valid_indexes != ref_idx]

        # Calculate the optical path length relative to the reference.
        z_alga[index_to_keep] = z[index_to_keep] - z0

        # Assign the reference spectrum to each measurement.
        I0_alga[:, index_to_keep] = I0_alga_group[:, None]

        # Mark the associated measurements as usable.
        mask_alga_use[index_to_keep] = True
    
    # ------------------------------------------------------------------
    # 	Results initialization
    # ------------------------------------------------------------------
            
    results = pd.DataFrame(
        index=wavelengths,
        columns=[
            "ka (m²/kg)",
            "Conditional SE (m²/kg)",
            "Uncertainty_lower (m²/kg)",
            "Uncertainty_upper (m²/kg)",
            "R2",
            "Number of measurements"
            ],
        dtype=float
        )

    results.index.name = "Wavelength (nm) or coefficient"
    
    #creating  in advance list to calculate the determination coefficient
    
    I_exp_all = []
    I_pred_all = []
    # Initial guess for the algal attenuation coefficient
    # (m²/kg).
    initial_guess = 100
    
    # ------------------------------------------------------------------
    # 	Wavelength-dependent parameter estimation
    # ------------------------------------------------------------------
    
    for idx_lambda, lambda_ in enumerate(wavelengths):
        
        print (f"Processing wavelength {lambda_}")
        
        I_exp = values[idx_lambda, :]
        I0_lambda = I0_alga[idx_lambda, :]
        kgeo_lambda = kgeo[idx_lambda]
        if not np.isfinite(kgeo_lambda):
            print(f"No geometric attenuation coefficient at {lambda_} nm.")
            continue
        
        #removing all invalid data from the dataset

        valid = (
            mask_alga_use
            & np.isfinite(I_exp)
            & np.isfinite(I0_lambda)
            & np.isfinite(X)
            & np.isfinite(z_alga)
            & (I0_lambda > 0)
            & (X > 0)
            & (z_alga > 0)
            )
        
        # Require at least two valid measurements for parameter
        # estimation and uncertainty calculation.

        if np.sum(valid) < 2:
            continue

        X_valid = X[valid]
        z_valid = z_alga[valid]
        I0_valid = I0_lambda[valid]
        I_exp_valid = I_exp[valid]
        
        # Nonlinear least-squares optimization.

        res = least_squares(
            residuals_algal_attenuation,
            [initial_guess],
            args = (X_valid, z_valid, I0_valid, I_exp_valid, kgeo_lambda),
            bounds=(0, np.inf),
            method="trf"
        )
        
        # Skip unsuccessful optimizations.
        if not res.success:
            print(f"Optimization failed at {lambda_} nm: {res.message}")
            continue
        
        # Extract the fitted algal attenuation coefficient.
        
        ka = res.x[0]
        initial_guess = ka #Use the previously estimated coefficient as the initial guess for the next wavelength
        
        I_pred = algal_attenuation_model(X_valid, z_valid, I0_valid, ka, kgeo_lambda)

        results.loc[lambda_, "ka (m²/kg)"] = ka
        
        # ----------------------------------------------------------
        # Uncertainty estimation and propagation
        # ----------------------------------------------------------

        # Estimate the conditional and propagated uncertainties.
        se_ka, uncertainty_lower, uncertainty_upper = (
            algal_attenuation_uncertainty(
                res,
                z_valid,
                I_pred,
                kgeo_lambda,
                kgeo_inf[idx_lambda],
                kgeo_sup[idx_lambda]
                )
            )

        # Store the estimated coefficient and associated uncertainties.
        results.loc[lambda_] = [
            ka,
            se_ka,
            uncertainty_lower,
            uncertainty_upper,
            determination_coefficient(I_exp_valid, I_pred),
            len(I_exp_valid)
            ]

        # Store irradiance values for the global R² calculation.
        I_exp_all.append(I_exp_valid)
        I_pred_all.append(I_pred)
        
    # ----------------------------------------------------------
    # Spectrally averaged algal attenuation coefficient
    # ----------------------------------------------------------

    # Calculate the arithmetic mean of the wavelength-dependent
    # attenuation coefficients and their uncertainty bounds.

    Ka = results["ka (m²/kg)"].mean(skipna=False)
    
    Ka_lower = results["Uncertainty_lower (m²/kg)"].mean(
        skipna=False
        )
    
    Ka_upper = results["Uncertainty_upper (m²/kg)"].mean(
        skipna=False
        )
    
    # Store the spectrally averaged attenuation coefficient.
    results.loc["Ka"] = [
        Ka,
        np.nan,
        Ka_lower,
        Ka_upper,
        np.nan,
        np.nan
        ]
    
    # ----------------------------------------------------------
    # Apparent broadband algal attenuation coefficient
    # ----------------------------------------------------------

    # Integrate experimental and reference irradiance spectra
    # over the PAR range using the trapezoidal rule.

    I_exp_PAR = np.trapezoid(
        values,
        x=wavelengths,
        axis=0
        )

    I0_PAR = np.trapezoid(
        I0_alga,
        x=wavelengths,
        axis=0
        )
    
    # Select valid broadband irradiance measurements.
    valid_PAR = (
        mask_alga_use
        & np.isfinite(I_exp_PAR)
        & np.isfinite(I0_PAR)
        & np.isfinite(X)
        & np.isfinite(z_alga)
        & (I0_PAR > 0)
        & (X > 0)
        & (z_alga > 0)
        )
    
    # Initialize the broadband result row.
    results.loc["Ka_app"] = np.nan

    if np.sum(valid_PAR) >= 2:
        
        X_valid = X[valid_PAR]
        z_valid = z_alga[valid_PAR]
        I0_valid = I0_PAR[valid_PAR]
        I_exp_valid = I_exp_PAR[valid_PAR]

        # Estimate the apparent broadband attenuation coefficient.
        res_app = least_squares(
            residuals_algal_attenuation,
            x0=[100],
            args=(
                X_valid,
                z_valid,
                I0_valid,
                I_exp_valid,
                kgeo_app
                ),
            bounds=(0, np.inf),
            method="trf"
            )

        if res_app.success:

            Ka_app = res_app.x[0]

            # Calculate predicted broadband irradiance values.
            I_pred_PAR = algal_attenuation_model(
                X_valid,
                z_valid,
                I0_valid,
                Ka_app,
                kgeo_app
                )

            # Estimate and propagate parameter uncertainties.
            se_app, Ka_app_lower, Ka_app_upper = (
                algal_attenuation_uncertainty(
                    res_app,
                    z_valid,
                    I_pred_PAR,
                    kgeo_app,
                    kgeo_app_lower,
                    kgeo_app_upper
                )
            )

            # Store the apparent broadband attenuation coefficient.
            results.loc["Ka_app"] = [
                Ka_app,
                se_app,
                Ka_app_lower,
                Ka_app_upper,
                determination_coefficient(
                    I_exp_valid, I_pred_PAR
                    ),
                len(I_exp_valid)
            ]

        else:
            print(
                "Broadband optimization failed: "
                f"{res_app.message}"
                )

    else:
        print("Insufficient valid broadband measurements.")
        
    # ----------------------------------------------------------
    # Global model performance
    # ----------------------------------------------------------   
         
    if I_exp_all:
        I_exp_glob = np.concatenate(I_exp_all)
        I_pred_glob = np.concatenate(I_pred_all)

        R2_glob = determination_coefficient(I_exp_glob, I_pred_glob)
        print(f"R² global = {R2_glob:.4f} ({I_exp_glob.size} points)")
    else:
        R2_glob = np.nan
        print("Global R² could not be calculated: no valid measurements.")
        
    return results, R2_glob
    
# Microagal-Attenuation-coefficient
This repository provide Python scripts for the experimental determination of wavelength dependent attenuation coefficients in microalgal suspension using a modified Beer-Lambert model. 
excel file structure for kgeo determination : 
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

nb i0 : number of different incident light use for kgeo determination

how to use kgeo determination : 
# excel_file = 'path.xlsx'
# data = import_data(excel_file)
# res = kgeo_determination(data, nbi0)
# res.to_excel('res.xlsx')

expected return of the program : 
results : pd.DataFrame
        Estimated geometric attenuation coefficients,
        standard errors, approximate confidence intervals,
        coefficients of determination, and numbers of
        measurements used for parameter estimation.

excel file structure of spectral irradiance data for ka determination : 
            
            - First column: wavelength (nm), starting from row 4.
            - First row: Biomass concentration (g/L)
            - second row: distance from the reference measurement
            position (cm). 
            - Third row: illumination condition identifier
            (string or number). This identifier associates each
            irradiance measurement with its reference irradiance.
            - Subsequent rows: spectral irradiance at each
            wavelength (µW/cm²/nm).

excel file structure of kgeo data for ka determination : 
Expected file structure:
            
            -First column: wavelength (nm)
            -Second column: kgeo associated with the wavelength (m-1)
            -third column: lower bound of the 95% confidence interval of kgeo associated with the wavelength (m-1)
            -fourth column: upper bound of the 95% confidence interval of kgeo associated with the wavelength (m-1)

how to use ka determination :
# excel_file_kgeo = 'H:/Travail thèse/CSI/article/toute les data/kgeo spectral.xlsx'
# excel_file_attenuation_data = 'H:/Travail thèse/CSI/article/toute les data/all raw data nies 227.xlsx'
# data_kgeo = import_kgeo(excel_file_kgeo)
# data_attenuation =import_data(excel_file_attenuation_data)
# results, R2_glob = ka_determination (data_attenuation, data_kgeo)

expected return of the program :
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



**Associoated publication**
Manuscrit in preparation.

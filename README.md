# Microalgal attenuation coefficients

## Overview

This repository provides Python scripts for the experimental determination of wavelength-dependent light attenuation coefficients in microalgal suspensions using a modified Beer–Lambert model.

The method distinguishes between geometric attenuation associated with the experimental setup and attenuation caused by microalgae.

## Repository content

- `kgeo_determination.py`: Determination of geometric attenuation coefficients.
- `ka_determination.py`: Determination of algal attenuation coefficients.
- `requirements.txt`: Required Python libraries.
- example_data : dataset used for the determination of the geometric attenuation coefficient and the dataset used for the determination of the algal attenuation coefficient of _Chlorella vulgaris_ NIES227

## Installation

The following Python libraries are required:

- NumPy (version 2.0 or later)
- Pandas
- SciPy
- Openpyxl

The required libraries can be installed using:

```bash
pip install -r requirements.txt
```

## 1. Determination of geometric attenuation coefficients

### 1.1. Input Excel file structure

The Excel file containing the irradiance measurements must follow the structure described below:

- **First column:** Wavelength (nm), starting from row 4.
- **First row:** Distance from the reference measurement position (cm). Reference measurement columns must have a distance of 0.
- **Second row:** Illumination condition identifier (string or number). This identifier associates each irradiance measurement with its corresponding reference irradiance.
- **Third row:** Broadband irradiance over the photosynthetically active radiation (PAR) range (µW/cm²).
- **Subsequent rows:** Spectral irradiance at each wavelength (µW/cm²/nm).

The reference irradiance measurements must be placed in the first measurement columns, immediately after the wavelength column.

### 1.2. Input parameter

`nb_i0`: Number of reference irradiance measurements corresponding to the different illumination conditions used for geometric attenuation coefficient determination.

### 1.3. Example of use

```python
from kgeo_determination import import_data, kgeo_determination

excel_file = "geometric_irradiance.xlsx"
nb_i0 = 3  # Example: three illumination conditions

data = import_data(excel_file)

results = kgeo_determination(data, nb_i0)

results.to_excel("kgeo_results.xlsx")
```

### 1.4. Expected output

`results` (`pandas.DataFrame`):

The output table contains:

- Estimated geometric attenuation coefficients (m⁻¹).
- Standard errors (m⁻¹).
- Lower and upper bounds of the approximate 95% confidence intervals (m⁻¹).
- Coefficients of determination (R²).
- Numbers of measurements used for parameter estimation.

## 2. Determination of algal attenuation coefficients

### 2.1. Spectral irradiance Excel file structure

The Excel file containing the spectral irradiance measurements in microalgal suspensions must follow the structure described below:

- **First column:** Wavelength (nm), starting from row 4.
- **First row:** Biomass concentration (g/L).
- **Second row:** Measurement position (cm).
- **Third row:** Illumination condition identifier (string or number). This identifier associates each irradiance measurement with its corresponding reference irradiance.
- **Subsequent rows:** Spectral irradiance at each wavelength (µW/cm²/nm).

For each combination of biomass concentration and illumination condition, the measurement at the smallest distance is used as the reference irradiance.

### 2.2. Geometric attenuation coefficient Excel file structure

The Excel file containing the previously estimated geometric attenuation coefficients must follow the structure described below:

- **First column:** Wavelength (nm).
- **Second column:** Geometric attenuation coefficient associated with each wavelength (m⁻¹).
- **Third column:** Lower bound of the approximate 95% confidence interval (m⁻¹).
- **Fourth column:** Upper bound of the approximate 95% confidence interval (m⁻¹).

The file must also contain a row identified as `PAR` in the first column, containing the apparent broadband geometric attenuation coefficient and its associated confidence bounds.

This coefficient is required for the determination of the apparent broadband algal attenuation coefficient.

### 2.3. Example of use

```python
from ka_determination import (
    import_data,
    import_kgeo,
    ka_determination
)

excel_file_kgeo = "kgeo_spectral.xlsx"
excel_file_attenuation_data = "algal_irradiance.xlsx"

data_kgeo = import_kgeo(excel_file_kgeo)
data_attenuation = import_data(excel_file_attenuation_data)

results, R2_glob = ka_determination(
    data_attenuation,
    data_kgeo
)

results.to_excel("ka_results.xlsx")

print(f"Global spectral R² = {R2_glob:.4f}")
```

### 2.4. Expected output

`results` (`pandas.DataFrame`):

The output table contains:

- Wavelength-dependent algal attenuation coefficients (m²/kg).
- Spectrally averaged algal attenuation coefficient (m²/kg).
- Apparent broadband algal attenuation coefficient (m²/kg).
- Conditional standard errors (m²/kg).
- Lower and upper bounds of the combined uncertainty intervals (m²/kg).
- Coefficients of determination (R²).
- Numbers of measurements used for parameter estimation.

These quantities are provided where applicable.

`R2_glob` (`float`):

Global coefficient of determination calculated from all valid experimental and predicted spectral irradiance values.

## 3. Uncertainty estimation

Parameter uncertainty is estimated using a local linear approximation of the nonlinear least-squares model.

For algal attenuation coefficients, uncertainty associated with the previously estimated geometric attenuation coefficients is propagated using a local sensitivity analysis.

The combined uncertainty intervals do not necessarily correspond to exact 95% confidence intervals.

The uncertainty associated with biomass concentration, measurement position, and reference irradiance is not explicitly propagated.

## 4. Associated publication

Manuscript in preparation.

# GHA-ASGM-Research
OBIA Random Forest land-cover classification of Sentinel-2 imagery and logistic regression modelling of transitions into artisanal and small-scale gold mining (ASGM) in the Pra, Ankobra, and Tano catchments, Ghana (2020–2024).

# Mapping land-cover change and ASGM expansion in Ghana

Code for a remote sensing study of land-cover change and the spread of artisanal and small-scale gold mining (ASGM) in the Pra, Ankobra, and Tano catchments of Ghana, 2020–2024. The work is part of the PhD research *Social-Ecological Impacts of Artisanal and Small-Scale Gold Mining (ASGM) in Ghana*.

## Overview

1. **Image preparation:** Annual Sentinel-2 mosaics (January–December composites) sourced from sentinel-2 global mosaic hub (S2GM).
2. **Segmentation:** Image objects are created from the red, green,  blue and NIR bands.
3. **Classification:** A supervised Random Forest model assigns each object to one of four classes: vegetation, built-up, ASGM, and waterbodies.
4. **Change analysis:** Transition matrices and maps for 2020–2024.
5. **Transition modelling:** Binary logistic regression of change from any non-mining class (0) to ASGM (1).
   - Predictors: distance to rivers and roads, land cover, geology, soil texture, elevation, TPI, DEM, and population density.
   - Calibration on 2020–2022 and temporal validation on 2022–2024.
   - Spatial thinning using Moran's I to reduce spatial autocorrelation.

## Repository structure

    ├── scripts/            # R and Google Earth Engine code
    ├── data_dictionary/    # Variable descriptions and units
    ├── figures/            # Output figures
    ├── CITATION.cff
    └── README.md

## Data

Input data and outputs are archived on Zenodo: [DOI link]

Coordinate reference system: WGS 84 / UTM Zone 30N (EPSG:32630).

## Requirements

- R packages: terra, sf, gstat, spdep, pROC, broom, dplyr, ggplot2
- Google Earth Engine account (for predictor processing)
- QGIS (for map layouts)

## Citation
If you use this code, please cite: [Author, Year, Zenodo DOI]. See `CITATION.cff`.

## Licence
MIT for code

## Contact
Docia Agyapong, university of Amsterdam, d.agyapong@uva.nl

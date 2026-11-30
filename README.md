# FLUXNET nighttime energy balance closure

Analysis code for the manuscript with the working title:

**Conservative Bowen ratio preservation closure correction considering nighttime imbalance**

## Purpose

This project will develop and evaluate an alternative Bowen ratio energy balance closure correction that accounts for nighttime energy imbalance using FLUXNET observations. The analysis is intended to support a letter manuscript for Geophysical Research Letters (GRL).

All analysis code will be written in R, with English comments and documentation, and organized for readability and public release. Method definitions, quality-control criteria, required packages, and reproducible analysis steps will be documented as scripts are added.

## Project status

This repository currently contains the RStudio project and initial documentation. No analysis scripts or results have been generated yet.

## Data

Download the required FLUXNET data from [the FLUXNET data portal](https://data.fluxnet.org/data/) and extract the downloaded archives into a local directory. Data access, use, and citation must follow the requirements of the selected data products.

The extracted data can be stored outside this repository. Future scripts will provide a configurable input directory so that each user can point the analysis to their own extracted data.

For the initial local setup, the extracted data directory is:

```text
D:/FLUXNET_DATA_20261130/extracted
```

This path is an example for the current workstation, not a required location for other users. Raw FLUXNET data are not included in this repository. The selected products, sites, time periods, and variable requirements will be documented when the analysis workflow is added.

## Getting started

1. Install R and RStudio.
2. Download and extract the required FLUXNET data into a local directory.
3. Open `FLUXNET_EBC_nighttime_method.Rproj` in RStudio.
4. Once the analysis scripts are available, configure the extracted-data path and follow the execution order documented here.

The project opens without restoring a saved R workspace and does not save the workspace on exit. Analysis scripts and generated results will be stored within this project; raw input data will remain in the separately configured data directory.

## Reproducibility

As the workflow develops, this README will be updated with package requirements, script execution order, method details, output locations, and software/session information needed to reproduce the manuscript results.

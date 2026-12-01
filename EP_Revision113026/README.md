Multi-scale Explainable GeoAI for Autism Prevalence

This repository contains the analytical code and datasets used during the revision of the manuscript entitled “A Multi-scale Explainable GeoAI Framework for Discovering Spatiotemporal Heterogeneity in Environmental Profiles Associated with Autism Prevalence,” submitted to Environmental Pollution.

Authors: Yanni Cao, Shannon Pothier, and Jianyong Wu

Repository Contents

ASD_GeoAI_01_Variable_and_12_Model_Selection.ipynb: Predictor selection, model development, and comparison of 12 machine learning algorithms.

ASD_GeoAI_02_XGBoost_Spatial_CV_SHAP_LIME.ipynb: XGBoost modeling, spatial and temporal validation, SHAP and LIME analyses, and sensitivity analyses.

ASD_GeoAI_03_30 Predictors_Correlation_Heatmap.ipynb: Correlation analysis and visualization of the 30 selected predictors.

ASD_GeoAI_GAMM_GEE.R: Complementary statistical analyses using GAMMs and GEEs, including spatially varying PM2.5 associations.

autism_fulldata041926.csv: School-district-level ASD, environmental, and sociodemographic data for New York State, 2010–2022.

ASD_recommended_30_predictors.csv: List of the 30 predictors used in the revised analysis.

Usage

The Python notebooks and R script support the reproducibility and transparency of the revised analyses. Additional spatial analyses and mapping were conducted using ArcGIS Pro.

The findings represent district-level predictive contributions and ecological associations rather than individual-level or causal effects.

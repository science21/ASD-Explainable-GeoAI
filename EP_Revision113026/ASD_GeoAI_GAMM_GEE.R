# ============================================================================
# R supplementary analyses for the submitted ASD explainable GeoAI study
# ENVPOL-D-26-09234R2 | GAMM, GEE, and spatially varying PM2.5 analysis
# Machine learning, XGBoost, SHAP, and spatial cross-validation are in Python.
# GIS/ArcGIS Local Moran clustering of signed SHAP values is not run here.
# Area-level associations are not individual-level causal effects.
# ============================================================================

# STEP 1. Install/load required packages and configure file names
# install.packages(c('mgcv','sf','spdep','geepack')) # install if needed; splines is a base R recommended package
library(mgcv)
library(sf)
library(spdep)
library(geepack)
library(splines)
set.seed(42)

# Set these paths to your local input files, or override using environment variables.
# Input data and outputs are not distributed with the public code repository.
DATA_FILE <- Sys.getenv('ASD_DATA_FILE', unset='autism_fulldata041926.csv')
FEATURE_FILE <- Sys.getenv('ASD_FEATURE_FILE', unset='ASD_recommended_30_predictors.csv')
OUTPUT_DIR <- Sys.getenv('ASD_R_OUTPUT_DIR', unset='ASD_R_review_step_by_step_results')
dir.create(OUTPUT_DIR, showWarnings=FALSE, recursive=TRUE)

if (!file.exists(DATA_FILE)) stop('Cannot find DATA_FILE: ', DATA_FILE)
if (!file.exists(FEATURE_FILE)) stop('Cannot find FEATURE_FILE: ', FEATURE_FILE)

# STEP 2. Read 30-predictor file and the school-district/year data
feature_table <- read.csv(FEATURE_FILE, stringsAsFactors=FALSE, check.names=FALSE)
if ('feature' %in% names(feature_table)) {
  features <- trimws(as.character(feature_table$feature))
} else if ('variable' %in% names(feature_table)) {
  features <- trimws(as.character(feature_table$variable))
} else {
  stop('FEATURE_FILE must have a column named feature or variable')
}
features[features == 'Elevation (ft)'] <- 'Elevation_ft'
features <- unique(features[nzchar(features) & !is.na(features)])
if (length(features) != 30) stop('Expected 30 distinct predictors; found ',length(features))
if ('female_percent' %in% features) stop('Remove female_percent; male_percent is the chosen sex-composition indicator')
if (!'male_percent' %in% features) stop('Expected male_percent in 30-feature file')

D <- read.csv(DATA_FILE, check.names=FALSE, colClasses=c(GEOID='character'))
if ('Elevation (ft)' %in% names(D) && !'Elevation_ft' %in% names(D)) {
  names(D)[names(D)=='Elevation (ft)'] <- 'Elevation_ft'
}
required <- unique(c('GEOID','Year','Longitude','Latitude','Autism','Total Students',features))
if (length(setdiff(required,names(D))) > 0) {
  stop('Missing dataset columns: ', paste(setdiff(required,names(D)),collapse=', '))
}
for (v in setdiff(required,'GEOID')) D[[v]] <- suppressWarnings(as.numeric(D[[v]]))

# STEP 3. Define the identical analysis sample for all statistical models
D <- D[complete.cases(D[,required]) &
       D$Year >= 2010 & D$Year <= 2022 &
       D[['Total Students']] > 0 &
       D$Autism >= 0 & D$Autism <= D[['Total Students']] &
       D$Latitude >= 40 & D$Latitude <= 46 &
       D$Longitude >= -81 & D$Longitude <= -70, ]
D <- D[order(D$GEOID,D$Year), ]
if (anyDuplicated(D[,c('GEOID','Year')])) stop('Duplicated GEOID/year records')
if (any(D$Autism != round(D$Autism))) stop('Autism count must be integer')
D$count <- as.integer(D$Autism)
D$enroll <- D[['Total Students']]
D$district <- factor(D$GEOID)
D$Year <- as.integer(D$Year)
D$Year_factor <- factor(D$Year)
D$prevalence_per_1000 <- 1000 * D$count / D$enroll

# Albers equal-area projected coordinates, kilometers (EPSG:5070)
centroids <- st_as_sf(D, coords=c('Longitude','Latitude'), crs=4326, remove=FALSE)
xy <- st_coordinates(st_transform(centroids,5070))/1000
D$x_km <- xy[,1]
D$y_km <- xy[,2]

cat('Analysis records:',nrow(D),'| Districts:',nlevels(D$district),'\n')
write.csv(data.frame(records=nrow(D), districts=nlevels(D$district),
                     first_year=min(D$Year), last_year=max(D$Year)),
          file.path(OUTPUT_DIR,'01_sample_overview.csv'),row.names=FALSE)

# STEP 4. Define the GAMM specification
# Land cover percentages sum to approximately 100%; omit one as a reference.
landcover <- c('Developed_percent','Forest_percent','Pasture_crops_percent',
               'Wetland_percent','Water_percent','Barren_percent',
               'Shrub_percent','Grass_percent')
if (!all(landcover %in% features)) stop('Check land-cover fields in feature list')
landcover_error <- max(abs(rowSums(D[,landcover])-100))
if (landcover_error > 0.02) stop('Land-cover percentages do not sum to 100; check input units')

focal <- c('PM25','Pop_density','Forest_percent',
           'Bachelor_plus_percent','hispanic_percent')
if (!all(focal %in% features)) stop('A focal predictor is missing')
gamm_predictors <- setdiff(features, 'Grass_percent')
linear_predictors <- setdiff(gamm_predictors,focal)
# Include nonlinear global associations for the five prespecified focal terms.
global_terms <- paste0('s(',focal,', k=5)')
linear_terms <- paste0('`',linear_predictors,'`')
common_terms <- c(global_terms,linear_terms,'s(Year,k=8)','offset(log(enroll))')

# STEP 5. Fit baseline NB GAMM (no district or spatial effects)
formula_baseline <- as.formula(paste('count ~',paste(common_terms,collapse=' + ')))
model_baseline <- bam(formula_baseline,data=D,family=nb(),method='fREML',
                      discrete=TRUE,select=TRUE,nthreads=2)
saveRDS(model_baseline,file.path(OUTPUT_DIR,'05_baseline_GAMM.rds'))

# STEP 6. Add school-district random intercepts (same observations/covariates)
formula_district <- update(formula_baseline, . ~ . + s(district,bs='re'))
model_district <- bam(formula_district,data=D,family=nb(),method='fREML',
                      discrete=TRUE,select=TRUE,nthreads=2)
saveRDS(model_district,file.path(OUTPUT_DIR,'06_district_GAMM.rds'))

# STEP 7. Add a smooth geographic baseline trend
formula_spatial <- update(formula_district, . ~ . + s(x_km,y_km,bs='tp',k=60))
model_spatial <- bam(formula_spatial,data=D,family=nb(),method='fREML',
                     discrete=TRUE,select=TRUE,nthreads=2)
saveRDS(model_spatial,file.path(OUTPUT_DIR,'07_spatial_GAMM.rds'))

# STEP 8. Compare GAMM fits (descriptive model adequacy)
fit_models <- list(baseline=model_baseline,district=model_district,
                   spatial=model_spatial)
model_fit <- data.frame(model=names(fit_models),N=nrow(D),
                        AIC=NA_real_,deviance_explained=NA_real_,
                        Pearson_dispersion=NA_real_)
for (i in seq_along(fit_models)) {
  m <- fit_models[[i]]
  resid <- as.numeric(residuals(m,type='pearson'))
  model_fit$AIC[i] <- as.numeric(AIC(m))
  model_fit$deviance_explained[i] <- summary(m)$dev.expl
  model_fit$Pearson_dispersion[i] <- sum(resid^2)/df.residual(m)
}
print(model_fit)
write.csv(model_fit,file.path(OUTPUT_DIR,'08_GAMM_model_comparison.csv'),row.names=FALSE)
capture.output({
  cat('BASELINE\n');print(summary(model_baseline))
  cat('\nDISTRICT EFFECTS\n');print(summary(model_district))
  cat('\nDISTRICT + SPATIAL EFFECTS\n');print(summary(model_spatial))
  cat('\nCONCURVITY (SPATIAL MODEL)\n');print(concurvity(model_spatial,full=TRUE))
  cat('\nSMOOTH BASIS CHECK\n');print(k.check(model_spatial))
},file=file.path(OUTPUT_DIR,'08_GAMM_summaries_and_diagnostics.txt'))

# STEP 9. Within-district lag-1 correlation of GAMM Pearson residuals
D$resid_baseline <- as.numeric(residuals(model_baseline,type='pearson'))
D$resid_district <- as.numeric(residuals(model_district,type='pearson'))
D$resid_spatial <- as.numeric(residuals(model_spatial,type='pearson'))
resid_names <- c('resid_baseline','resid_district','resid_spatial')
lag_results <- data.frame(model=character(),N_pairs=integer(),lag1_r=double())
for (resid_name in resid_names) {
  early <- D[,c('GEOID','Year',resid_name)]
  late <- early
  late$Year <- late$Year-1L
  joined <- merge(early,late,by=c('GEOID','Year'),suffixes=c('_early','_late'))
  lag_results <- rbind(lag_results,
       data.frame(model=resid_name,N_pairs=nrow(joined),
         lag1_r=cor(joined[[paste0(resid_name,'_early')]],
                    joined[[paste0(resid_name,'_late')]])))
}
print(lag_results)
write.csv(lag_results,file.path(OUTPUT_DIR,'09_GAMM_residual_lag1.csv'),row.names=FALSE)

# STEP 10. Annual residual Moran's I for GAMM sensitivity analysis ONLY
# Do not confuse residual Moran's I with the ArcGIS Pro Local Moran's I on SHAP.
# Use symmetric k=8 nearest-neighbor weights for the global residual statistic.
moran_results <- data.frame(model=character(),year=integer(),
                            Moran_I=double(),permutation_p=double())
for (yr in sort(unique(D$Year))) {
  one_year <- D[D$Year==yr,]
  neighbors <- knn2nb(knearneigh(as.matrix(one_year[,c('x_km','y_km')]),k=8),sym=TRUE)
  weights <- nb2listw(neighbors,style='B',zero.policy=TRUE)
  for (resid_name in resid_names) {
    test <- moran.mc(one_year[[resid_name]], weights, nsim=999,
                     alternative='two.sided',zero.policy=TRUE)
    moran_results <- rbind(moran_results,
      data.frame(model=resid_name,year=yr,
                 Moran_I=as.numeric(test$statistic),permutation_p=test$p.value))
  }
}
write.csv(moran_results,file.path(OUTPUT_DIR,'10_GAMM_annual_global_Moran.csv'),row.names=FALSE)
print(aggregate(Moran_I ~ model,data=moran_results,FUN=mean))

# STEP 11. GEE working-correlation sensitivity (11 selected covariates)
# This deliberately follows the original reduced, stable GEE specification;
# GEE is not a second 30-predictor machine-learning model.
gee_formula <- count ~ ns(PM25,df=3) + ns(Pop_density,df=3) +
  ns(Forest_percent,df=3) + ns(Bachelor_plus_percent,df=3) +
  ns(hispanic_percent,df=3) + Median_household_income +
  Below_poverty_percent + Age65to74_percent + male_percent +
  tdmean_c + Elevation_ft + Year_factor + offset(log(enroll))
model_gee_independence <- geeglm(gee_formula, data=D, id=district, waves=Year,
  family=poisson('log'),corstr='independence',std.err='san.se',
  control=geese.control(maxit=100))
model_gee_ar1 <- geeglm(gee_formula, data=D, id=district, waves=Year,
  family=poisson('log'),corstr='ar1',std.err='san.se',
  control=geese.control(maxit=100))
saveRDS(model_gee_independence,file.path(OUTPUT_DIR,'11_GEE_independence.rds'))
saveRDS(model_gee_ar1,file.path(OUTPUT_DIR,'11_GEE_AR1.rds'))

# STEP 12. Joint 3-degree-of-freedom Wald test for the PM2.5 spline
gee_results <- data.frame(correlation=c('independence','AR1'),
                          PM25_chisq=NA_real_,PM25_df=3L,
                          PM25_p=NA_real_,working_alpha=NA_real_)
for (i in 1:2) {
  gee_model <- if (i==1) model_gee_independence else model_gee_ar1
  beta <- coef(gee_model)
  vc <- vcov(gee_model)
  pm25_idx <- which(startsWith(names(beta),'ns(PM25,'))
  if (length(pm25_idx)!=3) stop('Unexpected PM2.5 spline coefficient names')
  wald <- as.numeric(crossprod(beta[pm25_idx],
                     solve(vc[pm25_idx,pm25_idx,drop=FALSE],beta[pm25_idx])))
  gee_results$PM25_chisq[i] <- wald
  gee_results$PM25_p[i] <- pchisq(wald,df=3,lower.tail=FALSE)
  if (i==2) gee_results$working_alpha[i] <- as.numeric(gee_model$geese$alpha[1])
}
print(gee_results)
write.csv(gee_results,file.path(OUTPUT_DIR,'12_GEE_PM25_correlation_sensitivity.csv'),row.names=FALSE)
capture.output({
  print(summary(model_gee_independence))
  cat('\nAR1 GEE\n');print(summary(model_gee_ar1))
},file=file.path(OUTPUT_DIR,'12_GEE_model_summaries.txt'))

# STEP 13. Spatially varying PM2.5 coefficient GAMM (Reviewer 1 Comment 4)
# Keep the existing global PM2.5 smooth and all covariates; the by-location
# smooth represents a spatial modification of the adjusted PM2.5 association.
PM25_mean <- mean(D$PM25)
PM25_sd <- sd(D$PM25)
if (!is.finite(PM25_sd) || PM25_sd==0) stop('Invalid PM2.5 variation')
D$PM25_z <- (D$PM25 - PM25_mean)/PM25_sd
formula_varying <- update(formula_spatial,
  . ~ . + s(x_km,y_km,by=PM25_z,bs='tp',k=30))
model_varying <- bam(formula_varying,data=D,family=nb(),
                     method='fREML',discrete=TRUE,select=TRUE,nthreads=2)
saveRDS(model_varying,file.path(OUTPUT_DIR,'13_PM25_spatially_varying_GAMM.rds'))

# STEP 14. Compare the common and spatially varying PM2.5 associations
c4_models <- list(common_PM25=model_spatial,varying_PM25=model_varying)
c4_comparison <- data.frame(model=names(c4_models),N=nrow(D),
                            AIC=NA_real_,deviance_explained=NA_real_)
for (i in seq_along(c4_models)) {
  c4_comparison$AIC[i] <- as.numeric(AIC(c4_models[[i]]))
  c4_comparison$deviance_explained[i] <- summary(c4_models[[i]])$dev.expl
}
c4_comparison$delta_AIC <- c4_comparison$AIC - c4_comparison$AIC[1]
print(c4_comparison)
write.csv(c4_comparison,file.path(OUTPUT_DIR,'14_PM25_varying_model_comparison.csv'),row.names=FALSE)
capture.output({
  cat('SPATIALLY VARYING COEFFICIENT MODEL\n');print(summary(model_varying))
  cat('\nCONCURVITY\n');print(concurvity(model_varying,full=TRUE))
  cat('\nBASIS CHECK\n');print(k.check(model_varying))
},file=file.path(OUTPUT_DIR,'14_PM25_varying_diagnostics.txt'))

# STEP 15. Export adjusted PM2.5 rate ratios at actual district locations
# Compare predictions for a one-SD increase centered at median PM2.5;
# all other covariates stay fixed. Values are adjusted ecological associations.
location_rows <- D[!duplicated(D$GEOID), ]
location_rows <- location_rows[order(location_rows$GEOID), ]
low <- location_rows
high <- location_rows
low$PM25 <- median(D$PM25) - 0.5*PM25_sd
high$PM25 <- median(D$PM25) + 0.5*PM25_sd
low$PM25_z <- (low$PM25-PM25_mean)/PM25_sd
high$PM25_z <- (high$PM25-PM25_mean)/PM25_sd
X_low <- predict(model_varying,newdata=low,type='lpmatrix')
X_high <- predict(model_varying,newdata=high,type='lpmatrix')
X_diff <- X_high-X_low
coef_vec <- coef(model_varying)
cov_matrix <- vcov(model_varying,unconditional=TRUE)
log_RR <- as.numeric(X_diff%*%coef_vec)
se_log_RR <- sqrt(pmax(0,rowSums((X_diff%*%cov_matrix)*X_diff)))

PM25_surface <- data.frame(GEOID=location_rows$GEOID,
  Longitude=location_rows$Longitude,Latitude=location_rows$Latitude,
  PM25_SD=PM25_sd,log_RR=log_RR,
  RR=exp(log_RR),RR_lower95=exp(log_RR-1.96*se_log_RR),
  RR_upper95=exp(log_RR+1.96*se_log_RR))
write.csv(PM25_surface,file.path(OUTPUT_DIR,'15_PM25_adjusted_RR_by_district.csv'),row.names=FALSE)

# STEP 16. Optional point map for quick review of the R results
# This is NOT an ArcGIS Local Moran's I cluster map.
png(file.path(OUTPUT_DIR,'16_PM25_adjusted_RR_district_points.png'),
    width=1800,height=1350,res=220)
point_palette <- colorRampPalette(c('#2166ac','#f7f7f7','#b2182b'))(101)
point_index <- pmax(1,pmin(101,round(1+100*(log_RR-min(log_RR))/
                                         max(1e-10,diff(range(log_RR))))))
plot(PM25_surface$Longitude,PM25_surface$Latitude,pch=19,cex=0.7,
     col=point_palette[point_index],xlab='Longitude',ylab='Latitude',
     main='Adjusted PM2.5 association by school district\n(rate ratio per one SD)')
legend('bottomleft',legend=c('Lower','Mid','Higher'),pch=19,
       col=point_palette[c(1,51,101)],bty='n')
dev.off()

cat('\nCompleted R reviewer analyses. Results saved in:',OUTPUT_DIR,'\n')

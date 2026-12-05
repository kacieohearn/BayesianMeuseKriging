# Authors: Kacie O'Hearn, Kim Magee
set.seed(0)

if(!requireNamespace("pak", quietly = TRUE)){
  install.packages("pak")
}

# register inla repo 
pak::repo_add(INLA = "https://inla.r-inla-download.org/R/stable")

# install packages if not already installed
pak::pkg_install(c(
  "sp",
  "maps", 
  "lattice", 
  "tidyverse", 
  "geoR",
  "gstat",
  "gt" 
))

if (!requireNamespace("INLA", quietly = TRUE)) {
  install.packages(
    "INLA",
    repos = c(
      INLA = "https://inla.r-inla-download.org/R/stable",
      CRAN = "https://cloud.r-project.org"
    ),
    type = "win.binary",
    dependencies = TRUE
  )
}
# loading packages
library(sp)
library(maps)
library(sf)
library(lattice)
library(tidyverse)
library(geoR)
library(gstat)
library(gt)
library(INLA)

# loading data
data(meuse)
data(meuse.grid)

########## Data visualization ################

plot(density(meuse$lead)) # right skewed...will try log transformation to satisfy normal assumptions
plot(density(log(meuse$lead))) #better!

# configuring meuse dataset
coordinates(meuse) <- ~ x + y
proj4string(meuse) <- CRS("epsg:28992")

# configure meuse grid dataset (has distance from meuse river pre-calculated for each location)
data(meuse.grid)
coordinates(meuse.grid) <- ~ x + y
proj4string(meuse.grid) <- CRS("epsg:28992")
gridded(meuse.grid) <- TRUE

meuse.grid.poly <- as(meuse.grid, "SpatialPolygons") # making meuse.grid belong to the SpatialPolygons class
meuse.bdy <- surveillance::unionSpatialPolygons(meuse.grid.poly)

#png("meuse_point_locs.png")
plot(meuse.bdy)
plot(meuse, add = TRUE, pch = 1)
#dev.off()

# plotting distance to river
#png("dist_to_river.png")
print(spplot(meuse, "dist.m", do.log = FALSE, colorkey = TRUE))
#dev.off()

# plotting lead concentration
#png("lead_concentration.png")
print(spplot(meuse, "lead", do.log = TRUE, colorkey = FALSE))
#dev.off()

#png("lead_concentration_bubble.png")
print(bubble(meuse, "lead", do.log = TRUE, key.space = "bottom"))
#dev.off()


# fitting frequentist models just to see what they predict
lead.lm <- lm(log(lead) ~ sqrt(dist), data = meuse)
summary(lead.lm) # dist to river is significant as expected

meuse$fitted.lead = predict(lead.lm, data = meuse)
meuse$fitted.lead = meuse$fitted.lead - mean(meuse$fitted.lead)

meuse$resid.lead = residuals(lead.lm)

#png("fittedvals_resids.png")
print(spplot(meuse, c("fitted.lead", "resid.lead")))
#dev.off()


# looking at empirical variogram
meuse_geodat <- as.geodata(
  data.frame(
    coords = coordinates(meuse),
    data = resid(lead.lm)
  )
)

empirical_variog <- variog(meuse_geodat, max.dist = 1500, estimator.type = 'classical')

png("empirical_vario.png")
plot(empirical_variog, main = "Semivariogram")
dev.off()

# checking for presence of anisotropy 
plot(variogram(lead ~ dist, data=meuse, alpha=c(0,45,90,135)))  # looks good enough


############ Kriging with INLA ################

# INLA (Integrated Nested Laplace Approximation) will be used to fit a bayesian prediction surface to our data. 

# getting our meuse boundary
meuse.grid.poly <- as(meuse.grid, "SpatialPolygons")
meuse.boundary <- surveillance::unionSpatialPolygons(meuse.grid.poly)
plot(meuse.boundary)

# adding a mesh over this region
boundary.pts <- meuse.boundary@polygons[[1]]@Polygons[[1]]@coords # getting coords of boundary points
mesh <- fmesher::fm_mesh_2d_inla(loc = meuse@coords,
                                 loc.domain = boundary.pts, 
                                 max.edge = c(150, 500), # 150 length of triangles inside boundary, 500 length outside boundary
                                 offset = c(100, 250)) # 100 inner extension of mesh around meuse boundary, 250 outer extension

# plotting mesh and adding the meuse boundary and observation points
#png("mesh.png")
plot(mesh)
plot(meuse.boundary, add = TRUE, col = rgb(0, 0, 1, 0.25), lwd = 2) # meuse boundary
points(meuse@coords, pch = 16, col = rgb(1,0,0,0.2), cex = 0.9) # observation points
#dev.off()


# Prior sensitivity tests

######## Sensitivity of range prior #######
sqrt(.3)
# Short-range prior  
spde_short_range <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5, 
  prior.range = c(500, 0.05), # P(phi < 500m) = 0.05
  prior.sigma = c(0.5, 0.05) # P(sigma > sqrt(0.35)) = 0.05
)

# Medium-range prior
spde_medium_range <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5,
  prior.range = c(1000, 0.05), # P(phi < 1000m) = 0.05
  prior.sigma = c(0.5, 0.05)
)

# Long-range prior
spde_long_range <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5,
  prior.range = c(2000, 0.05), # P(phi < 2000m) = 0.05 
  prior.sigma = c(0.5, 0.05)
)


######### Sensitivity of sigma (sqrt of partial sill) priors ###########

spde_small_sigma <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5,
  prior.range = c(1000, 0.05), # P(phi < 500m) = 0.05
  prior.sigma = c(sqrt(0.05), 0.05) # P(sigma > 0.1^2) = 0.05
)

spde_medium_sigma <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5,
  prior.range = c(1000, 0.05), # P(phi < 500m) = 0.05
  prior.sigma = c(sqrt(0.5), 0.05) # P(sigma > 0.5^2) = 0.05
)

spde_large_sigma <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5,
  prior.range = c(1000, 0.05), # P(phi < 500m) = 0.05
  prior.sigma = c(1, 0.05) # P(sigma > 1) = 0.05
)



####### INLA structural setup

meuse$loglead <- log(meuse$lead) # making output variable explicit in dataframe

# Observation matrix (maps spatial field to our observed locations)
A_matrix <- inla.spde.make.A( # 155 x n_mesh matrix
  mesh = mesh,
  loc = coordinates(meuse)
)

# Prediction matrix (maps spatial field to grid of locations in the study area)
A.pred <- inla.spde.make.A( # n_grid x n_mesh matrix
  mesh = mesh,
  loc = coordinates(meuse.grid)
)

# Spatial index (tells INLA how to organize the latent spatial random effects)
s.index <- inla.spde.make.index(
  name = "spatial.field",
  n.spde = spde_short_range$n.spde
)

# Model stack (organizes all the model parts properly for INLA)
stack.modelfit <- inla.stack(
  data = list(loglead = meuse$loglead),
  A = list(A_matrix, 1),
  effects = list(
    s.index,
    data.frame(
      Intercept = 1,
      dist = meuse$dist
    )
  ),
  tag = "data"
)

# Prediction stack
stack.pred <- inla.stack(
  data = list(loglead = NA), # we don't know lead concentrations at predicted locations!
  A = list(A.pred, 1),
  effects = list(
    s.index,
    data.frame(
      Intercept = 1,
      dist = meuse.grid$dist
    )
  ),
  tag = "pred"
)

# combining the model and prediction stacks
join.stack <- inla.stack(stack.modelfit, stack.pred)


# function that fits the same model under whichever SPDE prior we provide
fit_spatial_model <- function(spde) {
  
  inla(
    loglead ~ -1 + Intercept + dist +
      f(spatial.field, model = spde),
    
    data = inla.stack.data(join.stack),
    
    control.predictor = list(
      A = inla.stack.A(join.stack),
      compute = TRUE
    ),
    
    control.compute = list(
      cpo = TRUE,
      dic = TRUE
    ),
    
    family = "gaussian"
  )
}

fit_short_range <- fit_spatial_model(spde_short_range)
fit_medium_range <- fit_spatial_model(spde_medium_range)
fit_long_range <- fit_spatial_model(spde_long_range)

fit_small_sigma <- fit_spatial_model(spde_small_sigma)
fit_medium_sigma <- fit_spatial_model(spde_medium_sigma)
fit_large_sigma <- fit_spatial_model(spde_large_sigma)

summary(fit_short_range)
summary(fit_medium_range)
summary(fit_long_range)


# prior sensitivity for sigma

# fixed effects
fit_small_sigma$summary.fixed
fit_medium_sigma$summary.fixed
fit_large_sigma$summary.fixed


# prior sensitivity for range

# fixed effects
fit_short_range$summary.fixed
fit_medium_range$summary.fixed
fit_long_range$summary.fixed

# hyperparams
# Range sensitivity
fit_short_range$summary.hyperpar
fit_medium_range$summary.hyperpar
fit_long_range$summary.hyperpar

# Sigma sensitivity
fit_small_sigma$summary.hyperpar
fit_medium_sigma$summary.hyperpar
fit_large_sigma$summary.hyperpar


# Making nice summary tables of results

# Extract posterior summaries from an INLA model
extract_results <- function(model, model_name, range_prior, sigma_prior) {
  
  fixed <- model$summary.fixed
  hyper <- model$summary.hyperpar
  
  # Identify spatial range and standard deviation rows
  range_row <- grep("Range", rownames(hyper), ignore.case = TRUE)
  sigma_row <- grep("Stdev|SD", rownames(hyper), ignore.case = TRUE)
  
  tibble(
    Model = model_name,
    Range_prior = range_prior,
    Sigma_prior = sigma_prior,
    
    Intercept = fixed["Intercept", "mean"],
    Intercept_lower = fixed["Intercept", "0.025quant"],
    Intercept_upper = fixed["Intercept", "0.975quant"],
    
    Dist = fixed["dist", "mean"],
    Dist_lower = fixed["dist", "0.025quant"],
    Dist_upper = fixed["dist", "0.975quant"],
    
    Range = hyper[range_row[1], "mean"],
    Range_lower = hyper[range_row[1], "0.025quant"],
    Range_upper = hyper[range_row[1], "0.975quant"],
    
    Sigma = hyper[sigma_row[1], "mean"],
    Sigma_lower = hyper[sigma_row[1], "0.025quant"],
    Sigma_upper = hyper[sigma_row[1], "0.975quant"],
    
    DIC = model$dic$dic
  )
}

# Combine all six models
sensitivity_results <- bind_rows(
  
  # Range prior sensitivity
  extract_results(fit_short_range, "Short range", 500, 0.5),
  extract_results(fit_medium_range, "Medium range", 1000, 0.5),
  extract_results(fit_long_range, "Long range", 2000, 0.5),
  
  # Sigma prior sensitivity
  extract_results(fit_small_sigma, "Small sigma", 1000, 0.05),
  extract_results(fit_medium_sigma, "Medium sigma", 1000, 0.5),
  extract_results(fit_large_sigma, "Large sigma", 1000, 1)
)

table_formatted <- sensitivity_results %>%
  mutate(
    Intercept = sprintf("%.3f (%.3f, %.3f)",
                        Intercept, Intercept_lower, Intercept_upper),
    
    Dist = sprintf("%.3f (%.3f, %.3f)",
                   Dist, Dist_lower, Dist_upper),
    
    Range = sprintf("%.1f (%.1f, %.1f)",
                    Range, Range_lower, Range_upper),
    
    Sigma = sprintf("%.3f (%.3f, %.3f)",
                    Sigma, Sigma_lower, Sigma_upper)
  ) %>%
  dplyr::select(
    Model, Range_prior, Sigma_prior,
    Intercept, Dist, Range, Sigma, DIC
  ) %>%
  rename(
    `Range prior (m)` = Range_prior,
    `Sigma prior` = Sigma_prior,
    `Spatial range` = Range,
    `Spatial SD` = Sigma
  )

sensitivity_table <- table_formatted %>%
  gt() %>%
  tab_header(
    title = "Prior Sensitivity Analysis",
    subtitle = "Spatial Model Posterior Estimates"
  ) %>%
  cols_label(
    Model = "Model",
    `Range prior (m)` = "Range Prior (m)",
    `Sigma prior` = "Sigma Prior",
    Intercept = "Intercept",
    Dist = "Distance",
    `Spatial range` = "Spatial Range",
    `Spatial SD` = "Spatial SD",
    DIC = "DIC"
  ) %>%
  fmt_number(
    columns = DIC,
    decimals = 2
  ) %>%
  tab_options(
    table.font.size = 12,
    heading.title.font.size = 16,
    heading.subtitle.font.size = 12,
    table.width = pct(100)
  ) %>%
  fmt_number(
    columns = `Sigma prior`,
    decimals = 2
  ) %>%
  fmt_number(
    columns = DIC,
    decimals = 1
  )

sensitivity_table # shows the choice of priors on sigma, phi have minimal effects on the model results

#gtsave(sensitivity_table, "sensitivity_analysis.pdf")


# Final Model
# Based on the empirical variogram earlier, good prior dist choices are penalizing complexity (PC) prior on sigma2 as Pr(sigma2 > 0.3) = 0.05 and a PC prior on phi of Pr(phi < 500) = 0.05.
#We are looking at sigma, so a prior should be set on sigma as $Pr(\sigma > \sqrt{0.3}) = 0.05$.

spde_final_model <- inla.spde2.pcmatern(
  mesh = mesh,
  alpha = 1.5, # alpha = nu + d / 2 = 1 + 1/2 = 1.5...this is now an exponential variogram
  prior.range = c(500, 0.05), # P(phi < 500m) = 0.05
  prior.sigma = c(sqrt(0.3), 0.05) # P(sigma > sqrt(0.3)) = 0.05
)

fit_final_model <- fit_spatial_model(spde_final_model)

fit_final_model$summary.fixed
fit_final_model$summary.random
fit_final_model$summary.hyperpar
fit_final_model$summary.random$spatial.field


# exponentiating dist coef to see effect on lead conc (on not log scale)
1-exp(fit_final_model$summary.fixed$mean[2])


# Interpretation: The posterior mean for the distance coefficient is -2.24 (95% credible interval: (-2.98, -1.47)) indicating a strong negative association 
# between distance to the Meuse River and log(lead concentration). For each additional kilometer from the river, the expected log(lead conc) decreases by 2.26 units, 
# holding the spatial random effect constant. On the original lead concentration scale, this corresponds to an estimated decrease of approximately 89.4% per kilometer. 
# This suggests that lead concentration tends to be substantially higher near the river.

# results table

# Extract posterior summaries
fixed <- fit_final_model$summary.fixed
hyper <- fit_final_model$summary.hyperpar

# Identify spatial hyperparameters
range_row <- grep("Range", rownames(hyper), ignore.case = TRUE)
sigma_row <- grep("Stdev|SD", rownames(hyper), ignore.case = TRUE)

# including DIC
fit_final_model$dic$dic 

# Create results table
final_results <- tibble(
  Parameter = c(
    "Intercept",
    "Distance to river",
    "Spatial range (m)",
    "Spatial SD"
  ),
  Mean = c(
    fixed["Intercept", "mean"],
    fixed["dist", "mean"],
    hyper[range_row[1], "mean"],
    hyper[sigma_row[1], "mean"]
  ),
  Lower = c(
    fixed["Intercept", "0.025quant"],
    fixed["dist", "0.025quant"],
    hyper[range_row[1], "0.025quant"],
    hyper[sigma_row[1], "0.025quant"]
  ),
  Upper = c(
    fixed["Intercept", "0.975quant"],
    fixed["dist", "0.975quant"],
    hyper[range_row[1], "0.975quant"],
    hyper[sigma_row[1], "0.975quant"]
  )
)

final_table <- final_results %>%
  mutate(
    `Posterior estimate (95% CrI)` = case_when(
      Parameter == "Spatial range (m)" ~ sprintf(
        "%.1f (%.1f, %.1f)", Mean, Lower, Upper
      ),
      TRUE ~ sprintf(
        "%.3f (%.3f, %.3f)", Mean, Lower, Upper
      )
    )
  ) %>%
  dplyr::select(Parameter, `Posterior estimate (95% CrI)`) %>%
  gt() %>%
  tab_header(
    title = "Final Kriging Model",
    subtitle = "Posterior Estimates and 95% Credible Intervals"
  ) %>%
  cols_label(
    Parameter = "Model Parameter"
  ) %>%
  tab_options(
    table.font.size = 13,
    heading.title.font.size = 16,
    heading.subtitle.font.size = 12
  ) %>%
  tab_footnote(
    footnote = paste(
      "Deviance Information Criterion (DIC):",
      round(fit_final_model$dic$dic, 2)
    ),
    locations = cells_title(groups = "title")
  ) %>%
  cols_width(
    Parameter ~ px(200),
    `Posterior estimate (95% CrI)` ~ px(250)
  )

final_table
#gtsave(final_table, "final_model_results.pdf")


# Plotting results

# Plotting spatial random field (residual spatial variation after accounting for distance to river)

# Extract indices corresponding to prediction locations
pred_idx <- inla.stack.index(join.stack, tag = "pred")$data

# Extract posterior mean of the linear predictor
pred_mean <- fit_final_model$summary.linear.predictor$mean[pred_idx]

# Extract posterior mean of the fixed-effects contribution
fixed_mean <- fit_final_model$summary.fixed

beta0 <- fixed_mean["Intercept", "mean"]
beta_dist <- fixed_mean["dist", "mean"]

fixed_effect <- beta0 + beta_dist * meuse.grid$dist

# Isolate the spatial contribution
spatial_mean <- pred_mean - fixed_effect

# Add posterior mean spatial effect to grid
meuse.grid$spatial_mean <- spatial_mean

# Convert to SpatialPixelsDataFrame if needed
gridded(meuse.grid) <- TRUE

#png(
#  "posterior_mean_spatial_field.png",
#  width = 1200,
#  height = 900,
#  res = 150
#)

spplot(
  meuse.grid,
  "spatial_mean",
  main = "Posterior Mean Spatial Random Field",
  col.regions = colorRampPalette(
    c("darkblue", "skyblue", "white", "salmon", "darkred")
  )(100),
  colorkey = TRUE
)

#dev.off()


#Plotting prediction surface (shows predicted log(lead conc) across the entire study area incorporating both the distance effect and spatial random field)

# Extract posterior mean predictions
meuse.grid$predicted_loglead <-
  fit_final_model$summary.linear.predictor$mean[pred_idx]

# png("predicted_lead_surface.png",
#    width = 1200, height = 900, res = 150)

spplot(
  meuse.grid,
  "predicted_loglead",
  main = "Predicted Log(Lead) Concentration",
  col.regions = viridisLite::viridis(100),
  colorkey = TRUE
)

#dev.off()



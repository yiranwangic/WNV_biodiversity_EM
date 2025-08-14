###### read in dataset ##########
st_dataset <- readRDS("ebird_data_analysis/st_dataset.RDS")

############# variable selection ############# 
#### step 1: spike and slab variable selection
library(spikeslab)
modeldata1 <- st_dataset[,-c(1,2,3,5,6)] # only keep the outcome (weekly proportion) and variables of interest
str(modeldata1)
colnames(modeldata1)
set.seed(101)
fit <- spikeslab(weekly_proportion_of_positive_pools ~ ., modeldata1, n.iter1 = 20000, n.iter2 = 5000)
fit

# optional: stability test of variable selection
#cv.obj <- cv.spikeslab(x = modeldata1[,-1], y = modeldata1[,1])
#cv.obj1 <- as.data.frame(cv.obj$stability)

#### step 2: address collinearity
# using cor() to make sure all pairwise correlation efficient < 0.6
# temperature-related variables
variables_t <- c('WEEKLY_AV_TAVG_3', "WEEKLY_AV_TMAX_0", "WEEKLY_AV_TAVG_03",
                 "WEEKLY_AV_TMAX_3", "WEEKLY_AV_TMIN_3", "WEEKLY_AV_TMAX_03", 
                 "WEEKLY_AV_TAVG_2", "WEEKLY_AV_TMIN_03", "WEEKLY_AV_TMAX_02", 
                 "WEEKLY_AV_TMAX_2", "WEEKLY_AV_TMIN_2")
cor(modeldata1[variables_t])

# precipitation related variables
variables_p <- c("WEEKLY_CUM_PREC_03", "WEEKLY_CUM_PREC_0", "WEEKLY_CUM_PREC_02", 
                 'WEEKLY_CUM_PREC_2')
cor(modeldata1[variables_p])

# variables remained after address the collinearity within the temp and prec categories
variables <- c("passerine_species_richness", "non_passerine_species_richness", "CLC1",
               'WEEKLY_AV_ETOHS_3', "WEEKLY_AV_TAVG_3", "WEEKLY_AV_TMAX_0",
               "WEEKLY_CUM_PREC_03", "WEEKLY_CUM_PREC_0", "CLC2")
cor(modeldata1[variables])

# further address collinearity by prioritizing removing the duplicate variables (in terms of category) and compound variables
variables <- c("passerine_species_richness", "non_passerine_species_richness", "CLC1",
               "WEEKLY_AV_TAVG_3", "WEEKLY_CUM_PREC_0", "CLC2")
cor_matrix <- cor(modeldata1[variables])

# plot heat plot of the final selected variables
library(ggcorrplot)
ggcorrplot(cor_matrix, 
           lab = TRUE,             
           colors = c("red", "white", "red"), 
           outline.color = "black",  
           title = "Correlation Matrix")

#### step 3: run the inla spde model
##----------------------------------- mesh construction and spde prior specification
library(sp)
library(lattice)
library(gridExtra)
library(INLA)
library(ggplot2)
library(dplyr)
library(sf)
library(RColorBrewer)
library(lattice)
library(inlabru)
library(raster)
library(cowplot)
library(reshape)

## read in mesh ---------------------------------------------------------------- 
mesh_n2 <- readRDS("ebird_data_analysis/mesh.RDS")

### read in A ---------------------------------------------------------------------
A <- readRDS("ebird_data_analysis/A.RDS")

## SPDE -----------------------------------------------------------------------
# the minimum distance between traps
MINIMUM_D <- 5.395931 

# pc prior on the spatial correlation range
prange <- c(MINIMUM_D, 0.5)

# pc prior on the range variance
psigma <- c(MINIMUM_D, 0.5)

spde <- inla.spde2.pcmatern(alpha=2, # smoothing parameter
                            mesh_n2, 
                            prior.range = prange, 
                            prior.sigma = psigma) 

### specifiy the GMRFs AND MAKE DATA STACK -------------------------------------
# specify the GMRFs
field.x.idx <- inla.spde.make.index(name = 'spatial', 
                                    n.spde = spde$n.spde)

# organise data into stacks
str(st_dataset)
colnames(st_dataset)
stk.z <- inla.stack(
  data = list(Y = (st_dataset$weekly_positive_pools)),
  A = list(A, 1, 1),
  effects = list(field.x.idx, 
                 intercept = rep(1, nrow(st_dataset)), 
                 list(st_dataset)), 
  tag = 'est') 
data_stack<-stk.z

# model formula
formula <- Y ~ -1 + intercept + f(spatial, model = spde) + 
  non_passerine_species_richness + passerine_species_richness + CLC1 + 
  WEEKLY_AV_TAVG_3 + WEEKLY_CUM_PREC_0 + CLC2

# run the model
res <- inla(formula,  
            data = inla.stack.data(data_stack), 
            control.predictor = list(A = inla.stack.A(data_stack), compute=T), 
            family = "zeroinflatedbinomial1",  
            Ntrials = st_dataset$weekly_tested_pools, 
            control.family = list(link = "logit"),
            control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
            verbose=FALSE,debug=FALSE,safe=FALSE)
summary(res)

# remove CLC2 as it is insignificant
formula1 <- Y ~ -1 + intercept + f(spatial, model = spde) +
  non_passerine_species_richness + passerine_species_richness + CLC1 + 
  WEEKLY_AV_TAVG_3 + WEEKLY_CUM_PREC_0

# run the model
res1 <- inla(formula1,  
             data = inla.stack.data(data_stack), 
             control.predictor = list(A = inla.stack.A(data_stack), compute=T), 
             family = "zeroinflatedbinomial1",  
             Ntrials = st_dataset$weekly_tested_pools, 
             control.family = list(link = "logit"),
             control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
             verbose=FALSE,debug=FALSE,safe=FALSE)
summary(res1)

## calculate mean absolute error (MAE) of the final model-----------------------
index <- inla.stack.index(data_stack, tag = "est")$data
y_pred_prob <- res1$summary.fitted.values$mean[index]
n_trials <- st_dataset$weekly_tested_pools
y_pred_count <- y_pred_prob * n_trials
y_obs <- st_dataset$weekly_positive_pools
mean(abs(y_obs - y_pred_count))

## calculate mean absolute error (MAE) of the baseline model--------------------
# model formula
formula2 <- Y ~ -1 + intercept + f(spatial, model = spde)

# run the model
res2 <- inla(formula2,  
             data = inla.stack.data(data_stack), 
             control.predictor = list(A = inla.stack.A(data_stack), compute=T), 
             family = "zeroinflatedbinomial1",  
             Ntrials = st_dataset$weekly_tested_pools, 
             control.family = list(link = "logit"),
             control.compute = list(dic = TRUE, waic = TRUE, config = TRUE),
             verbose=FALSE,debug=FALSE,safe=FALSE)

# mae
y_pred_prob_b <- res2$summary.fitted.values$mean[index]
y_pred_count_b <- y_pred_prob_b * n_trials
mean(abs(y_obs - y_pred_count_b))

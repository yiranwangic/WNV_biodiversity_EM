###### dataset generation
library(dplyr)
library(lubridate)
library(ISOweek)
library(readxl)
library(ggplot2)

# read in weekly fully migratory species richness
st_dataset <- readRDS("ebird_data_analysis/sensitivity_analysis/st_dataset.RDS")

############# variable selection ############# 
#### step 1: spike and slab variable selection
library(spikeslab)
modeldata1 <- st_dataset[,-c(1,2,3,4,5,7,8)] # only keep the outcome (weekly proportion) and variables of interest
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
variables_t <- c("WEEKLY_AV_TMAX_0", "WEEKLY_AV_TAVG_3", 
                 "WEEKLY_AV_TMAX_01", "WEEKLY_AV_TAVG_03", 'WEEKLY_AV_TMAX_02', 
                 "WEEKLY_AV_TMAX_03", "WEEKLY_AV_TMAX_3",
                 "WEEKLY_AV_TAVG_2", "WEEKLY_AV_TMIN_3",  
                 "WEEKLY_AV_TMIN_03", "WEEKLY_AV_TMAX_2")
cor(modeldata1[variables_t])

# precipitation related variables
variables_p <- c("WEEKLY_CUM_PREC_03", "WEEKLY_CUM_PREC_0", "WEEKLY_CUM_PREC_02", 
                 'WEEKLY_CUM_PREC_2')
cor(modeldata1[variables_p])

# humidity related variables
variables_p <- c("WEEKLY_AV_RHAVG_0", "WEEKLY_AV_RHAVG_01", "WEEKLY_AV_RHAVG_1")
cor(modeldata1[variables_p])

# variables remained after address the collinearity within the same categories
variables <- c( "species_richness2", "WEEKLY_AV_ETOHS_3", "WEEKLY_AV_TMAX_0",
                "WEEKLY_AV_TAVG_3", "WEEKLY_AV_TMAX_3", "WEEKLY_AV_TMIN_3", 
                "CLC1", "WEEKLY_CUM_PREC_03", "WEEKLY_CUM_PREC_0", "WEEKLY_AV_RHAVG_0",
                "WEEKLY_AV_RAD_2", "CLC2")
cor(modeldata1[variables])
cor_matrix <- cor(modeldata1[variables])

# further address the collinearity across different categories
variables <- c( "species_richness2", "WEEKLY_AV_TAVG_3", "CLC1", 
                "WEEKLY_CUM_PREC_0", "CLC2")
cor(modeldata1[variables])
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
### read in mesh ---------------------------------------------------------------
mesh_n2 <- readRDS("ebird_data_analysis/sensitivity_analysis/mesh.RDS")

### make A ---------------------------------------------------------------------
A <- readRDS("ebird_data_analysis/sensitivity_analysis/A.RDS")

### SPDE -----------------------------------------------------------------------
# minimum distance between traps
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

### run the inla model ---------------------------------------------------------
# model formula
formula <- Y ~ -1 + intercept + f(spatial, model = spde) +
  species_richness2 + WEEKLY_AV_TAVG_3 + CLC1 +  WEEKLY_CUM_PREC_0 + CLC2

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

# remove prec and clc2 which are insignificant
formula1 <- Y ~ -1 + intercept + f(spatial, model = spde) + #f(week, model = 'rw1') +
  species_richness2 + WEEKLY_AV_TAVG_3 + CLC1 #+ WEEKLY_CUM_PREC_0 + CLC2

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


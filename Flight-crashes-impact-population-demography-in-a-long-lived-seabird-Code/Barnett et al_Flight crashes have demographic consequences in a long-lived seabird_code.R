######################################################################################
### The role and drivers of crash mortality on nesting seabird population dynamics ###
######################################################################################

# Load required libraries for population modelling and plotting
library(dplyr)
library(ggplot2)
library(scales)
library(popbio)  
library(tidyr)
library(readr)
library(MASS)
library(scales)
library(brms)
library(GGally)
library(visreg)
library(viridis)
library(knitr)  
library(scico)
library(lubridate)



########################################
### MPM parameters for all scenarios ###
########################################

# Define stage names corresponding to life stages of the northern gannet
stageNames <- c("Fledglings", "Year2", "Year3", "Year4", "Adult")

# Initial population vector 
initial_abundance <- matrix(c(6000, 2500, 3000, 7000, 7000))
rownames(initial_abundance) <- stageNames
colnames(initial_abundance) <- "Abundance"


###########################
### Observed gannet MPM ###
###########################

# Define the age-based matrix population model (MPM) for wild-type gannets
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_WT_MPM <- matrix(c(
  0,     0,      0,      0,      0.301,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.922    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF <- tibble(
  x = rep(1:5, each = 5),
  y = rep(5:1, times = 5),
  z = as.vector(GANNE_WT_MPM)
)

# Calculate asymptotic population growth rate (lambda)
Lambda <- lambda(GANNE_WT_MPM)
Lambda  # Print the result

# Project population one time step into the future
N1 <- GANNE_WT_MPM %*% initial_abundance
N1

# Project the population over 50 years
years <- 50
N.projections <- matrix(0, nrow = 5, ncol = years + 1)
N.projections[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years) {
  N.projections[, i + 1] <- GANNE_WT_MPM %*% N.projections[, i]}

# Plot population size by stage over time (stable stage structure)

#matplot(0:years, t(N.projections), type = "l", ylim = c(0,50000),
#lty = 1:5, col = 1, ylab = "Number of individuals (WT)",
#xlab = "Year", main = "Stage change in wild-type population")
#legend("topleft", legend = stageNames, lty = 1:5, col = 1, bty = "n")

# Calculate the total population size over time
total_population <- colSums(N.projections)


###################################################################
### Sensitivity and elasticity analysis for observed population ###
###################################################################


# Stable stage distribution
SSDWT <- stable.stage(GANNE_WT_MPM)
SSDWT

# Colour for max sensitivity
col_red <- scico::scico(1, palette = "vik", begin = 0.95, end = 0.95)

# Sensitivity and elasticity
sensWT <- sensitivity(GANNE_WT_MPM, zero = TRUE)
elasWT <- elasticity(GANNE_WT_MPM)

# Arrange sensitivity into a data frame for plotting
sensDFWT <- tibble(
  x = rep(1:5, each = ncol(sensWT)),      # columns (from)
  y = rep(5:1, times = nrow(sensWT)),     # rows (to), reversed for plotting
  z = as.vector(sensWT)
) |>
  mutate(
    label = if_else(is.na(z), "", sprintf("%1.2f", z))
  )

###########################
### Sensitivity heatmap ###
###########################

sensPlotWT <- sensDFWT %>%
  ggplot(aes(x = x, y = y, fill = z)) +
  geom_tile() +
  geom_text(
    aes(label = label),
    size = 6,
    colour = "black"
  ) +
  coord_fixed(expand = FALSE) +
  scale_fill_gradient(
    low = "white",
    high = col_red,
    name = "Sensitivity",
    limits = c(0, 1)
  ) +
  scale_x_continuous(
    breaks = 1:5,
    labels = stageNames,
    position = "top"
  ) +
  scale_y_continuous(
    breaks = 1:5,
    labels = rev(stageNames)
  ) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 20) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(
      size = 16, face = "bold",
      angle = 45, hjust = 0, vjust = 0
    ),
    axis.text.y = element_text(size = 16, face = "bold"),
    legend.position = "right",
    panel.border = element_blank(),
    aspect.ratio = 1,
    plot.margin = margin(10, 10, 10, 10)
  )

sensPlotWT


##########################
### Elasticity heatmap ###
##########################

# Prepare elasticity values in tidy form
elasDFWT <- tibble(
  x = rep(1:5, each = ncol(elasWT)),      # columns = "from" stages
  y = rep(5:1, times = nrow(elasWT)),     # rows = "to" stages (reverse for plotting)
  z = as.vector(elasWT)
) %>%
  mutate(label = if_else(is.na(z), "", sprintf("%1.2f", z)))

# Colour scale (same palette as sensitivity)
col_blue2 <- scico::scico(1, palette = "cork", begin = 0.95, end = 0.95)

elasPlotWT <- elasDFWT %>%
  ggplot(aes(x = x, y = y, fill = z)) +
  geom_tile() +
  geom_text(
    aes(label = label),
    size = 6,
    colour = "black"
  ) +
  coord_fixed(expand = FALSE) +
  scale_fill_gradient(
    low = "white",
    high = col_blue2,
    name = "Elasticity",
    limits = c(0, max(elasWT, na.rm = TRUE))
  ) +
  scale_x_continuous(
    breaks = 1:5,
    labels = stageNames,
    position = "top"
  ) +
  scale_y_continuous(
    breaks = 1:5,
    labels = rev(stageNames)
  ) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 20) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(
      size = 16, face = "bold",
      angle = 45, hjust = 0, vjust = 0
    ),
    axis.text.y = element_text(size = 16, face = "bold"),
    legend.position = "right",
    panel.border = element_blank(),
    aspect.ratio = 1,
    plot.margin = margin(10, 10, 10, 10)
  )

elasPlotWT


########################################
### Calculate 'no crash' transitions ###
########################################

########################
### Adult transition ###
########################

N_Crash = 122 #Mean number of crashes from Wanless (1979)
N_total = 27499 # Mean number of peak birds at Ailsa Craig between 1974-1976 Wanless (1979)
Ob_Mort = 0.078 # Observed adult mortality (Wanless et al., 2006)
Ob_Sur = 0.922 # Observed adult mortality 


P_Mort <- N_Crash/N_total # Mortality explained by crashes 

NC_Sur <- Ob_Sur + P_Mort # No crash Survival 

Per_mort <- (P_Mort/Ob_Mort) #percentage of mortality explained by crashes 

############################
### Fledgling transition ###
############################

Ob_SurF <- 0.737 # Observed fledgling survival (Wanless et al., 2002)
Ob_MortF <- 0.263 # Observed Fledgling mortality 

Delta_MortF <- Ob_MortF*Per_mort # Change in mortality 

NC_SurF <- Ob_SurF + Delta_MortF # New fledgling transition in no crash scenario

##################################
### Crashes removed gannet MPM ###
##################################

# This scenario removes the crash effects by assuming higher adult survival and chick rearing.
# Represents the demographic trajectory in a hypothetical scenario where crashes do not happen.

# Define the stage-based MPM for a no crash gannet population
# Matrix is ordered by age class (rows = to, columns = from)

#####################################################
### Calculating the no-crash survival transitions ###
#####################################################
# Calculation for adjusting the fecundity metric
Fe <- 0.4085

Fe_SurNC <- Fe*NC_SurF

Fe_Ob <- 0.737*Fe


GANNE_Nocrash_MPM <- matrix(c(
  0,     0,      0,      0,      Fe_SurNC,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  NC_Sur    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection
matrixDFNC <- tibble(x = rep( 1:5, each = ncol(GANNE_Nocrash_MPM) ),
                     y = rep( 5:1, times = nrow(GANNE_Nocrash_MPM) ) ,
                     z = as.vector(GANNE_Nocrash_MPM) )

# Calculate asymptotic population growth rate (lambda)
LambdaNC <-lambda(GANNE_Nocrash_MPM)
LambdaNC

# Project population one time step into the future
N1NC <- GANNE_Nocrash_MPM %*% initial_abundance
N1NC

# Project the population over 50 years
yearsNC <- 50
N.projectionsNC <- matrix(0, nrow = nrow(GANNE_Nocrash_MPM), ncol = yearsNC + 1)
N.projectionsNC[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:yearsNC) 
{N.projectionsNC[, i + 1]<-GANNE_Nocrash_MPM %*% N.projectionsNC[,i]}
N.projectionsNC

# Plot population size by stage over time 
#matplot(0:yearsNC, t(N.projectionsNC), type = "l", ylim = c(0,50000), lty = 1:5, col = 1, ylab = "N", xlab = "Years", main = "Population stage change when crashes are removed from the matrix")
#legend("topleft", legend = c(stageNames), lty = 1:5, col = 1, bty = "n")

# Calculate total population size over time
total_populationNC <- colSums(N.projectionsNC)


##########################################################
### Crashes removed only from chick rearing gannet MPM ###
##########################################################

# This scenario removes the crash effects from the chick rearing stage only.
# Working on the assumption that if one parent dies the chick will fail.
# Represents the demographic trajectory in a hypothetical scenario where crashes do not happen to parents that were chick provisioning.

# Define the age-based MPM for a no crash gannet population
# Matrix is ordered by stage class (rows = to, columns = from)
GANNE_Chickrear_MPM <- matrix(c(
  0,     0,      0,      0,      Fe_SurNC,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  Ob_Sur    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDFCR <- tibble(x = rep( 1:5, each = ncol(GANNE_Chickrear_MPM) ),
                     y = rep( 5:1, times = nrow(GANNE_Chickrear_MPM) ) ,
                     z = as.vector(GANNE_Chickrear_MPM) )

# Calculate asymptotic population growth rate (lambda)
LambdaCR <-lambda(GANNE_Chickrear_MPM)
LambdaCR

# Project population one time step into the future
N1CR <- GANNE_Chickrear_MPM %*% initial_abundance
N1CR

# Project the population over 50 years
yearsCR <- 50
N.projectionsCR <- matrix(0, nrow = nrow(GANNE_Chickrear_MPM), ncol = yearsCR + 1)
N.projectionsCR[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:yearsCR) 
{N.projectionsCR[, i + 1]<-GANNE_Chickrear_MPM %*% N.projectionsCR[,i]}
N.projectionsCR

# Plot population size by stage over time
#matplot(0:yearsCR, t(N.projectionsCR), type = "l", ylim = c(0,50000), lty = 1:6, col = 1, ylab = "N", xlab = "Years", main = "Population stage change when crashes are removed from chick rearing")
#legend("topleft", legend = c(stageNames), lty = 1:6, col = 1, bty = "n")

# Calculate total population size over time
total_populationCR <- colSums(N.projectionsCR)

####################################################
### Crashes removed only from adult survival MPM ###
####################################################

# This scenario removes the crash effects from the adult survival stage only.
# Represents the demographic trajectory in a hypothetical scenario where crashes do not effect this transition

# Define the age-based MPM for a no crash gannet population
# Matrix is ordered by stage class (rows = to, columns = from)
GANNE_Survival_MPM <- matrix(c(
  0,     0,      0,      0,      Fe_Ob,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  NC_Sur    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDFS <- tibble(x = rep( 1:5, each = ncol(GANNE_Survival_MPM) ),
                    y = rep( 5:1, times = nrow(GANNE_Survival_MPM) ) ,
                    z = as.vector(GANNE_Survival_MPM) )

# Calculate asymptotic population growth rate (lambda)
LambdaS <-lambda(GANNE_Survival_MPM)
LambdaS

# Project population one time step into the future
N1S <- GANNE_Survival_MPM %*% initial_abundance
N1S

# Project the population over 50 years
yearsS <- 50
N.projectionsS <- matrix(0, nrow = nrow(GANNE_Survival_MPM), ncol = yearsS + 1)
N.projectionsS[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:yearsS) 
{N.projectionsS[, i + 1]<-GANNE_Survival_MPM %*% N.projectionsS[,i]}
N.projectionsS

# Plot population size by stage over time
#matplot(0:yearsS, t(N.projectionsS), type = "l", ylim = c(0,50000), lty = 1:6, col = 1, ylab = "N", xlab = "Years", main = "Population stage change when crashes are removed from Survival")
#legend("topleft", legend = c(stageNames), lty = 1:6, col = 1, bty = "n")

# Calculate total population size over time
total_populationS <- colSums(N.projectionsS)


################################################
### Combined Plot: all scenario trajectories ###
################################################

# This plot visualises the total population trajectories under four key scenarios:
# - Wildtype (from Wanless et al., 2006)
# - No crash (hypothetical optimal case)
# - Chick-rearing crash only (affecting chick rearing)
# - Survival crash only (affecting adult survival)
# The y-axis is zoomed to focus on differences over a more relevant population range.
# Figure S1 in supplementary material 
x11()
plot(0:years, total_population, type = "l", ylim = c(15000, 47000),
     col = "red", lwd = 2, ylab = "Total Population", xlab = "Years",
     main = "Total Population Across Scenarios")

# Add lines for each alternative scenario
lines(0:years, total_populationCR, col = "purple", lwd = 2)  # Chick-rearing crash
lines(0:years, total_populationS, col = "green", lwd = 2)    # Survival crash
lines(0:years, total_populationNC, col = "blue", lwd = 2)    # No crash

# Annotated legend 
legend("topleft",
       legend = c("Crashes removed from the model",
                  "Crashes do not impact adult survival",
                  "Crashes do not impact chick survival",
                  "Wildtype"),
       col = c("blue", "green", "purple", "red"), lwd = 2, bty = "n", cex = 0.5)



par(mar = c(6.5, 6.5, 4, 2))  

plot(0:years, total_population, type = "l",
     ylim = c(15000, 47000),
     col = "red", lwd = 2,
     ylab = "Total Population", 
     xlab = "Years",
     main = "Total Population Across Scenarios",
     cex.lab = 2,       
     font.lab = 2.5,    
     cex.axis = 1.8)     

# Add lines for each alternative scenario
lines(0:years, total_populationCR, col = "purple", lwd = 2)  # Chick-rearing crash
lines(0:years, total_populationS, col = "green", lwd = 2)    # Survival crash
lines(0:years, total_populationNC, col = "blue", lwd = 2)    # No crash

# Annotated legend 
legend("topleft",
       legend = c("Crashes removed from the model",
                  "Crashes do not impact adult survival",
                  "Crashes do not impact chick survival",
                  "Wildtype"),
       col = c("blue", "green", "purple", "red"),
       lwd = 2,
       bty = "n",
       cex = 1.5)  # Match legend font size


#######################################
### Lambda-Based Growth Projections ###
#######################################

# This section uses the deterministic growth rate (lambda) from each model to
# estimate long-term exponential population trajectories over 50 years.
# Lambda values are derived from dominant eigenvalues of the MPMs.

# Define the projection time horizon and initial population
years <- 0:50
N0 <- 27499  # Hypothetical starting population

# Store lambda values for each scenario (previously calculated)
lambda_vec <- c(
  WildType     = Lambda,
  NoCrash      = LambdaNC,
  ChickRearing = LambdaCR,
  Survival     = LambdaS
)

# Apply exponential growth formula for each scenario:
# N_t = N0 * lambda^t
population_growth <- sapply(lambda_vec, function(lambda) N0 * lambda^years)

# Create a tidy data frame for plotting and comparison
population_comparison <- data.frame(Year = years, population_growth)

# Results
View(population_comparison)

# Works to here 
################################################################
### Percentage difference relative to observed: lambda-based ###
################################################################

# This analysis quantifies the relative difference in population size
# from the observed trajectory for each alternate scenario.
# Results expressed as percentage deviation over time.
# Table 4 in main text

percent_diff_comp <- data.frame(
  Year = population_comparison $Year,
  NoCrash = 100 * (population_comparison $NoCrash - population_comparison$WildType) / population_comparison$WildType,
  ChickRearing = 100 * (population_comparison$ChickRearing - population_comparison$WildType) / population_comparison$WildType,
  Survival = 100 * (population_comparison$Survival - population_comparison$WildType) / population_comparison$WildType
)

# View table of relative differences
View(percent_diff_comp)

#################################
### Stochastic variance plots ###
#################################



###############################
### Survival parameters ###
###############################

survival_data <- data.frame(
  Stage = c("1st", "2nd", "3rd", "4th", "Adult"),
  Mean = c(0.420, 0.852, 0.908, 0.910, 0.922),
  LowerCI = c(0.394, 0.842, 0.901, 0.903, 0.916),
  UpperCI = c(0.445, 0.861, 0.915, 0.917, 0.927)
)

estimate_beta_params <- function(mean, lower_ci, upper_ci, ci_level = 0.95) {
  lower_q <- (1 - ci_level) / 2
  upper_q <- 1 - lower_q
  
  cost_fn <- function(params) {
    alpha <- params[1]; beta <- params[2]
    q_lower <- qbeta(lower_q, alpha, beta)
    q_upper <- qbeta(upper_q, alpha, beta)
    mean_est <- alpha / (alpha + beta)
    (q_lower - lower_ci)^2 + (q_upper - upper_ci)^2 + (mean_est - mean)^2
  }
  
  var_guess <- ((upper_ci - lower_ci) / 4)^2
  tmp <- mean * (1 - mean) / var_guess - 1
  alpha_start <- mean * tmp
  beta_start  <- (1 - mean) * tmp
  
  opt <- optim(c(alpha_start, beta_start), cost_fn,
               method = "L-BFGS-B", lower = c(0.01, 0.01))
  
  list(alpha = opt$par[1], beta = opt$par[2])
}

beta_params <- survival_data %>%
  rowwise() %>%
  mutate(params = list(estimate_beta_params(Mean, LowerCI, UpperCI))) %>%
  unnest_wider(params)

alpha_vals <- beta_params$alpha
beta_vals  <- beta_params$beta

#############################
### Baseline projection ###
#############################

initial_abundance <- c(6000, 2500, 3000, 7000, 7000)
years <- 50
n_sim <- 1000

total_pops <- matrix(NA, nrow = n_sim, ncol = years + 1)
lambda_vals <- numeric(n_sim)

set.seed(42)

for (sim in 1:n_sim) {
  N <- matrix(0, nrow = 5, ncol = years + 1)
  N[,1] <- initial_abundance
  
  for (t in 1:years) {
    
    surv <- rbeta(5, alpha_vals, beta_vals)
    
    A <- matrix(0, 5, 5)
    A[1,5] <- Fe_Ob
    A[2,1] <- surv[1]
    A[3,2] <- surv[2]
    A[4,3] <- surv[3]
    A[5,4] <- surv[4]
    A[5,5] <- surv[5]
    
    N[,t+1] <- A %*% N[,t]
  }
  
  total_pops[sim,] <- colSums(N)
}

mean_pop <- colMeans(total_pops)
ci_lower <- apply(total_pops, 2, quantile, probs = 0.025)
ci_upper <- apply(total_pops, 2, quantile, probs = 0.975)

df_plot <- data.frame(
  Year   = 0:years,
  WT_mean = mean_pop,
  WT_lwr  = ci_lower,
  WT_upr  = ci_upper
)

##############################################
### Crash-removed stochastic projection ###
##############################################

# Crash parameters
baseline_survival <- 0.922
baseline_chick_surv <- 0.737
adult_deaths_per_year <- 27499 * (1 - baseline_survival)

alpha <- 367
beta  <- 5832

n_iter <- 1000
prop_draws <- rbeta(n_iter, alpha, beta)

survival_draws <- baseline_survival + prop_draws * (1 - baseline_survival)
chick_surv_draws <- baseline_chick_surv + prop_draws * (1 - baseline_chick_surv)

A_base <- GANNE_WT_MPM
N0 <- initial_abundance
T_max <- 50

pop_traj <- matrix(NA, nrow = n_iter, ncol = T_max + 1)

for (i in 1:n_iter) {
  
  A <- A_base
  A[1,5] <- 0.4085 * chick_surv_draws[i]
  A[5,5] <- survival_draws[i]
  
  N <- N0
  pop_sizes <- numeric(T_max + 1)
  pop_sizes[1] <- sum(N0)   # TRUE T0 alignment
  
  for (t in 1:T_max) {
    N <- A %*% N
    pop_sizes[t+1] <- sum(N)
  }
  
  pop_traj[i,] <- pop_sizes
}

median_pop <- apply(pop_traj, 2, median)
lower_pop  <- apply(pop_traj, 2, quantile, probs = 0.025)
upper_pop  <- apply(pop_traj, 2, quantile, probs = 0.975)

df_crash <- data.frame(
  Year    = 0:T_max,
  CR_mean = median_pop,
  CR_lwr  = lower_pop,
  CR_upr  = upper_pop
)

###############################
### Final combined plot ####
###############################

col_wt <- scico(1, palette = "vik", begin = 0.05)
col_cr <- scico(1, palette = "vik", begin = 0.95)

g <- ggplot() +
  
  geom_ribbon(data = df_plot,
              aes(x = Year, ymin = WT_lwr, ymax = WT_upr),
              fill = alpha(col_wt, 0.25)) +
  geom_line(data = df_plot,
            aes(x = Year, y = WT_mean),
            colour = col_wt, linewidth = 1.4) +
  
  geom_ribbon(data = df_crash,
              aes(x = Year, ymin = CR_lwr, ymax = CR_upr),
              fill = alpha(col_cr, 0.25)) +
  geom_line(data = df_crash,
            aes(x = Year, y = CR_mean),
            colour = col_cr, linewidth = 1.4) +
  
  labs(x = "Year",
       y = "Total population",
       title = "Baseline vs Crashes-Removed Population Projection") +
  
  theme_classic(base_size = 16) +
  theme(
    aspect.ratio = 1,
    plot.title = element_text(size = 20, face = "bold"),
    axis.title  = element_text(size = 18, face = "bold")
  )
g
###############################
### Export PDF ###
###############################

#desktop_path <- file.path(Sys.getenv("USERPROFILE"), "Desktop")

#pdf(file.path(desktop_path, "Baseline_vs_CrashesRemoved.pdf"),
#    width = 7, height = 5)

#print(g)
#dev.off()

################################
### SMP census data analysis ### 
################################

# Data aquired from the SMP was used to compare MPM projections to real life 
# population trends
# Figure 4b in main text



# Load census data from SMP
GanCount <- read_csv("Seabird monitoring program Gannet counts.csv")
View(GanCount)

# Negative binomial model
M1Cen <- glm.nb(Total.birds ~ Year, data = GanCount)
summary(M1Cen)

# find the r value
r <- coef(M1Cen)["Year"]
se_r <- summary(M1Cen)$coefficients["Year", "Std. Error"]

# 95% CI for r
r_CI <- c(r - 1.96*se_r, r + 1.96*se_r)

# Convert to lambda
lambda <- exp(r)
lambda_CI <- exp(r_CI)


# calculate 95% CIs
cat("Growth rate (r):", r, "\n")
cat("95% CI for r:", r_CI, "\n\n")

cat("Estimated finite growth rate (lambda):", lambda, "\n")
cat("95% CI for lambda:", lambda_CI, "\n")

#Get predictions
pred <- predict(M1Cen, type = "link", se.fit = TRUE)

# Convert from link (log) scale to response scale
GanCount$fit <- exp(pred$fit)
GanCount$lwr <- exp(pred$fit - 1.96 * pred$se.fit)
GanCount$upr <- exp(pred$fit + 1.96 * pred$se.fit)

col_cen <- scico(1, palette = "tokyo", begin = 0.5)

# New cleaner plot
CensP <- ggplot() +
  
  ## Confidence ribbon FIRST
  geom_ribbon(
    data = GanCount,
    aes(x = Year, ymin = lwr / 1000, ymax = upr / 1000),
    fill = alpha(col_cen, 0.25)
  ) +
  
  ## Fitted mean line
  geom_line(
    data = GanCount,
    aes(x = Year, y = fit / 1000),
    colour = col_cen,
    linewidth = 1.4
  ) +
  
  ## Observed points (kept subtle)
  geom_point(
    data = GanCount,
    aes(x = Year, y = Total.birds / 1000),
    size = 2,
    colour = "black"
  ) +
  
  scale_y_continuous(
    labels = label_number(accuracy = 1)
  ) +
  
  labs(
    x = "Year",
    y = "Total population (×1000)",
    title = "Northern gannet census population trend"
  ) +
  
  theme_classic(base_size = 16) +
  theme(
    aspect.ratio = 1,
    plot.title = element_text(size = 20, face = "bold"),
    axis.title = element_text(size = 18, face = "bold")
  )

CensP


###############################################################################
### Statistical analysis of environmental impacts on crashes at Ailsa Craig ###
###############################################################################




# Read data
data <- read.csv("GannetWindMasterERA5.csv")

# Look at data structure
str(data)
View(data)

# Plot data 
# Figure S2 in suplementry material 

ggplot(data, aes(x = NW_prop_ERA5, y = carcasses / bird.count)) +
  geom_point(
    aes(size = bird.count, col = factor(Month), fill = factor(Month)),
    pch = 21, alpha = 0.6
  ) +
  scale_color_viridis_d(option = "H") +
  scale_fill_viridis_d(option = "H") +
  labs(
    x = "NW Proportion",
    y = "Crash Probability",
    size = "Bird Count",
    col = "Month",
    fill = "Month"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

# It was decided to remove october

######################
### Remove October ###
######################

data <- data[data$Month != 10,]

# Pairwise correlation plots to look at multicolinearity between environmental variables 

g0 <- ggpairs( data[, c(2, 7, 9, 15, 21, 25)], upper = list( continuous = wrap("cor", method = "spearman") ), diag = list( continuous = wrap("barDiag") ) )
g0

# Little to no colinearity in the important variables 

#########################################################
### Testing environmental factors in independent GLMs ###
#########################################################


# Load data
data <- read.csv("GannetWindMasterERA5.csv")
Fogdata <- read.csv("Monthly_fog_day_stats.csv")

# Remove Month 10 from main data
data <- data %>% filter(Month != 10)

# Ensure Year and Month in main data are integers
data <- data %>% mutate(
  Year = as.integer(Year),
  Month = as.integer(Month)
)

# Convert DD/MM/YYYY and extract Year + Month
Fogdata <- Fogdata %>%
  mutate(
    Date = as.Date(Date, format = "%d/%m/%Y"),   # <-- important part
    Year = year(Date),
    Month = month(Date)
  ) %>%
  dplyr::select(Year, Month, Fog.days..Machrihanish., Fog.days..Prestwick.)

# Join fog data into main dataset
data_merged <- data %>%
  left_join(Fogdata, by = c("Year", "Month"))

#View(data_merged)


#########################################################
### Testing environmental factors in independent GLMs ###
#########################################################

# Table 5 in main text

mM <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ Month, family = quasibinomial, data = data_merged )
summary(mM)

mCount <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ bird.count, family = quasibinomial, data = data_merged )
summary(mCount)

m0.2 <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ prop_0.2, family = quasibinomial, data = data_merged )
summary(m0.2)

m0.8 <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ prop_.8, family = quasibinomial, data = data_merged )
summary(m0.8)

# Now a linear relationship 
mDir <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ NW_prop_ERA5, family = quasibinomial, data = data_merged )
summary(mDir)

mFogPrest <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ Fog.days..Prestwick., family = quasibinomial, data = data_merged )
summary(mFogPrest)

mFogMach <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ Fog.days..Machrihanish., family = quasibinomial, data = data_merged )
summary(mFogMach)



# Both month and NW proportion of wind are significant
# Month has a far smaller standard estimate and they have weak colinearity suggesting some seasonal structure
# but not enough to include.

#########################################################
### Testing wind direction and finding best model fit ###
#########################################################

# Modelling wind proportion against crash probability with a polynomial relationship
mDirPoly <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ poly(NW_prop_ERA5, 2), family = binomial, data = data )
summary(mDirPoly)

# Now a linear relationship 
mDir <- glm( cbind( carcasses, (bird.count - carcasses) ) ~ NW_prop_ERA5, family = binomial, data = data )
summary(mDir)

# Can't use AIC to test which model is better fitting
# Instead we used psudeo R squared values


1 - (mDir$deviance / mDir$null.deviance)

1 - (mDirPoly$deviance / mDirPoly$null.deviance)

# Polynomial GLM has greater R squared but only by <2% 
# According to Burnham & Anderson this is not significant and therefore we 
# go with the simpler model.


######################
### Plot the model ###
######################

# Figure 6a in main text

visreg(mDir, scale = "response", rug = FALSE, gg = TRUE) +
  geom_point(data = data, aes(x = NW_prop_ERA5, y = Crash.ratio)) +
  scale_y_continuous(limits = c(0, 0.00125)) +
  labs(x = "Proportion of NW winds", y = "Crash probability") +
  theme_bw() +
  theme(
    axis.title = element_text(size = 24, face = "bold"),
    axis.text = element_text(size = 20),
    panel.grid = element_blank()  
  )



####################################################################
### Using the quasibinomial GLM to adjust survival probabilities ###
####################################################################

# Using the coefficients to adjust adult and fledgling transitions

#################################
### Adult survival transition ###
#################################

# Coefficients from the binomial GLM linking crash risk to NW wind proportion
intercept <- -8.1477
slope <- 1.6245

# Baseline adult survival from matrix population model (at NW_prop = 0.5)
s_base <- 0.922

# Define a range of NW wind proportions for scenario testing (0.5 included as reference)
NW_values <- c(0, 0.2, 0.4, 0.56, 0.6, 0.8, 1.0)

# Calculate the linear predictor from the GLM (logit-scale)
eta <- intercept + slope * NW_values

# Convert logit-scale estimates to crash probabilities using the inverse logit transformation
crash_probs <- exp(eta) / (1 + exp(eta))

# Monthly survival is 1 minus the crash probability
s_month <- 1 - crash_probs

# Convert to annual survival assuming crash risk applies over 8 months of the year (based on gannet breeding season)
s_year <- s_month^8

# Extract annual survival at NW_prop = 0.56 to use as reference point
s_year_at_0.56 <- s_year[NW_values == 0.56]

# Calculate survival relative to the 0.5 NW:SE wind ratio (i.e., mean condition)
relative_survival <- s_year / s_year_at_0.56

# Adjust baseline annual survival using relative survival across wind scenarios
adjusted_survival <- s_base * relative_survival

# Combine results into a summary table for interpretation and export
results <- data.frame(
  NW_prop = NW_values,
  Crash_Prob = round(crash_probs, 5),
  Monthly_Survival = round(s_month, 5),
  Yearly_Survival_CrashOnly = round(s_year, 5),
  Relative_Survival = round(relative_survival, 5),
  Adjusted_Yearly_Survival = round(adjusted_survival, 5)
)

# Print the table
print(results)


# Annual survival declines with increasing NW wind frequency, 
# consistent with GLM-predicted crash risk. Adjusted values can now be used in MPMs.


#################################
### Chick fledging transition ###
#################################

# Baseline fledging probability from matrix population model (no crash adjustment)
p_fledge_base <- 0.737

# Estimate the probability that at least one parent crashes (assuming independence)
p_at_least_one_crash <- 1 - s_year^2

# Fledging survival due to wind alone: chick survives only if both parents survive
fledge_survival_only <- 1 - p_at_least_one_crash

# Extract fledging survival at NW_prop = 0.56 to use as reference point
fledge_survival_at_0.56 <- fledge_survival_only[NW_values == 0.56]

# Calculate relative fledging survival compared to baseline condition
relative_fledge_survival <- fledge_survival_only / fledge_survival_at_0.56

# Adjust baseline fledging probability using relative values
adjusted_fledge <- p_fledge_base * relative_fledge_survival

# Summarise all values in a table for interpretation and plotting
fledging_table <- data.frame(
  NW_prop = NW_values,
  At_Least_One_Parent_Crashes = round(p_at_least_one_crash, 5),
  Fledge_Survival_Only = round(fledge_survival_only, 5),
  Relative_Fledge_Survival = round(relative_fledge_survival, 5),
  Adjusted_Fledge_Prob = round(adjusted_fledge, 5),
  Adjusted_fecundity = round(adjusted_fledge*0.4085, 5)
)

# Print table for review
print(fledging_table)


########################################
### MPM parameters for all scenarios ###
########################################

# Define stage names corresponding to life stages of the northern gannet
stageNames <- c("Chick", "Year2", "Year3", "Year4", "Adult")

# Initial population vector 
initial_abundance <- matrix( c(6000, 2500, 3000, 7000, 7000) ) 
rownames(initial_abundance)  <- stageNames
colnames(initial_abundance) <- "Abundance"


################################
### 95% prediction intervals ###
################################

# bounds + reference
NW_vals <- c(0.4862815, 0.56, 0.6260113)
names(NW_vals) <- c("NW_lo","NW_ref","NW_hi")

invlogit <- function(x) exp(x) / (1 + exp(x))

calc_row <- function(NW){
  eta <- intercept + slope * NW
  crash <- invlogit(eta)                     # monthly crash prob
  s_month <- 1 - crash
  s_year <- s_month^8                        # annual survival from crash-only
  list(NW = NW, eta = eta, crash = crash, s_month = s_month, s_year = s_year)
}

rows <- lapply(NW_vals, calc_row)
df <- do.call(rbind, lapply(rows, function(x) {
  data.frame(NW = x$NW, eta = x$eta, crash = x$crash,
             monthly_surv = x$s_month, annual_surv = x$s_year)
}))

# reference annual survival
s_year_ref <- df["NW_ref","annual_surv"]

# adjusted adult survival (relative to reference)
df$relative_surv <- df$annual_surv / as.numeric(s_year_ref)
df$adjusted_adult_surv <- s_base * df$relative_surv

# chick effects: both parents survive => chick_surv = s_year^2
df$chick_surv_only <- df$annual_surv^2
df$relative_chick_surv <- df$chick_surv_only / (as.numeric(s_year_ref)^2)
df$adjusted_fledge_prob <- p_fledge_base * df$relative_chick_surv
df$adjusted_fecundity <- df$adjusted_fledge_prob*0.4085

# format and print
options(digits = 8)
print(df)

###################################################
### Observed Gannet MPM (0.56 NW:SE proportion) ###
###################################################

# Define the age-based matrix population model (MPM) for observed gannet population
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_WT_MPM <- matrix(c(
  0,     0,      0,      0,      0.30106,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.922    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection
matrixDF <- tibble(
  x = rep(1:5, each = 5),
  y = rep(5:1, times = 5),
  z = as.vector(GANNE_WT_MPM)
)

# Calculate asymptotic population growth rate (lambda)
Lambda <- lambda(GANNE_WT_MPM)
Lambda  # Print the result

# Project population one time step into the future
N1 <- GANNE_WT_MPM %*% initial_abundance
N1

# Project the population over 50 years
years <- 50
N.projections <- matrix(0, nrow = 5, ncol = years + 1)
N.projections[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years) {
  N.projections[, i + 1] <- GANNE_WT_MPM %*% N.projections[, i]}

# Calculate total population over time
total_population <- colSums(N.projections)


######################################
## Gannet MPM 0.0 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_0_MPM <- matrix(c(
  0,     0,      0,      0,      0.30314,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92517    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF0 <- tibble(x = rep( 1:5, each = ncol(GANNE_0_MPM) ),
                    y = rep( 5:1, times = nrow(GANNE_0_MPM) ) ,
                    z = as.vector(GANNE_0_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda0 <-lambda(GANNE_0_MPM)
Lambda0

# Project population one time step into the future
N10 <- GANNE_0_MPM %*% initial_abundance
N10

# Loop through each year to update the population vector
years0 <- 50
N.projections0 <- matrix(0, nrow = nrow(GANNE_0_MPM), ncol = years + 1)
N.projections0[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years0) 
{N.projections0[, i + 1]<-GANNE_0_MPM %*% N.projections0[,i]}
N.projections0

# Calculate total population over time
total_population0 <- colSums(N.projections0)


######################################
## Gannet MPM 0.2 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_0.2_MPM <- matrix(c(
  0,     0,      0,      0,      0.30260,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92435    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF0.2 <- tibble(x = rep( 1:5, each = ncol(GANNE_0.2_MPM) ),
                      y = rep( 5:1, times = nrow(GANNE_0.2_MPM) ) ,
                      z = as.vector(GANNE_0.2_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda0.2 <-lambda(GANNE_0.2_MPM)
Lambda0.2

# Project population one time step into the future
N10.2 <- GANNE_0.2_MPM %*% initial_abundance
N10.2

# Project the population over 50 years
years0.2 <- 50
N.projections0.2 <- matrix(0, nrow = nrow(GANNE_0.2_MPM), ncol = years + 1)
N.projections0.2[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years0.2) 
{N.projections0.2[, i + 1]<-GANNE_0.2_MPM %*% N.projections0.2[,i]}
N.projections0.2

# Calculate total population over time
total_population0.2 <- colSums(N.projections0.2)


######################################
## Gannet MPM 0.4 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_0.4_MPM <- matrix(c(
  0,     0,      0,      0,      0.30186,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92321    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF0.4 <- tibble(x = rep( 1:5, each = ncol(GANNE_0.4_MPM) ),
                      y = rep( 5:1, times = nrow(GANNE_0.4_MPM) ) ,
                      z = as.vector(GANNE_0.4_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda0.4 <-lambda(GANNE_0.4_MPM)
Lambda0.4

# Project population one time step into the future
N10.4 <- GANNE_0.4_MPM %*% initial_abundance
N10.4

# Project the population over 50 years
years0.4 <- 50
N.projections0.4 <- matrix(0, nrow = nrow(GANNE_0.4_MPM), ncol = years + 1)
N.projections0.4[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years0.4) 
{N.projections0.4[, i + 1]<-GANNE_0.4_MPM %*% N.projections0.4[,i]}
N.projections0.4

# Calculate total population over time
total_population0.4 <- colSums(N.projections0.4)


######################################
## Gannet MPM 0.6 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_0.6_MPM <- matrix(c(
  0,     0,      0,      0,      0.30083,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92164    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF0.6 <- tibble(x = rep( 1:5, each = ncol(GANNE_0.6_MPM) ),
                      y = rep( 5:1, times = nrow(GANNE_0.6_MPM) ) ,
                      z = as.vector(GANNE_0.6_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda0.6 <-lambda(GANNE_0.6_MPM)
Lambda0.6

# Project population one time step into the future
N10.6 <- GANNE_0.6_MPM %*% initial_abundance
N10.6

# Project the population over 50 years
years0.6 <- 50
N.projections0.6 <- matrix(0, nrow = nrow(GANNE_0.6_MPM), ncol = years + 1)
N.projections0.6[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years0.6) 
{N.projections0.6[, i + 1]<-GANNE_0.6_MPM %*% N.projections0.6[,i]}
N.projections0.6

# Calculate total population over time
total_population0.6 <- colSums(N.projections0.6)


######################################
## Gannet MPM 0.8 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_0.8_MPM <- matrix(c(
  0,     0,      0,      0,      0.29942,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.91948    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF0.8 <- tibble(x = rep( 1:5, each = ncol(GANNE_0.8_MPM) ),
                      y = rep( 5:1, times = nrow(GANNE_0.8_MPM) ) ,
                      z = as.vector(GANNE_0.8_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda0.8 <-lambda(GANNE_0.8_MPM)
Lambda0.8

# Project population one time step into the future
N10.8 <- GANNE_0.8_MPM %*% initial_abundance
N10.8

# Project the population over 50 years
years0.8 <- 50
N.projections0.8 <- matrix(0, nrow = nrow(GANNE_0.8_MPM), ncol = years + 1)
N.projections0.8[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years0.8) 
{N.projections0.8[, i + 1]<-GANNE_0.8_MPM %*% N.projections0.8[,i]}
N.projections0.8

# Calculate total population over time
total_population0.8 <- colSums(N.projections0.8)


######################################
## Gannet MPM 1.0 NW:SE proportion ###
######################################

# Define the age-based matrix population model with adjustments based on 
# NW:SE proportion 
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_1.0_MPM <- matrix(c(
  0,     0,      0,      0,      0.29748,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.91649    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDF1.0 <- tibble(x = rep( 1:5, each = ncol(GANNE_1.0_MPM) ),
                      y = rep( 5:1, times = nrow(GANNE_1.0_MPM) ) ,
                      z = as.vector(GANNE_1.0_MPM) )

# Calculate asymptotic population growth rate (lambda)
Lambda1.0 <-lambda(GANNE_1.0_MPM)
Lambda1.0

# Project population one time step into the future
N11.0 <- GANNE_1.0_MPM %*% initial_abundance
N11.0

# Project the population over 50 years
years1.0 <- 50
N.projections1.0 <- matrix(0, nrow = nrow(GANNE_1.0_MPM), ncol = years + 1)
N.projections1.0[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years1.0) 
{N.projections1.0[, i + 1]<-GANNE_1.0_MPM %*% N.projections1.0[,i]}
N.projections1.0

# Calculate total population over time
total_population1.0 <- colSums(N.projections1.0)

###################################
### NW 95% prediction intervals ###
###################################

##################################
### Upper prediction intervals ###
##################################

# Define the age-based matrix population model at High 95% prediction interval
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_HiPred_MPM <- matrix(c(
  0,     0,      0,      0,      0.30067,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92140    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))

# Convert matrix to data frame for visual inspection 
matrixDFHi <- tibble(
  x = rep(1:5, each = 5),
  y = rep(5:1, times = 5),
  z = as.vector(GANNE_HiPred_MPM)
)

# Calculate asymptotic population growth rate (lambda)
LambdaHi <- lambda(GANNE_HiPred_MPM)
LambdaHi  # Print the result

# Project population one time step into the future
N1Hi <- GANNE_HiPred_MPM %*% initial_abundance
N1Hi

# Project the population over 50 years
years <- 50
N.projectionsHi <- matrix(0, nrow = 5, ncol = years + 1)
N.projectionsHi[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years) {
  N.projectionsHi[, i + 1] <- GANNE_HiPred_MPM %*% N.projectionsHi[, i]}

# Calculate total population over time
total_populationHi <- colSums(N.projectionsHi)

##################################
### Lower prediction intervals ###
##################################

# Define the age-based matrix population model (MPM) for wild-type gannets
# Matrix is ordered by age class (rows = to, columns = from)
GANNE_LoPred_MPM <- matrix(c(
  0,     0,      0,      0,      0.30146,   # Fecundity
  0.420, 0,      0,      0,      0,       # Fledgling -> Year2
  0,     0.852,  0,      0,      0,       # Year2 -> Year3
  0,     0,      0.908,  0,      0,       # Year3 -> Year4
  0,     0,      0,      0.910,  0.92260    # Year4 -> Adult
),
nrow = 5, byrow = TRUE,
dimnames = list(stageNames, stageNames))
# Convert matrix to data frame for visual inspection 
matrixDFLo <- tibble(
  x = rep(1:5, each = 5),
  y = rep(5:1, times = 5),
  z = as.vector(GANNE_LoPred_MPM)
)

# Calculate asymptotic population growth rate (lambda)
LambdaLo <- lambda(GANNE_LoPred_MPM)
LambdaLo  # Print the result

# Project population one time step into the future
N1Lo <- GANNE_LoPred_MPM %*% initial_abundance
N1Lo

# Project the population over 50 years
years <- 50
N.projectionsLo <- matrix(0, nrow = 5, ncol = years + 1)
N.projectionsLo[,1] <- initial_abundance

# Loop through each year to update the population vector
for (i in 1:years) {
  N.projectionsLo[, i + 1] <- GANNE_LoPred_MPM %*% N.projectionsLo[, i]}

# Calculate total population over time
total_populationLo <- colSums(N.projectionsLo)

#####################################################
### Combined plot: all wind scenario trajectories ###
#####################################################
#########################
### GLM COEFFICIENTS  ###
#########################

intercept <- -8.1477
slope     <- 1.6245

# Baseline adult annual survival from MPM
s_base <- 0.922

# Baseline fledging probability from MPM
p_fledge_base <- 0.737

#####################
### ANCHOR POINTS ###
#####################

NW_anchor <- c(0, 0.2, 0.4, 0.56, 0.6, 0.8, 1.0)

eta_anchor <- intercept + slope * NW_anchor
crash_anchor <- exp(eta_anchor) / (1 + exp(eta_anchor))
s_month_anchor <- 1 - crash_anchor
s_year_anchor <- s_month_anchor^8     # 8 months crash exposure

# Chick survival via both parents surviving
p_atleast_anchor <- 1 - s_year_anchor^2
fledge_surv_anchor <- 1 - p_atleast_anchor

# Reference point at 0.56 NW
idx_ref <- which(NW_anchor == 0.56)

relative_fledge_anchor <- fledge_surv_anchor / fledge_surv_anchor[idx_ref]
adj_fledge_anchor <- p_fledge_base * relative_fledge_anchor
adj_fec_anchor <- adj_fledge_anchor * 0.4085



####################################################################
### Using the quasibinomial GLM to adjust survival probabilities ###
####################################################################

# Using the coefficients to adjust adult and fledgling transitions

#################################
### Adult survival transition ###
#################################

data <- read.csv("GannetWindMasterERA5.csv")
str(data)
View(data)

data_no_oct <- data[data$Month != 10,]

NW_vals <- c(0.4862815, 0.56, 0.6260113)
names(NW_vals) <- c("NW_lo","NW_ref","NW_hi")

g1 <- data_no_oct %>%
  ggplot( aes(x = factor(Month), y = NW_prop_ERA5, group = Month, fill = NW_prop_ERA5) ) +
  geom_violin() +
  geom_point(pch = 21) +
  scico::scale_fill_scico( palette = "vik", name = "NW", begin = min(data_no_oct$NW_prop_ERA5), end = max(data_no_oct$NW_prop_ERA5) ) +
  theme_classic() +
  theme(aspect.ratio = 1,
        legend.position = "none") +
  labs(x = "Month", y = "Proportion of North-Westerly winds" )

data_annual <- tibble( NW_prop_ERA5 = tapply(data_no_oct$NW_prop_ERA5, data_no_oct$Year, mean),
                       Year = 1974:1976 )
g2 <- data_annual %>%
  ggplot( aes(x = "x", y = NW_prop_ERA5, fill = NW_prop_ERA5) ) +
  geom_violin() +
  geom_point(pch = 21) +
  scico::scale_fill_scico( palette = "vik", name = "NW", begin = min(data_no_oct$NW_prop_ERA5), end = max(data_no_oct$NW_prop_ERA5) ) +
  theme_classic() +
  theme(aspect.ratio = 1,
        legend.position = "none") +
  labs(y = "Proportion of North-Westerly winds" )




# data_no_oct <- data %>%
#   filter(Month != 10) %>%     # remove month 10 (October)
#   mutate(Month = factor(Month))

# --- Fit quasibinomial model ---
mDir <- glm( cbind(carcasses, bird.count - carcasses) ~ NW_prop_ERA5,
             family = quasibinomial,
             data = data_no_oct )

g3 <- visreg(mDir, xvar = "NW_prop_ERA5", scale = "response", rug = F, line = list(col = "grey30"), gg = T) +
  #geom_vline(xintercept = NW_vals[c(1:3)], col = "grey30", linetype = c("dashed", "solid", "dashed") ) +
  geom_point( inherit.aes = F, data = data_no_oct, aes(x = NW_prop_ERA5, y = Crash.ratio, fill = NW_prop_ERA5), pch = 21 ) +
  scale_y_continuous( breaks = seq(0, 1.2e-3, length.out = 5), labels = seq(0, 0.12, length.out = 5) ) +
  scico::scale_fill_scico( palette = "vik", name = "NW", begin = min(data_no_oct$NW_prop_ERA5), end = max(data_no_oct$NW_prop_ERA5) ) +
  theme_classic() +
  theme(aspect.ratio = 1,
        legend.position = "none") +
  labs(x = "Proportion of NW winds", y = "Monthly crashes (%)")

#########################
### GLM COEFFICIENTS  ###
#########################

intercept <- -8.1477
slope     <- 1.6245

# Baseline adult annual survival from MPM
s_base <- 0.922

# Baseline fledging probability from MPM
p_fledge_base <- 0.737

#####################
### ANCHOR POINTS ###
#####################

NW_anchor <- c(0, 0.2, 0.4, 0.56, 0.6, 0.8, 1.0)

eta_anchor <- intercept + slope * NW_anchor
crash_anchor <- exp(eta_anchor) / (1 + exp(eta_anchor))
s_month_anchor <- 1 - crash_anchor
s_year_anchor <- s_month_anchor^8     # 8 months crash exposure

# Chick survival via both parents surviving
p_atleast_anchor <- 1 - s_year_anchor^2
fledge_surv_anchor <- 1 - p_atleast_anchor

# Reference point at 0.56 NW
idx_ref <- which(NW_anchor == 0.56)

relative_fledge_anchor <- fledge_surv_anchor / fledge_surv_anchor[idx_ref]
adj_fledge_anchor <- p_fledge_base * relative_fledge_anchor
adj_fec_anchor <- adj_fledge_anchor * 0.4085


############################################
### CONTINUOUS WIND GRID FOR PROJECTIONS ###
############################################

NW_values <- seq(0, 1, length.out = 101)

# Interpolate fledging + fecundity to full grid
adj_fledge_cont <- approx(NW_anchor, adj_fledge_anchor, xout = NW_values)$y
adj_fec_cont    <- approx(NW_anchor, adj_fec_anchor,   xout = NW_values)$y


################################################
### ADULT SURVIVAL ADJUSTMENT FOR FULL GRID  ###
################################################

eta <- intercept + slope * NW_values
crash_probs <- exp(eta) / (1 + exp(eta))
s_month <- 1 - crash_probs
s_year  <- s_month^8

# Relative to NW=0.56 reference
i56 <- which.min(abs(NW_values - 0.56))
relative_survival <- s_year / s_year[i56]

adjusted_survival <- s_base * relative_survival


#######################################
### ADJUSTED PARAMETERS IN TABLES   ###
#######################################

results <- tibble(
  NW_prop = NW_values,
  Crash_Prob = crash_probs,
  Adjusted_Adult_Survival = adjusted_survival
)

fledging_table <- tibble(
  NW_prop = NW_values,
  Adjusted_Fledge_Prob = adj_fledge_cont,
  Adjusted_fecundity   = adj_fec_cont
)


###########################################
### BUILD MPM + PROJECT POPULATION      ###
###########################################

stageNames <- c("Fledglings", "Year2", "Year3", "Year4", "Adult")

initial_abundance <- c(5000, 3500, 3000, 7000, 12000)
names(initial_abundance) <- stageNames

Lambda <- rep(NA, length(NW_values))
years <- 50
total_population <- array(NA, dim = c(length(NW_values), years+1))


for (i in seq_along(NW_values)) {
  
  fec_i <- adj_fec_cont[i]
  surv_adult_i <- adjusted_survival[i]
  
  MPM <- matrix(
    c(
      0,      0,      0,      0,      fec_i,        # fecundity (wind-adjusted)
      0.420,  0,      0,      0,      0,            # Fledgling -> Year2
      0,      0.852,  0,      0,      0,            # Year2 -> Year3
      0,      0,      0.908,  0,      0,            # Year3 -> Year4
      0,      0,      0,      0.910,  surv_adult_i  # Year4 -> Adult; Adult survival
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(stageNames, stageNames)
  )
  
  Lambda[i] <- lambda(MPM)
  
  Nproj <- matrix(0, nrow = 5, ncol = years + 1)
  Nproj[,1] <- initial_abundance
  
  for (t in 1:years) {
    Nproj[, t+1] <- MPM %*% Nproj[, t]
  }
  
  total_population[i, ] <- colSums(Nproj)
}


###########################################################
### 7. PREPARE OUTPUT FOR G4 PLOT (TRAJECTORY DATAFRAME) ###
###########################################################

trajectoryDF <- tibble(
  Year = rep(0:years, each = length(NW_values)),
  NW   = rep(NW_values, times = years+1),
  N    = c(total_population)
)


##################################################
### 8. OPTIONAL: DEFINE REFERENCE BANDS FOR G4 ###
##################################################

trajectoryDF2 <- list(
  mean = trajectoryDF %>% filter(NW == 0.56),
  lwr  = trajectoryDF %>% filter(NW == 0.49),
  upr  = trajectoryDF %>% filter(NW == 0.63)
)


g4 <- trajectoryDF %>%
  ggplot( aes(x = Year, y = N/1000, group = NW, col = NW) ) +
  geom_line(linewidth = 1) +
  geom_line( inherit.aes = F, data = trajectoryDF2$mean, aes(x = Year, y = N/1000, group = NW), col = "grey30" ) +
  geom_line( inherit.aes = F, data = trajectoryDF2$lwr, aes(x = Year, y = N/1000, group = NW), col = "grey30", linetype = "dashed" ) +
  geom_line( inherit.aes = F, data = trajectoryDF2$upr, aes(x = Year, y = N/1000, group = NW), col = "grey30", linetype = "dashed" ) +
  scico::scale_colour_scico(palette = "vik") +
  theme_classic() +
  theme(aspect.ratio = 1) +
  labs( y = "Adult population (x1000)" )




pdf("C:/Users/Stefa/Desktop/Wind_adjusted_time_plot.pdf", height = 4, width = 8)

(g3 + g4)

dev.off()



################################################################################

#######################################
### ADJUSTED PARAMETERS IN TABLES   ###
#######################################

results <- tibble(
  NW_prop = NW_values,
  Crash_Prob = crash_probs,
  Adjusted_Adult_Survival = adjusted_survival
)

fledging_table <- tibble(
  NW_prop = NW_values,
  Adjusted_Fledge_Prob = adj_fledge_cont,
  Adjusted_fecundity   = adj_fec_cont
)


######################################
### BUILD MPM + PROJECT POPULATION ###
######################################

stageNames <- c("Fledglings", "Year2", "Year3", "Year4", "Adult")

initial_abundance <- c(5000, 3500, 3000, 7000, 12000)
names(initial_abundance) <- stageNames

Lambda <- rep(NA, length(NW_values))
years <- 50
total_population <- array(NA, dim = c(length(NW_values), years+1))


for (i in seq_along(NW_values)) {
  
  fec_i <- adj_fec_cont[i]
  surv_adult_i <- adjusted_survival[i]
  
  MPM <- matrix(
    c(
      0,      0,      0,      0,      fec_i,        # fecundity (wind-adjusted)
      0.420,  0,      0,      0,      0,            # Fledgling -> Year2
      0,      0.852,  0,      0,      0,            # Year2 -> Year3
      0,      0,      0.908,  0,      0,            # Year3 -> Year4
      0,      0,      0,      0.910,  surv_adult_i  # Year4 -> Adult; Adult survival
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(stageNames, stageNames)
  )
  
  Lambda[i] <- lambda(MPM)
  
  Nproj <- matrix(0, nrow = 5, ncol = years + 1)
  Nproj[,1] <- initial_abundance
  
  for (t in 1:years) {
    Nproj[, t+1] <- MPM %*% Nproj[, t]
  }
  
  total_population[i, ] <- colSums(Nproj)
}


################################
### PREPARE OUTPUT FOR PLOT  ###
################################

trajectoryDF <- tibble(
  Year = rep(0:years, each = length(NW_values)),
  NW   = rep(NW_values, times = years+1),
  N    = c(total_population)
)


######################################
###  DEFINE REFERENCE BANDS plot ###
######################################

trajectoryDF2 <- list(
  mean = trajectoryDF %>% filter(NW == 0.56),
  lwr  = trajectoryDF %>% filter(NW == 0.49),
  upr  = trajectoryDF %>% filter(NW == 0.63)
)


g4 <- trajectoryDF %>%
  ggplot( aes(x = Year, y = N/1000, group = NW, col = NW) ) +
  geom_line(linewidth = 1) +
  geom_line( inherit.aes = F, data = trajectoryDF2$mean, aes(x = Year, y = N/1000, group = NW), col = "grey30" ) +
  geom_line( inherit.aes = F, data = trajectoryDF2$lwr, aes(x = Year, y = N/1000, group = NW), col = "grey30", linetype = "dashed" ) +
  geom_line( inherit.aes = F, data = trajectoryDF2$upr, aes(x = Year, y = N/1000, group = NW), col = "grey30", linetype = "dashed" ) +
  scico::scale_colour_scico(palette = "vik") +
  theme_classic() +
  theme(aspect.ratio = 1) +
  labs( y = "Adult population (x1000)" )




#pdf("C:/Users/Stefa/Desktop/Wind_adjusted_time_plot.pdf", height = 4, width = 8)

#(g3 + g4)

#dev.off()
       
       
#################################
### Population numbers change ###
#################################
       
#Define time horizon and starting population size
       
years <- 0:50                      # 51-year projection
       
N0 <- 30000                       # Initial population size
       
       
# Store lambda values (population growth rates) in a named vector
      
lambda_vec <- c(WildType = Lambda,
                       "0.0"    = Lambda0,
                       "0.2"    = Lambda0.2,
                       "0.4"    = Lambda0.4,
                       "0.6"    = Lambda0.6,
                       "0.8"    = Lambda0.8,
                       "1.0"    = Lambda1.0)
       
# Project population growth over time for each lambda
population_growth <- sapply(lambda_vec, function(lambda) N0 * lambda^years)
       
       
# Convert to a data frame and include the year column
population_df <- data.frame(Year = years, population_growth)
       
       
# Check structure of population projections
View(population_df)
       
       
########################################
###Percentage difference calculations###
########################################


# WildType replicates
wt_cols <- grep("^WildType\\d+$", names(population_df), value = TRUE)

# Scenario columns
x_cols  <- grep("^X", names(population_df), value = TRUE)

# Baseline: mean WildType across replicates (per year)
wt_mean <- rowMeans(population_df[, wt_cols], na.rm = TRUE)

# Percent difference table
percent_diff_df <- data.frame(Year = population_df$Year)

for (col in x_cols) {
  scen <- sub("^X", "", col)  # strip "X" so names become "0.0", "0.2", ...
  percent_diff_df[[scen]] <- 100 * (population_df[[col]] - wt_mean) / wt_mean
}

# Preview percentage differences
#View(percent_diff_df)
       
       #################################################
       ### Analysis of weather trends at Ailsa Craig ###
       #################################################
       
       # Set working directory to access ERA5 wind data
      
       
       # Load required libraries
       
       
       # Import ERA5 monthly wind data
       data <- read.csv("1977to2024ERA5data .csv", stringsAsFactors = FALSE)
       
       # Inspect summary statistics of the dataset
       summary(data)
       
       # Extract the year from the 'year_month' column (format assumed to be "YYYY-MM")
       data$year <- substr(data$year_month, 1, 4)
       
       # Calculate the mean proportion of NW wind direction per year
       yearly_NW <- data %>%
         group_by(year) %>%
         summarise(mean_prop_NW = mean(prop_NW, na.rm = TRUE))
       
       # Convert 'year' to numeric for plotting and modelling
       yearly_NW <- yearly_NW %>%
         mutate(year = as.numeric(as.character(year)))
       
       # Plot yearly mean NW wind proportion over time
       
       ggplot(yearly_NW, aes(x = year, y = mean_prop_NW)) +
         geom_point(color = "black", size = 3) +                  # Plot data points
         labs(
           x = "Year",                                           
           y = "Mean NW Proportion"                              
         ) +
         scale_x_continuous(breaks = seq(min(yearly_NW$year), 
                                         max(yearly_NW$year), by = 10)) +  # Breaks per decade 
         theme_minimal() +                                        
         theme(
           axis.title = element_text(size = 24),                 
           axis.text = element_text(size = 22),                  
           axis.line = element_line(color = "black"),          
           plot.title = element_blank(), 
           panel.grid = element_blank(),
           panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
         )
       
       # Fit a linear regression model to test for temporal trends
       model <- lm(mean_prop_NW ~ year, data = yearly_NW)
       
       # Display model summary (no significant effect here)
       summary(model)
       
       # Check structure of summarised dataset
       summary(yearly_NW)
       
       # 95% predcition intervals (PIs)
       # Empirical 95% interval of annual NW proportions
       quantile(yearly_NW$mean_prop_NW, probs = c(0.025, 0.975), na.rm = TRUE)
       
       
       



# Remove workspace
rm(list = ls(all=TRUE))

heading <- "
#------------------------------------------------------------------------------------
#
# FILE:         Estimate_SEIR
# CONTACT:      Lisa Brouwers
# AFFILIATION:  FD-AN
# PROJECT:      Modelling COVID-19
#
#
# Created:      2020-03-15 
# Updated:      2020-04-20
# R version:    3.5.2
#
# What the script does: The base SEIR model of the report 
#                       'Skattning av peakdagen och antal infekterade i covid-19-utbrottet i Stockholms län',
#                       without the estimation. SEIR_base_model() takes all model parameters and initial values
#                       and returns the ODE output (S, E, I_symp, I_asymp, R per day), for use in an emulator.
#                       First write the directory where the project folder is saved in project.path below.
#                       
#                       
#                       
#------------------------------------------------------------------------------------
\n"





#-----------------------------------------------------------------------------------
# Paths
#-----------------------------------------------------------------------------------

# input your own path where folder is located in project.path.
project.path 	     <- ""


data.path 		     <- paste(project.path, "Data", sep="")


#---------------------------------------------------------------------------------------------------
# LIBRARIES
#---------------------------------------------------------------------------------------------------
require(deSolve)


#---------------------------------------------------------------------------------------------------
# Read data
#---------------------------------------------------------------------------------------------------


Stockholm_Data_10_april <- read.table(file=paste(data.path,"/Data_2020-04-14.txt",sep=""), sep = " ", header=TRUE)

# Take out population
load(file.path(data.path, "Sverige_population_2019.Rdata"))

Region_population <- dat_pop_region_totalt
r_name            <- levels(Region_population$ARegion)

region_namn <- unlist(strsplit(r_name, split="s län"))
region_namn <- unlist(strsplit(region_namn, split=" län"))
region_namn <- region_namn[-which(region_namn == "Riket")]

Region_population$ARegion <- region_namn

df_riket          <- data.frame(ARegion = "Riket", Pop = 2385128+ 5855459+ 2078886)
Region_population <- rbind(Region_population,df_riket)


#---------------------------------------------------------------------------------------------------
# Functions for analysis
#---------------------------------------------------------------------------------------------------

## Some important notes on notations

## p_symp := fraction reported cases. Denoted p_r in report. 
## p_asymp := fraction non-reported cases. Denoted p_o in report.
## p_lower_inf := how much lower infectivity non-reported cases have. Denoted q_o in report.
## t_b := 16 march 2020
## eta := rate of leaving incubation period. Denoted rho in report.
## gammaD := rate of recovery.
## delta, epsilon, theta := infectivity curve beta(t), estimated in the report, sampled here.
## E_init, I_symp_init, I_asymp_init, R_init := initial values at the first time point (default 17th February).



eta_value    <- 1/5.1
gammaD_value <- 1/5

SEIR_base_model <- function(p_symp = 0.5, p_lower_inf = 0.5, gammaD = gammaD_value, eta = eta_value,
                            delta, epsilon, theta,
                            E_init = 0, I_symp_init = Stockholm_Data_10_april$Incidens[1], I_asymp_init = 0, R_init = 0,
                            times = NULL){
 
  ## Population size Stockholm
  N <- Region_population[Region_population$ARegion == "Stockholm",2]
  
  ## Dates of the reported cases
  Datum     <- as.Date(Stockholm_Data_10_april$Datum)
  Day       <- as.numeric(Datum) - as.numeric(as.Date("2019-12-31"))
  
  t_b <- as.numeric(as.Date("2020-03-16")) - as.numeric(as.Date("2019-12-31")) # dagen för jobba hemma
  
  ## The time-dependent infectivity rate 
  beta_decrease <- function(t,  delta, epsilon, theta){
    
    res <- ((1-delta)/(1+exp(epsilon*(-(t-t_b)))) + delta)* theta 
    
    return(res)
  }
  
  beta.peak.free <- beta_decrease
  
  ## The SEIR model. 
  ## Note that the rate of going from latency to infectious is denoted eta here, rho in the report
  seir.model.asymptomatics <- function(time, state, parameters) {
    # S       <- state[1] # susceptibles
    # E       <- state[2] # latent/exposed but not infectious
    # I_symp  <- state[3] # infected who get reported
    # I_asymp <- state[4] # infected who remain non-reported
    # R       <- state[5] # recovered/immune
    par <- as.list(c(state, parameters))
    with(par, {
      dS        <- -beta.peak.free(time, delta, epsilon, theta) * S * I_symp/N - p_lower_inf*beta.peak.free(time, delta, epsilon, theta) * S * I_asymp/N
      dE        <- beta.peak.free(time, delta, epsilon, theta) * S * I_symp/N + p_lower_inf*beta.peak.free(time, delta, epsilon, theta) * S * I_asymp/N - eta*E
      dI_symp   <- p_symp * eta * E      - gammaD * I_symp
      dI_asymp  <- (1 - p_symp)* eta * E - gammaD * I_asymp
      dR        <- gammaD * (I_symp + I_asymp)
      dx        <- c(dS, dE, dI_symp, dI_asymp, dR)
      list(dx)
    }
    )
  }
  
  ## Initial values are arguments. The defaults are the main analysis: 
  ## 1 infectious individual at t_0 = 17th Ferbruary, everyone else susceptible
  init <- c(S = N - E_init - I_symp_init - I_asymp_init - R_init, E = E_init, I_symp = I_symp_init, I_asymp = I_asymp_init, R = R_init)
  
  model <- seir.model.asymptomatics
  
  ## Days to solve for. The default is the original analysis: first data day to 25 days after the last
  if(is.null(times)) times <- Day[1]:(Day[length(Day)]+14+11)
  
  out <- ode(y = init, times = times, func = model, parms = c(delta = delta, epsilon = epsilon, theta = theta))
  
  return(data.frame(out))
}


#---------------------------------------------------------------------------------------------------
# Example run
#---------------------------------------------------------------------------------------------------

## Main analysis of the report (p_symp 0.01, p_lower_inf 1) with its estimated infectivity parameters
out <- SEIR_base_model(p_symp = 0.01, p_lower_inf = 1, delta = 0.148, epsilon = -0.191, theta = 1.645)
head(out)

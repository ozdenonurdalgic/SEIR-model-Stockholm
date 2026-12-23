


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
# What the script does: It estimates the parameters of the infectivity described in the report 
#                       'Skattning av peakdagen och antal infekterade i covid-19-utbrottet i Stockholms län'.
#                       With these we are able to estimate the number of infectious individuals at different time points, 
#                       the cumulative number of infected, and the estimated effective basic reproduction number. 
#                       If you want to reproduce the results obtained, or change anything, first write the  
#                       directory where the project folder is saved on your own computer in poject.path below.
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
script.path 	     <- paste(project.path, "Script", sep="")
table.path         <- paste(project.path, "Results/Tables", sep="")
figure.path        <- paste(project.path, "Results/Figures", sep="")


#---------------------------------------------------------------------------------------------------
# LIBRARIES
#---------------------------------------------------------------------------------------------------
library(reshape2)
library(openxlsx)     # to write tables in excel
library(RColorBrewer)
require(rootSolve)    # to load function multiroot that finds roots to system of equations
require(deSolve)


#---------------------------------------------------------------------------------------------------
# Basic functions and set.up
#---------------------------------------------------------------------------------------------------

Blues <- brewer.pal(n = 9, name = "Blues")

roundUp <- function(x, level = c(1,2,4,5,6,8,10)) {
  if(length(x) != 1) stop("'x' must be of length 1")
  10^floor(log10(x)) * level[[which(x <= 10^floor(log10(x)) * level)[[1]]]]
}



## From a sample x, calculate a credibility interval with wanted level. 
CRI <- function(x, level = 0.95){
  n <- length(x)
  L = (1 - level) / 2
  U = 1 - (1 - level) / 2
  x <- sort(x)
  resL <- x[n * L] 
  resU <- x[n * U]
  #names(resL) <- paste((L * 100), "%") 
  #names(resU) <- paste((U * 100), "%")
  
  return(c(resL,resU))
  
}

CRI_90_low <- function(x){
  return(CRI(x, level = 0.9)[1])
}
CRI_90_up <- function(x){
  return(CRI(x, level = 0.9)[2])
}

CRI_95_low <- function(x){
  return(CRI(x, level = 0.95)[1])
}
CRI_95_up <- function(x){
  return(CRI(x, level = 0.95)[2])
}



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
## iter := In optimisation, how many iterations/guesses that are run.
## eta := rate of leaving incubation period. Denoted rho in report.



eta_value    <- 1/5.1
gammaD_value <- 1/5

## Tolerance for ode and optimisation. 
## This tolerance not always needed but better to be safe even though it takes a bit longer!
## For faster analysis use different tolerance, but know what it could mean.
Atol = 1e-8
Rtol = 1e-10

Estimate_function_Stockholm_only_local <- function(p_symp = 0.5, p_lower_inf = 0.5, gammaD = gammaD_value, eta = eta_value , iter = 20){
 
  ## Population size Stockholm
  N <- Region_population[Region_population$ARegion == "Stockholm",2]
  
  ## Daily incidence reported cases and their dates
  Incidence <- Stockholm_Data_10_april$Incidens
  Datum     <- as.Date(Stockholm_Data_10_april$Datum)
  Day       <- as.numeric(Datum) - as.numeric(as.Date("2019-12-31"))
  
  dayatmonth <- c(1,31,29,31,30,31,30,31,31,30,31,30,31)
  dayatyear <- cumsum(dayatmonth)
  Namedate <- as.Date(dayatyear, origin = "2019-12-31")
  
    
  Opt_par_names <- c("delta","epsilon","theta")
    
  ## Function to create guesses for the optimisation
  ## The range of the guesses can be changed, 
  ## these are good for the specific dates and parameter combinations of p_symp and p_lower_inf
  Guesses <- function(){ 
    
    u_d <- runif(1, 0.05, 0.6) # guess for delta 
    u_e <- runif(1,-0.6, 0)    # guess for epsilon
    u_t <-  runif(1, 0, 15)    # guess for theta

    return(c(u_d, u_e, u_t))
    
  }
  
  ## The time-dependent infectivity rate 
  beta_decrease <- function(t,  delta, epsilon, theta){
    
    t_b <- as.numeric(as.Date("2020-03-16")) - as.numeric(as.Date("2019-12-31")) # dagen för jobba hemma
    
    res <- ((1-delta)/(1+exp(epsilon*(-(t-t_b)))) + delta)* theta 
    
    return(res)
  }
  
  beta.peak.free <- beta_decrease
  
  ## The time-dependent basic reproductive number
  Basic_repr<- function(t,delta,epsilon,theta,gamma){ 
    res <- p_symp * beta.peak.free(t, delta, epsilon, theta) / gamma + (1 - p_symp) * p_lower_inf * beta.peak.free(t, delta, epsilon, theta) / gamma
    return(res)
  
  }
 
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
  
  ## assumption on initial number of infected. 
  ## In our main analysis we start with 1 infectious individual at t_0 = 17th Ferbruary 
  # init <- c(S = N - Incidence[1]*(1 + (1-p_symp)/p_symp), E = 0, I_symp = Incidence[1], I_asymp = Incidence[1]*(1-p_symp)/p_symp , R = 0)
  init <- c(S = N-Incidence[1],E = 0, I_symp = Incidence[1], I_asymp = 0 , R = 0)
  
  model <- seir.model.asymptomatics
  
  RSS <- function(parameters) {
        
    names(parameters) <- Opt_par_names
    Dummy_infectivity <- beta.peak.free(t = c(0: 700), delta = parameters[1], epsilon = parameters[2],  theta = parameters[3])
    # if the infectivity is negative, throw away guess
      if(min(Dummy_infectivity) < 0 ){
      res <- 10^12
      #print("negative infectivity")
      return(res)
    }else{
      # choose tolerance atol and rtol
      #out <- ode(y = init, times = Day, func = model, parms = parameters)
      out <- ode(y = init, times = Day, func = model, parms = parameters, atol = Atol, rtol = Rtol)
      
      
          
      fit_S <- out[ , 2]
      fit_I_symp <- out[ , 4]
      fit_I_asymp <- out[ , 5]
          
      fitted_incidence  <- beta.peak.free(out[,1], delta = parameters[1], epsilon = parameters[2],  theta = parameters[3]) * fit_S * fit_I_symp/N
        
      return(sum((Incidence - fitted_incidence)^2))
    }
  }
  


  print("Optimisation initialised")
  Guess <- Guesses()
  #conl <- list(maxit = 1000)
  conl <- list(maxit = 1000, abstol = Atol, reltol = Rtol)
  
  Opt <- 0
  Opt <- optim(Guess, RSS, control = list(conl), hessian = TRUE)

  while(Opt$convergence>0){
    
    Guess <- Guesses()
    Opt <- optim(Guess, RSS, control = list(conl), hessian = TRUE)

  }

  i = 1 
  
  while(i <= iter){
    Guess <- Guesses()
    # choose tolerance abstol and reltol
    conl <- list(maxit = 1000, parscale = c(0.000001, 1, 0.01), abstol = Atol, reltol = Rtol)
    #conl <- list(maxit = 1000, parscale = c(0.000001, 1, 0.01)) 
    #conl <- list(maxit = 1000, parscale = c(0.0001, 0.1, 0.0001)) 
    
    Opt2 <- optim(Guess, RSS, control = list(conl), hessian = TRUE)
   
    if((Opt2$convergence == 0)){
      
      if( ((i/iter)*100) %% 10 == 0){ 
        How_much_done <- (i/iter)*100
        print(paste(How_much_done,"% done", sep=""))
      }
      
      i = i + 1
      if(Opt2$value < Opt$value){Opt <- Opt2}
    }
    
  }
  
  
  Opt_par <- Opt$par
  Opt_par <- setNames(Opt$par, Opt_par_names)
  return(list(Observed_incidence = Incidence, Population_size = N, Day = Day, dayatyear = dayatyear, Namedate = Namedate, Optimisation = Opt, Infectivity = beta.peak.free, Basic_reproduction = Basic_repr, Initial_values = init, SEIR_model = model))
}



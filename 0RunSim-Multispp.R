#####################################################################################
# Authors: Shertzer and Cao
#####################################################################################
# Multispp sim to study discarding
# The main levers for implementing management actions would be through the following inputs:
#   1. "effort" can be used to implement spatial, temporal, or spatio-temporal closures. Note, space is explicit
#        in this model, but with annual time steps time is implicit, with temporal closures implemented through
#        a general reduction. Effort-shifting within a year simply means that a 3-month closure does not equal 75% effort.
#   2. "q" might be used to model certain gear changes that would affect catchability
#   3. "L50.sel.L" would be used to capture minimum size limit
#   4. "Dmort" would be used to model management measures that affect discard mortality rate
#   5. "max.sel.L" could be used to model spp-specific closures, where overall effort is not affected but fish must be discarded

# Update 6.7.2022 to include space-time variation in Dmort and in selectivity parameters
# Update 6.8.2022 Added a second fleet; recreational is fleet1, comm is fleet2
# Update 8.17.2022 Begin customizing to red snapper
# Update 8.24.2022 Customized for red snapper, but still need effort information and estimates of q.
# Update 9.14.2022 Added mean age and mean wgt of the popn to the output

# Update 5.10.2024 Add black sea bass. Order of spp matters. 1=RS, 2=BSB
# Update 6.27.2024 Add four more species. Order of spp matters. 1=RS, 2=BSB, 3=Gag, 4=RG, 5=RP, 6=VS
####################################################################################
# Clear any existing code
graphics.off()
rm(list = ls(all = TRUE))

setwd('/Users/jcao22/My Drive (souketu@gmail.com)/WORK_NCSU/Research_NCSU_active/Discards project - multispp/SimModel/S8')

library(truncnorm)
source("/Users/jcao22/My Drive (souketu@gmail.com)/WORK_NCSU/Research_NCSU_active/Discards project - multispp/SimModel/1SimFcns.R") # Misc functions used here

# set the RN seed for repeatability if generating stochastic results
set.seed(6212975)

#####################################################################################
# Define dimensions of the primary array
nspp <- 6 # number of species in the complex, order of species: RS, BSB, Gag, RG, RP, VS
narea <- 6 # number of areas
nyr <- 200 # number of years
nages <- 50 # number of ages modeled for each spp; M will determine effective number of ages (no plus group modeled)

# abundance, landings.mt, landings.knum, discards.mt, discards.knum
N <- L.mt1 <- L.num1 <- D.mt1 <- D.num1 <- L.mt2 <- L.num2 <- D.mt2 <- D.num2 <- array(data = NA, dim = c(nspp, narea, nyr, nages))
effort1 <- matrix(c(1.50, 2.12, 0.81, 0.27, 0.64, 0.66), byrow = F, nrow = narea, ncol = nyr) # Fleet 1 (recreational) fishing effort by area and time; can be used to implement spatial, temporal, or spatio-temporal closures
effort2 <- matrix(c(2.08, 0.88, 0.98, 0.54, 0.12, 1.40), byrow = F, nrow = narea, ncol = nyr) # Fleet 2 (commercial) fishing effort by area and time; can be used to implement spatial, temporal, or spatio-temporal closures

effort1[,101:nyr]=effort1[,101:nyr]*(3/4)
effort2[,101:nyr] <-effort2[,101:nyr]*(3/4)

q1 <- q2 <- Frate1 <- Frate2 <- Dmort1 <- Dmort2 <- array(data = NA, dim = c(nspp, narea, nyr)) # F=q*effort. q1 for fleet1, q2 for fleet2, q can be used to model correlation among spp, or implementation of gear changes by space or time

# Note, in the code below, q is static, which could be modified to reflect gear changes
# q for vs - 0.04(rec); 0.2(com)
q1[1:nspp, , ] <- c(0.38, 0.98, 0.38, 0.27, 0.105, 0.04)
# q1[1:nspp, ,101:nyr] <- c(0.342, 0.81) #Scenario1 of RS model used this line to implement a 10% reduction in q
q2[1:nspp, , ] <- c(0.03, 0.04, 0.33, 0.098, 0.099, 0.2)

# Discard mortality rate by spp, initially set equal across space and time, which can be modified later in the code
# 7/24 updated discard mortalities with higher values in deeper water; 
# set the shallow/deep differential of red grouper to be the same as gag 0.2*(0.356/0.15), 
# set the differential of vermilion to be the same as red snapper. 
# Not sure what to do about red porgy. Maybe the papers by Jeff Pulver can help with this. One is a SEDAR working paper and one is a publication.  
Dmort1.spp.shallow <- c(0.23, 0.14, 0.15, 0.2, 0.41, 0.38) # recreational discard M <35m
Dmort1.spp.deep <- c(0.25, 0.5, 0.356, 0.47, 0.41, 0.41) # recreational discard M >35m
Dmort2.spp.shallow <- c(0.32, 0.19, 0.24, 0.2, 0.53, 0.41) # commercial discard M <35m
Dmort2.spp.deep <- c(0.35, 0.68, 0.57, 0.48, 0.53, 0.45) # commercial discard M >35m

# F, Dmort by spp, area, year for each fleet
for (ispp in 1:nspp) {
  Frate1[ispp, , ] <- q1[ispp, , ] * effort1
  Frate2[ispp, , ] <- q2[ispp, , ] * effort2
  Dmort1[ispp, 1:3, ] <- Dmort1.spp.shallow[ispp]
  Dmort1[ispp, 4:6, ] <- Dmort1.spp.deep[ispp]
  Dmort2[ispp, 1:3, ] <- Dmort2.spp.shallow[ispp]
  Dmort2[ispp, 4:6, ] <- Dmort2.spp.deep[ispp]
}

# distribution of species' abundance by area; must sum to one for each spp
# Relative abundances from Jie's VAST output
Ndist.area <- matrix(0, nrow = nspp, ncol=narea)
# For each area, entries in order of spp1(RS), spp2(BSB), etc.
Ndist.area[, 1] <- c(0.113212965,	0.482978090,	0.385803700,	0.212920040,	0.203610018,	0.323877790)
Ndist.area[, 2] <- c(0.630918914,	0.447602320,	0.180450850,	0.078910880,	0.017114772,	0.242081190)
Ndist.area[, 3] <- c(0.011768717,	0.015276250,	0.017610960,	0.026092540,	0.001024157,	0.011101014)
Ndist.area[, 4] <- c(0.030693837,	0.020843030,	0.230161010,	0.504384820,	0.341374452,	0.158397012)
Ndist.area[, 5] <- c(0.206592225,	0.028853670,	0.167980880,	0.115799100,	0.429224560,	0.261132173)
Ndist.area[, 6] <- c(0.006813342,	0.004446650,	0.017992590,	0.061892630,	0.007652043,	0.003410821)

# Current model only has recruits near-shore; may not be true for all additional species
# update on 6/27/24 - for gag, RG, RP, and VS recruits are partitioned based on the proportions of abundance in each area
# update on 12/15/24 - for RS, BSB, Gag and RG, recruits start in the shallow region 1-3; for RP and VS recruits distributed according to VAST results
Ndist.recruits.area <- matrix(0, nrow = nspp, ncol=narea)
Ndist.recruits.area[, 1] <- c(0.113212965+0.030693837, 0.482978090+0.020843030, 0.385803700+0.230161010, 0.212920040+0.504384820, 0.203610018, 0.323877790)
Ndist.recruits.area[, 2] <- c(0.630918914+0.206592225, 0.447602320+0.028853670,	0.180450850+0.167980880,	0.078910880+0.115799100, 0.017114772, 0.242081190)
Ndist.recruits.area[, 3] <- c(0.011768717+0.006813342, 0.015276250+0.004446650,	0.017610960+0.017992590,	0.026092540+0.061892630, 0.001024157,	0.011101014)
Ndist.recruits.area[, 4] <- c(0,	0,	0,	0,	0.341374452, 0.158397012)
Ndist.recruits.area[, 5] <- c(0,	0,	0,	0,	0.429224560, 0.261132173)
Ndist.recruits.area[, 6] <- c(0,	0,	0,	0,	0.007652043, 0.003410821)

# Current model only has ontogenetic movement for age 2; may need more ages for additional species
# update on 12/13/24 - RS and BSB (Estuarine/shallow phase as juveniles, Age-1 start in the shallow region, a porportion
# of age-2 fish move offshore, with that proportion set such that the VAST output is matched between latitudinal region inshore and offshore)
# 
Migration.age2 <- matrix(0, nrow = nspp, ncol=narea)

Migration.age2[, 1] <- c(0.786710311,0.958630099,0.62634059,0.296833399,0.373607009,0.671562745) # 0.786710311=0.113212965/(0.113212965+0.030693837) the proportion that stay near-shore
Migration.age2[, 2] <- c(0.753325997,0.939441059,0.517894424,0.405273936,0.038344754,0.481070671) 
Migration.age2[, 3] <- c(0.633337619,0.774543804,0.494640563,0.296556113,0.118042115,0.764962804) 
Migration.age2[, 4] <- 1 - Migration.age2[, 1] # the proportion that move off-shore
Migration.age2[, 5] <- 1 - Migration.age2[, 2] # 
Migration.age2[, 6] <- 1 - Migration.age2[, 3] # 


############### LIFE-HISTORY CHARACTERISTICS######################################################
# Life-history parms are from SEDAR assessments, unless otherwise stated
R0 <- c(437000, 70839380, 527087, 359749, 3429757, 6298896) # Average annual unfished recruitment (scales the popn)
h <- c(0.99, 0.99, 0.899, 0.87, 0.378, 0.691) # Steepness of the Beverton-Holt spawner-recruit relationship
logR.sd <- c(0.0, 0.0, 0.0, 0.0, 0.0, 0.0) # Standard deviation of log recruitment

Linf <- c(911, 480, 1161, 848.2, 422.6, 506) # in mm
K <- c(0.24, 0.183, 0.168, 0.213, 0.3, 0.12) # Growth coeffient
a0 <- c(-0.33, -0.94, -1.11, -0.67, -1.47, -3.5) # Theoretical age at size 0

M <- c(0.11, 0.375, 0.15, 0.14, 0.22, 0.22) # used to scale age-dependent M
A50.mat <- c(1.22, 1.003, 4.64, 2.99, 1.50, 0.486) # Age at 50% maturity; maturity parameters estimated as logistic fcn from empirical values
slope.mat <- c(1.28, 2.87, 0.976, 0.987, 1.57, 4.52) # Slope of maturity ogive
A50.prop.female <- c(-10, 3.83, 10.55, 7.73, 3.51, 967) # Age at 50% prop female; Enter -10 for 50:50
slope.prop.female <- c(0, -0.85, -0.79, -0.534, -0.66, -0.00078) # Slope of sex transition ogive; Enter 0 for 50:50

a.lw <- c(0.0000000165, 0.0000000502, 0.0000000182, 0.000000008418, 0.000000027, 0.000000021) # Length-weight coefficient (wgt in kg)
b.lw <- c(2.99, 2.77, 2.94, 3.1, 2.894, 2.91) # Length-weight exponent

############ SELECTIVITIES####################################
# Define selectivity parameters
L50.sel1 <- slope.sel1 <- L50.sel.L1 <- slope.sel.L1 <- max.sel.L1 <- array(data = NA, dim = c(nspp, narea, nyr)) # fleet1
L50.sel2 <- slope.sel2 <- L50.sel.L2 <- slope.sel.L2 <- max.sel.L2 <- array(data = NA, dim = c(nspp, narea, nyr)) # fleet2

# Length-based selectivity of catch of fleet1 (recreational)
L50.sel.spp.baselevel1 <- c(343, 217, 200, 289, 254, 261) # in mm; a vector with a value for each spp
slope.sel.spp.baselevel1 <- c(0.015, 0.06, 0.07, 0.09, 0.177, 0.484) # a vector with a value for each spp

# Length-based selectivity of catch of fleet2 (commercial)
L50.sel.spp.baselevel2 <- c(428, 184, 200, 289, 289, 262) # in mm; a vector with a value for each spp
slope.sel.spp.baselevel2 <- c(0.02, 0.09, 0.07, 0.09, 0.14, 0.487) # a vector with a value for each spp

# Length-based selectivity of landings (retention);
L50.sel.L.spp.baselevel1 <- c(0, 345, 591, 494, 344, 275) # L50 of retained catch, could implement spp-specific size limits or slot limits here
slope.sel.L.spp.baselevel1 <- c(10, 0.095, 0.031, 0.055, 0.085, 0.149)
max.sel.L.spp.baselevel1 <- c(0.15, 1.0, 1.0, 1.0, 1.0, 1.0) # can be used to model seasonal closures on landings, but where effort shifts toward discards

L50.sel.L.spp.baselevel2 <- c(0, 302, 742.6, 596, 325, 291) # L50 of retained catch, could implement spp-specific size limits or slot limits here
slope.sel.L.spp.baselevel2 <- c(10, 0.072, 0.023, 0.040, 0.090, 0.262)
max.sel.L.spp.baselevel2 <- c(0.8, 1.0, 1.0, 1.0, 1.0, 1.0) # can be used to model seasonal closures on landings, but where effort shifts toward discards

for (ispp in 1:nspp) {
  L50.sel1[ispp, , ] <- L50.sel.spp.baselevel1[ispp]
  slope.sel1[ispp, , ] <- slope.sel.spp.baselevel1[ispp]
  L50.sel.L1[ispp, , ] <- L50.sel.L.spp.baselevel1[ispp]
  slope.sel.L1[ispp, , ] <- slope.sel.L.spp.baselevel1[ispp]
  max.sel.L1[ispp, , ] <- max.sel.L.spp.baselevel1[ispp]

  L50.sel2[ispp, , ] <- L50.sel.spp.baselevel2[ispp]
  slope.sel2[ispp, , ] <- slope.sel.spp.baselevel2[ispp]
  L50.sel.L2[ispp, , ] <- L50.sel.L.spp.baselevel2[ispp]
  slope.sel.L2[ispp, , ] <- slope.sel.L.spp.baselevel2[ispp]
  max.sel.L2[ispp, , ] <- max.sel.L.spp.baselevel2[ispp]
}


############ DEFINE VECTORS##################################
ages <- 1:nages
M.scale <- A50.sel <- rep(0, length = nspp)
len.mm <- wgt.kg <- wgt.mt <- mat <- proportion.female <- Mlorenzen <- M.age <- reprod <- matrix(0, nrow = nspp, ncol = nages)
#set mat.male to a vector of all 1's for gag, RG, and RP, and set mat.male to a vector of all 0's for RS, BSB, and VS
mat.male <- matrix(0, nrow = nspp, ncol = nages)
mat.male[3:5,] = 1
mat.male[c(1,2,6),] = 0

sel.catch.mean1 <- retention.mean1 <- sel.L.mean1 <- sel.D.mean1 <- matrix(0, nrow = nspp, ncol = nages)
sel.catch.mean2 <- retention.mean2 <- sel.L.mean2 <- sel.D.mean2 <- matrix(0, nrow = nspp, ncol = nages)
sel.catch1 <- retention1 <- sel.L1 <- sel.D1 <- array(data = NA, dim = c(nspp, narea, nyr, nages))
sel.catch2 <- retention2 <- sel.L2 <- sel.D2 <- array(data = NA, dim = c(nspp, narea, nyr, nages))

for (ispp in 1:nspp) {
  len.mm[ispp, ] <- vonBert(ages, Linf[ispp], K[ispp], a0[ispp])
  mat[ispp, ] <- logistic(ages, a = slope.mat[ispp], b = A50.mat[ispp])
  proportion.female[ispp, ] <- logistic(ages, a = slope.prop.female[ispp], b = A50.prop.female[ispp])
  Mlorenzen[ispp, ] <- M.lorenzen(length = 0.1 * len.mm[ispp, ], a = 0.0, b = -1.0) # parameter values from Lorenzen et al.2022 review manuscript

  sel.catch.mean1[ispp, ] <- logistic(len.mm[ispp, ], a = slope.sel.spp.baselevel1[ispp], b = L50.sel.spp.baselevel1[ispp])
  retention.mean1[ispp, ] <- max.sel.L.spp.baselevel1[ispp] * logistic(len.mm[ispp, ], a = slope.sel.L.spp.baselevel1[ispp], b = L50.sel.L.spp.baselevel1[ispp])
  sel.L.mean1[ispp, ] <- sel.catch.mean1[ispp, ] * retention.mean1[ispp, ]
  sel.D.mean1[ispp, ] <- sel.catch.mean1[ispp, ] * (1 - retention.mean1[ispp, ])

  sel.catch.mean2[ispp, ] <- logistic(len.mm[ispp, ], a = slope.sel.spp.baselevel2[ispp], b = L50.sel.spp.baselevel2[ispp])
  retention.mean2[ispp, ] <- max.sel.L.spp.baselevel2[ispp] * logistic(len.mm[ispp, ], a = slope.sel.L.spp.baselevel2[ispp], b = L50.sel.L.spp.baselevel2[ispp])
  sel.L.mean2[ispp, ] <- sel.catch.mean2[ispp, ] * retention.mean2[ispp, ]
  sel.D.mean2[ispp, ] <- sel.catch.mean2[ispp, ] * (1 - retention.mean2[ispp, ])

  A50.sel[ispp] <- ages[which(abs(sel.catch.mean1[ispp, ] - 0.5) == min(abs(sel.catch.mean1[ispp, ] - 0.5)))[1]]
  M.scale[ispp] <- M[ispp] / mean(Mlorenzen[ispp, A50.sel[ispp]:nages]) # scale to age at 50% catch selex of fleet1 (dominant fleet)
  M.age[ispp, ] <- M.scale[ispp] * Mlorenzen[ispp, ]

  for (iloc in 1:narea) {
    for (iyr in 1:(nyr)) {
      sel.catch1[ispp, iloc, iyr, ] <- logistic(len.mm[ispp, ], a = slope.sel1[ispp, iloc, iyr], b = L50.sel1[ispp, iloc, iyr])
      retention1[ispp, iloc, iyr, ] <- max.sel.L1[ispp, iloc, iyr] * logistic(len.mm[ispp, ], a = slope.sel.L1[ispp, iloc, iyr], b = L50.sel.L1[ispp, iloc, iyr])
      sel.catch2[ispp, iloc, iyr, ] <- logistic(len.mm[ispp, ], a = slope.sel2[ispp, iloc, iyr], b = L50.sel2[ispp, iloc, iyr])
      retention2[ispp, iloc, iyr, ] <- max.sel.L2[ispp, iloc, iyr] * logistic(len.mm[ispp, ], a = slope.sel.L2[ispp, iloc, iyr], b = L50.sel.L2[ispp, iloc, iyr])

      sel.L1[ispp, iloc, iyr, ] <- sel.catch1[ispp, iloc, iyr, ] * retention1[ispp, iloc, iyr, ]
      sel.D1[ispp, iloc, iyr, ] <- sel.catch1[ispp, iloc, iyr, ] * (1 - retention1[ispp, iloc, iyr, ])
      sel.L2[ispp, iloc, iyr, ] <- sel.catch2[ispp, iloc, iyr, ] * retention2[ispp, iloc, iyr, ]
      sel.D2[ispp, iloc, iyr, ] <- sel.catch2[ispp, iloc, iyr, ] * (1 - retention2[ispp, iloc, iyr, ])
    }
  }
}

wgt.kg <- a.lw * len.mm^b.lw
wgt.mt <- wgt.kg / 1000

#####################################################################################
Phi.0 <- rep(0, length = nspp)
logR.resid <- matrix(0, nrow = nspp, ncol = nyr)

# Compute the number of spawners per recruit of an unfished population (Phi.0) and recruitment resids
for (ispp in 1:nspp) {
  reprod[ispp, ] <- (proportion.female[ispp, ] * mat[ispp, ] + (1-proportion.female[ispp, ]) * mat.male[ispp,]) * wgt.mt[ispp, ]

  N.pr0 <- rep(1, nages) # Number of spawners per recruit at age
  for (iage in 1:(nages - 1))
  {
    N.pr0[iage + 1] <- N.pr0[iage] * exp(-M.age[ispp, iage])
  }
  Phi.0[ispp] <- sum(N.pr0 * reprod[ispp, ]) # Spawners per recruit based on mature female biomass

  logR.resid[ispp, ] <- rnorm(nyr, mean = 0, sd = logR.sd[ispp]) # generate recruitment residuals
  logR.resid[ispp, ] <- logR.resid[ispp, ] - mean(logR.resid[ispp, ]) # center on zero
}


#####################################################################################
# Initial conditions assumes equilibrium age structure given initial F, divided among
# areas in proportions specified by Ndist.area. Initializes using F(time=1) averaged across areas.

for (ispp in 1:nspp) {
  N.pr1 <- rep(1, nages) # Number of spawners per recruit at age
  Finitial1 <- mean(Frate1[ispp, 1:narea, 1])
  Dmort.initial1 <- mean(Dmort1[ispp, 1:narea, 1])
  Finitial2 <- mean(Frate2[ispp, 1:narea, 1])
  Dmort.initial2 <- mean(Dmort2[ispp, 1:narea, 1])

  Zage <- Finitial1 * sel.L.mean1[ispp, ] + Finitial1 * sel.D.mean1[ispp, ] * Dmort.initial1 +
    Finitial2 * sel.L.mean2[ispp, ] + Finitial2 * sel.D.mean2[ispp, ] * Dmort.initial2 +
    M.age[ispp, ]
  for (iage in 1:(nages - 1))
  {
    N.pr1[iage + 1] <- N.pr1[iage] * exp(-Zage[iage])
  }
  Phi.F <- sum(N.pr1 * reprod[ispp, ]) # Spawners per recruit based on mature female biomass

  R.eq <- R0[ispp] * (4 * h[ispp] * Phi.F - (1 - h[ispp]) * Phi.0[ispp]) / ((5 * h[ispp] - 1) * Phi.F)
  if (R.eq < 1) {
    R.eq <- 1
  } # Catch numerical possibility that equilibrium R is negative
  N.age <- R.eq * N.pr1
  for (iloc in 1:narea) {
    # N[ispp, iloc, 1, 1:nages] <- N.age * Ndist.area[ispp, iloc]
    N[ispp, iloc, 1, 1] <- N.age[1] * Ndist.recruits.area[ispp, iloc]
    N[ispp, iloc, 1, 2:nages] <- N.age[2:nages] * Ndist.area[ispp, iloc]
  }
}

#####################################################################################
# Simulate the stock dynamics

SSB <- cpue1 <- cpue2 <- array(data = NA, dim = c(nspp, narea, nyr))
for (iyr in 1:(nyr)) {
  for (ispp in 1:nspp) {
    #N[ispp, c(1, 4), iyr, 2] <- N[ispp, 1, iyr, 2] * Migration.age2[ispp, c(1, 4)]
    #N[ispp, c(2, 5), iyr, 2] <- N[ispp, 2, iyr, 2] * Migration.age2[ispp, c(2, 5)]
    #N[ispp, c(3, 6), iyr, 2] <- N[ispp, 3, iyr, 2] * Migration.age2[ispp, c(3, 6)]
    # update 12/15/24 
  # for RS and BSB
    if(ispp %in% c(1,2)&iyr>1){
      N[ispp, c(1, 4), iyr, 2] <- N[ispp, 1, iyr, 2] * Migration.age2[ispp, c(1, 4)]
      N[ispp, c(2, 5), iyr, 2] <- N[ispp, 2, iyr, 2] * Migration.age2[ispp, c(2, 5)]
      N[ispp, c(3, 6), iyr, 2] <- N[ispp, 3, iyr, 2] * Migration.age2[ispp, c(3, 6)]
    }
  # for Gag
    if(ispp==3&iyr>1){
      for(aa in 2:round(A50.mat[3])){
        N[ispp, c(1, 4), iyr, aa] <- N[ispp, 1, iyr, aa] * c(1-0.356689,0.356689)
        N[ispp, c(2, 5), iyr, aa] <- N[ispp, 2, iyr, aa] * c(1-0.356689,0.356689)
        N[ispp, c(3, 6), iyr, aa] <- N[ispp, 3, iyr, aa] * c(1-0.356689,0.356689)
      }
      for(aaa in (round(A50.mat[3])+1):nages){
        N[ispp, c(1, 4), iyr, aaa] <- N[ispp, 1, iyr, aa] * c(0,1)
        N[ispp, c(2, 5), iyr, aaa] <- N[ispp, 2, iyr, aa] * c(0,1)
        N[ispp, c(3, 6), iyr, aaa] <- N[ispp, 3, iyr, aa] * c(0,1)
      }
    }
  # for RG
    if(ispp==4&iyr>1){
      for(aa in 2:round(A50.mat[4])){
        N[ispp, c(1, 4), iyr, aa] <- N[ispp, 1, iyr, aa] * c(1-0.5038907,0.5038907)
        N[ispp, c(2, 5), iyr, aa] <- N[ispp, 2, iyr, aa] * c(1-0.5038907,0.5038907)
        N[ispp, c(3, 6), iyr, aa] <- N[ispp, 3, iyr, aa] * c(1-0.5038907,0.5038907)
      }
      for(aaa in (round(A50.mat[4])+1):nages){
        N[ispp, c(1, 4), iyr, aaa] <- N[ispp, 1, iyr, aa] * c(0,1)
        N[ispp, c(2, 5), iyr, aaa] <- N[ispp, 2, iyr, aa] * c(0,1)
        N[ispp, c(3, 6), iyr, aaa] <- N[ispp, 3, iyr, aa] * c(0,1)
      }
    }

  # for RP and VS, no action  
    
    for (iloc in 1:narea) {
      Zage <- Frate1[ispp, iloc, iyr] * sel.L1[ispp, iloc, iyr, ] + Frate1[ispp, iloc, iyr] * sel.D1[ispp, iloc, iyr, ] * Dmort1[ispp, iloc, iyr] +
        Frate2[ispp, iloc, iyr] * sel.L2[ispp, iloc, iyr, ] + Frate2[ispp, iloc, iyr] * sel.D2[ispp, iloc, iyr, ] * Dmort2[ispp, iloc, iyr] +
        M.age[ispp, ]
      L.num1[ispp, iloc, iyr, 1:nages] <- Frate1[ispp, iloc, iyr] * sel.L1[ispp, iloc, iyr, ] / (Zage) * N[ispp, iloc, iyr, 1:nages] * (1 - exp(-Zage))
      D.num1[ispp, iloc, iyr, 1:nages] <- Frate1[ispp, iloc, iyr] * sel.D1[ispp, iloc, iyr, ] * Dmort1[ispp, iloc, iyr] / (Zage) * N[ispp, iloc, iyr, 1:nages] * (1 - exp(-Zage))
      L.mt1[ispp, iloc, iyr, 1:nages] <- L.num1[ispp, iloc, iyr, 1:nages] * wgt.mt[ispp, ]
      D.mt1[ispp, iloc, iyr, 1:nages] <- D.num1[ispp, iloc, iyr, 1:nages] * wgt.mt[ispp, ]

      L.num2[ispp, iloc, iyr, 1:nages] <- Frate2[ispp, iloc, iyr] * sel.L2[ispp, iloc, iyr, ] / (Zage) * N[ispp, iloc, iyr, 1:nages] * (1 - exp(-Zage))
      D.num2[ispp, iloc, iyr, 1:nages] <- Frate2[ispp, iloc, iyr] * sel.D2[ispp, iloc, iyr, ] * Dmort2[ispp, iloc, iyr] / (Zage) * N[ispp, iloc, iyr, 1:nages] * (1 - exp(-Zage))
      L.mt2[ispp, iloc, iyr, 1:nages] <- L.num2[ispp, iloc, iyr, 1:nages] * wgt.mt[ispp, ]
      D.mt2[ispp, iloc, iyr, 1:nages] <- D.num2[ispp, iloc, iyr, 1:nages] * wgt.mt[ispp, ]

      SSB[ispp, iloc, iyr] <- sum(N[ispp, iloc, iyr, 1:nages] * reprod[ispp, ])
      cpue1[ispp, iloc, iyr] <- sum(L.num1[ispp, iloc, iyr, 1:nages]) / effort1[iloc, iyr]
      cpue2[ispp, iloc, iyr] <- sum(L.num2[ispp, iloc, iyr, 1:nages]) / effort2[iloc, iyr]
    } # area loop

    if (iyr < nyr) {
      SSBsumarea <- sum(SSB[ispp, 1:narea, iyr])
      recruits <- BH.fcn(S = SSBsumarea, h = h[ispp], R0 = R0[ispp], Phi.0 = Phi.0[ispp]) * exp(logR.resid[ispp, iyr + 1])

      for (iloc in 1:narea) {
        Zage <- Frate1[ispp, iloc, iyr] * sel.L1[ispp, iloc, iyr, ] + Frate1[ispp, iloc, iyr] * sel.D1[ispp, iloc, iyr, ] * Dmort1[ispp, iloc, iyr] +
          Frate2[ispp, iloc, iyr] * sel.L2[ispp, iloc, iyr, ] + Frate2[ispp, iloc, iyr] * sel.D2[ispp, iloc, iyr, ] * Dmort2[ispp, iloc, iyr] +
          M.age[ispp, ]
        for (iage in 1:(nages - 1)) {
          N[ispp, iloc, iyr + 1, iage + 1] <- N[ispp, iloc, iyr, iage] * exp(-Zage[iage])
          N[ispp, iloc, iyr + 1, 1] <- recruits * Ndist.recruits.area[ispp, iloc]
        }
      } # area loop
    } # end if
  } # ispp loop
} # iyr loop

# Some summary stats
N.tot <- SSB.tot <- recruits <- mu.age <- mu.len.mm <- mu.kg <- L.mu.kg1 <- L.mu.kg2 <- matrix(0, nrow = nspp, ncol = nyr)
L.knum.tot1 <- D.knum.tot1 <- L.mt.tot1 <- D.mt.tot1 <- matrix(0, nrow = nspp, ncol = nyr)
L.knum.tot2 <- D.knum.tot2 <- L.mt.tot2 <- D.mt.tot2 <- matrix(0, nrow = nspp, ncol = nyr)
kills.knum.tot1 <- kills.knum.tot2 <- matrix(0, nrow = nspp, ncol = nyr)

for (ispp in 1:nspp) {
  for (iyr in 1:nyr) {
    for (iloc in 1:narea) {
      L.knum.tot1[ispp, iyr] <- L.knum.tot1[ispp, iyr] + sum(L.num1[ispp, iloc, iyr, 1:nages]) / 1000.
      D.knum.tot1[ispp, iyr] <- D.knum.tot1[ispp, iyr] + sum(D.num1[ispp, iloc, iyr, 1:nages]) / 1000.
      L.mt.tot1[ispp, iyr] <- L.mt.tot1[ispp, iyr] + sum(L.mt1[ispp, iloc, iyr, 1:nages])
      D.mt.tot1[ispp, iyr] <- D.mt.tot1[ispp, iyr] + sum(D.mt1[ispp, iloc, iyr, 1:nages])
      L.knum.tot2[ispp, iyr] <- L.knum.tot2[ispp, iyr] + sum(L.num2[ispp, iloc, iyr, 1:nages]) / 1000.
      D.knum.tot2[ispp, iyr] <- D.knum.tot2[ispp, iyr] + sum(D.num2[ispp, iloc, iyr, 1:nages]) / 1000.
      L.mt.tot2[ispp, iyr] <- L.mt.tot2[ispp, iyr] + sum(L.mt2[ispp, iloc, iyr, 1:nages])
      D.mt.tot2[ispp, iyr] <- D.mt.tot2[ispp, iyr] + sum(D.mt2[ispp, iloc, iyr, 1:nages])
      N.tot[ispp, iyr] <- N.tot[ispp, iyr] + sum(N[ispp, iloc, iyr, 1:nages])
    }
    SSB.tot[ispp, iyr] <- sum(SSB[ispp, 1:narea, iyr])
    recruits[ispp, iyr] <- sum(N[ispp, 1:narea, iyr, 1])
    mu.age[ispp, iyr] <- sum(ages * apply(N[ispp, , iyr, 1:nages], MARGIN = 2, FUN = sum)) / N.tot[ispp, iyr]
    mu.len.mm[ispp, iyr] <- vonBert(mu.age[ispp, iyr], Linf[ispp], K[ispp], a0[ispp])
    mu.kg[ispp, iyr] <- a.lw[ispp] * mu.len.mm[ispp, iyr]^b.lw[ispp]
    L.mu.kg1[ispp, iyr] <- L.mt.tot1[ispp, iyr] / L.knum.tot1[ispp, iyr]
    L.mu.kg2[ispp, iyr] <- L.mt.tot2[ispp, iyr] / L.knum.tot2[ispp, iyr]
  }
}
kills.knum.tot1 <- L.knum.tot1 + D.knum.tot1
kills.knum.tot2 <- L.knum.tot2 + D.knum.tot2

# save rdata
library(readr)
results <- list()
results$N.tot <- N.tot
results$SSB.tot <- SSB.tot
results$mu.age <- mu.age
results$L1.knum <- L.knum.tot1
results$L2.knum <- L.knum.tot2
results$D1.knum <- D.knum.tot1
results$D2.knum <- D.knum.tot2
results$L1.mu.kg <- L.mu.kg1
results$L2.mu.kg <- L.mu.kg2
  
write_rds(results, file = paste0("results.rds"))

#####################################################################################
# Some Plots
library(colorspace)
cols <- sequential_hcl(nspp, "Viridis")

#1=RS, 2=BSB, 3=Gag, 4=RG, 5=RP, 6=VS
spp.names <- c('Red snapper','Black sea bass', 'Gag', 'Red grouper', 'Red porgy', 'Vermilion snapper')

legend.txt <- rep("spp", length = nspp)
for (ispp in 1:nspp) {
  legend.txt[ispp] <- spp.names[ispp]
}
###################################################################################################
#windows(height = 10, width = 8, record = T)
#tiff(filename="Fig-selex.tiff", width=5.5, height=4, units="in", compression="none", res=600)
pdf('Fig-selex.pdf',height = 10, width = 8)
mat <- matrix(1:8, ncol = 2)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
matplot(1:nages, t(sel.catch.mean1), type = "l", lwd = 1.5, xlab = "", ylab = "Mean selex catch", main = "Fleet 1", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
legend("bottomright", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 1.5, cex = 0.8, bty = "n")
matplot(1:nages, t(retention.mean1), type = "l", lwd = 1.5, xlab = "", ylab = "Mean retention", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(sel.L.mean1), type = "l", lwd = 1.5, xlab = "", ylab = "Mean selex landings", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(sel.D.mean1), type = "l", lwd = 1.5, xlab = "Age", ylab = "Mean selex discards", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(sel.catch.mean2), type = "l", lwd = 1.5, xlab = "", ylab = "", main = "Fleet 2", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(retention.mean2), type = "l", lwd = 1.5, xlab = "", ylab = "", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(sel.L.mean2), type = "l", lwd = 1.5, xlab = "", ylab = "", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
matplot(1:nages, t(sel.D.mean2), type = "l", lwd = 1.5, xlab = "Age", ylab = "", ylim = c(0, 1), col = 1:nspp, xlim = c(1, 20))
dev.off()
#windows(height = 8, width = 8, record = T)
# tiff(filename="Fig-LD.tiff", width=5.5, height=4, units="in", compression="none", res=600)
###################################################################################################
pdf('Fig-LD.pdf',height = 8, width = 8)
mat <- matrix(1:6, ncol = 2)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
matplot(1:nyr, t(L.knum.tot1), type = "l", lwd = 2, xlab = "", ylab = "Landings (1000s)", main = "Fleet1", ylim = c(0, max(L.knum.tot1, 20)), col = 1:nspp)
matplot(1:nyr, t(D.knum.tot1), type = "l", lwd = 2, xlab = "Year", ylab = "Dead discards (1000s)", ylim = c(0, max(D.knum.tot1, 10)), col = 1:nspp)
matplot(1:nyr, t(kills.knum.tot1), type = "l", lwd = 2, xlab = "Year", ylab = "Total kills (1000s)", ylim = c(0, max(kills.knum.tot1, 10)), col = 1:nspp)
matplot(1:nyr, t(L.knum.tot2), type = "l", lwd = 2, xlab = "", ylab = "", main = "Fleet2", ylim = c(0, max(L.knum.tot2, 20)), col = 1:nspp)
legend("topright", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 2, cex = 0.8, bty = "n")
matplot(1:nyr, t(D.knum.tot2), type = "l", lwd = 2, xlab = "Year", ylab = "", ylim = c(0, max(D.knum.tot2, 10)), col = 1:nspp)
matplot(1:nyr, t(kills.knum.tot2), type = "l", lwd = 2, xlab = "Year", ylab = "Total kills (1000s)", ylim = c(0, max(kills.knum.tot2, 10)), col = 1:nspp)
dev.off()
###################################################################################################
#windows(height = 8, width = 6, record = T)
# tiff(filename="Fig-AbunSSBr.tiff", width=5.5, height=4, units="in", compression="none", res=600)
pdf('Fig-AbunSSBr.pdf',height = 10, width = 8)
mat <- matrix(1:3, ncol = 1)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(mgp=c(4,1,0))
par(las = 1, mar = c(4.1, 7.25, 1.0, 0.5), cex = 1)
matplot(1:nyr, t(N.tot / 1000), type = "l", lty = 1:nspp, lwd = 2, xlab = "", ylab = "Abundance (1000s)", ylim = c(0, max(N.tot / 1000, 1.2)), col = 1:nspp)
legend("right", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 2, cex = 0.8, bty = "n")
matplot(1:nyr, t(SSB.tot), type = "l", lwd = 2, xlab = "", ylab = "SSB (mt)", ylim = c(0, max(SSB.tot, 1.2)), col = 1:nspp)
matplot(1:nyr, t(recruits / 1000), type = "l", lwd = 2, xlab = "Year", ylab = "Recruits (1000s)", ylim = c(0, max(recruits / 1000, 1.2)), col = 1:nspp)
dev.off()
###################################################################################################
#windows(height = 8, width = 6, record = T)
pdf('Fig-meanAgeWeight.pdf',height = 8, width = 6)
mat <- matrix(1:2, ncol = 1)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
matplot(1:nyr, t(mu.age), type = "l", lty = 1:nspp, lwd = 2, xlab = "", ylab = "Popn average age", ylim = c(0, max(mu.age)), col = 1:nspp)
legend("bottomleft", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 2, cex = 0.8, bty = "n")
matplot(1:nyr, t(mu.kg * 2.2046), type = "l", lwd = 2, xlab = "", ylab = "Popn average wgt (lb)", ylim = c(0, max(mu.kg * 2.2046)), col = 1:nspp)
#legend("bottomleft", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 2)
dev.off()
###################################################################################################
#windows(height = 8, width = 6, record = T)
pdf('Fig-LandingmeanWeight.pdf',height = 8, width = 6)
mat <- matrix(1:2, ncol = 1)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
matplot(1:nyr, t(L.mu.kg1), type = "l", lty = 1:nspp, lwd = 2, xlab = "", ylab = "Fleet 1 landings mean weight (kg)", ylim = c(0, max(L.mu.kg1)), col = 1:nspp)
legend("left", legend = legend.txt, lty = 1:nspp, col = 1:nspp, lwd = 2, cex = 0.8, bty = "n")
matplot(1:nyr, t(L.mu.kg2), type = "l", lwd = 2, xlab = "", ylab = "Fleet 2 landings mean weight (kg)", ylim = c(0, max(L.mu.kg2)), col = 1:nspp)
dev.off()
###################################################################################################
# CPUE by spp and by area
N.spp.byarea <- cpue1.byarea <- cpue2.byarea <- array(data = NA, dim = c(nspp, narea, nyr))
for (ispp in 1:nspp) {
  for (iyr in 1:nyr) {
    for (iloc in 1:narea) {
      N.spp.byarea[ispp, iloc, iyr] <- sum(N[ispp, iloc, iyr, 1:nages])
      cpue1.byarea[ispp, iloc, iyr] <- cpue1[ispp, iloc, iyr]
      cpue2.byarea[ispp, iloc, iyr] <- cpue2[ispp, iloc, iyr]
    }
  }
}
pdf('Fig-abunByArea.pdf',height = 8, width = 6)
#windows(height = nspp * 2, width = 8, record = T)
mat <- matrix(1:nspp, ncol = 2)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
legend.txt2 <- rep("Area", length = narea)
for (iloc in 1:narea) {
  legend.txt2[iloc] <- paste("Area", iloc, sep = "")
}
for (ispp in 1:nspp) {
  matplot(1:nyr, t(N.spp.byarea[ispp, , ] / 1000),
    type = "l", lwd = 2, xlab = "", ylab = "Abundance (1000s)", ylim = c(0, max(N.spp.byarea[ispp, , ] / 1000, 1.2)),
    col = 1:narea, lty = 1:narea, main = paste0("Spp ", ispp)
  )
  legend("left", legend = legend.txt2, lty = 1:narea, col = 1:narea, lwd = 2)
}
dev.off()
###################################################################################################
#windows(height = nspp * 2, width = 8, record = T)
pdf('Fig-cpueByArea.pdf',height = 8, width = 6)
mat <- matrix(1:nspp, ncol = 2)
layout(mat = mat, widths = rep.int(1, ncol(mat)), heights = rep.int(1, nrow(mat)))
par(las = 1, mar = c(4.1, 4.25, 1.0, 0.5), cex = 1)
legend.txt2 <- rep("Area", length = narea)
for (iloc in 1:narea) {
  legend.txt2[iloc] <- paste("Area", iloc, sep = "")
}
for (ispp in 1:nspp) {
  matplot(1:nyr, t(cpue1.byarea[ispp, , ]),
    type = "l", lwd = 2, xlab = "", ylab = "Fleet1 cpue", ylim = c(0, max(cpue1.byarea[ispp, , ], 1.2)),
    col = 1:narea, lty = 1:narea, main = paste0("Spp ", ispp)
  )
  legend("left", legend = legend.txt2, lty = 1:narea, col = 1:narea, lwd = 2)
}
dev.off()


#############################################
# Performance metrics
#############################################
loc1 <- 100
loc2 <- 200

metric.labels <- c(
  "N", "SSB", "mu.age", "L1.knum", "L2.knum",
  "D1.knum", "D2.knum", "L1.mu.kg", "L2.mu.kg"
)
spp.labels <- NULL
for (i in 1:nspp) {
  spp.labels <- rbind(spp.labels, paste0("spp", i))
}
nmetrics <- length(metric.labels)
prevailing <- managed <- matrix(NA, nrow = nspp, ncol = nmetrics)

for (ispp in 1:nspp) {
  prevailing[ispp, ] <- c(
    N.tot[ispp, loc1], SSB.tot[ispp, loc1], mu.age[ispp, loc1], L.knum.tot1[ispp, loc1], L.knum.tot2[ispp, loc1],
    D.knum.tot1[ispp, loc1], D.knum.tot2[ispp, loc1], L.mu.kg1[ispp, loc1], L.mu.kg2[ispp, loc1]
  )
  managed[ispp, ] <- c(
    N.tot[ispp, loc2], SSB.tot[ispp, loc2], mu.age[ispp, loc2], L.knum.tot1[ispp, loc2], L.knum.tot2[ispp, loc2],
    D.knum.tot1[ispp, loc2], D.knum.tot2[ispp, loc2], L.mu.kg1[ispp, loc2], L.mu.kg2[ispp, loc2]
  )
}
colnames(prevailing) <- colnames(managed) <- metric.labels
rownames(prevailing) <- rownames(managed) <- spp.labels
change <- round(100 * (managed - prevailing) / prevailing, digits = 1)

library(colorspace)
ncols <- 20
cols <- sequential_hcl(ncols, "Viridis")

yrs.plot <- 85:125
#windows(height = 7, width = 6, record = T)
tiff(filename="Fig-simpopn.tiff", width=6, height=7, units="in", compression="none", res=600)
col.inc <- round(ncols / nspp)
col.choice <- seq(1, ncols, by = col.inc)
matdum <- matrix(1:3, ncol = 1)
layout(mat = matdum, widths = rep.int(1, ncol(matdum)), heights = rep.int(1, nrow(matdum)))
par(las = 1, mai = c(.5, .5, 0.1, 0), omi = c(0.1, 0.1, 0.1, 0.1), cex.lab = 1.1)
matplot(yrs.plot, t(log(N.tot[, yrs.plot])), col = cols[col.choice], lwd = 2, type = "l", lty = 1:nspp, ylim = c(min(log(N.tot)), max(log(N.tot))), ylab = "Abundance (1000 fish)", xlab = "")
legend("topleft", legend = c("A"), bty = "n")
legend("left", legend = legend.txt, lty = 1:nspp, col = cols[col.choice], lwd = 2)
matplot(yrs.plot, t(log(SSB.tot[, yrs.plot])), col = cols[col.choice], lwd = 2, type = "l", ylim = c(min(log(SSB.tot)), max(log(SSB.tot))), ylab = "Spawning biomass (mt)", xlab = "")
legend("topleft", legend = c("B"), bty = "n")
matplot(yrs.plot, t(mu.age[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(mu.age)), ylab = "Population mean age (y)", xlab = "Year")
legend("topleft", legend = c("C"), bty = "n")
dev.off()

#windows(height = 10, width = 8, record = T)
tiff(filename="Fig-simfishery.tiff", width=10, height=7, units="in", compression="none", res=600)
matdum <- matrix(1:6, ncol = 2, byrow = T)
layout(mat = matdum, widths = rep.int(1, ncol(matdum)), heights = rep.int(1, nrow(matdum)))
par(las = 1, mai = c(.6, .6, 0.2, 0), omi = c(0.5, 0.4, 0.1, 0.1), cex.lab = 1.1)
matplot(yrs.plot, t(L.knum.tot1[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", lty = 1:nspp, ylim = c(0, max(L.knum.tot1)), ylab = "Landings (1000 fish)", xlab = "", main = "Fleet 1")
legend("topleft", legend = c("A"), bty = "n")
legend("left", legend = legend.txt, lty = 1:nspp, col = cols[col.choice], lwd = 2)
matplot(yrs.plot, t(L.knum.tot2[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(L.knum.tot1)), ylab = "", xlab = "", main = "Fleet 2")
legend("topleft", legend = c("D"), bty = "n")
matplot(yrs.plot, t(D.knum.tot1[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(D.knum.tot1)), ylab = "Dead discards (1000 fish)", xlab = "")
legend("topleft", legend = c("B"), bty = "n")
matplot(yrs.plot, t(D.knum.tot2[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(D.knum.tot1 / 10)), ylab = "", xlab = "")
legend("topleft", legend = c("E"), bty = "n")
matplot(yrs.plot, t(L.mu.kg1[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(L.mu.kg2)), ylab = "Mean weight of landings (kg)", xlab = "Year")
legend("topleft", legend = c("C"), bty = "n")
matplot(yrs.plot, t(L.mu.kg2[, yrs.plot]), col = cols[col.choice], lwd = 2, type = "l", ylim = c(0, max(L.mu.kg2)), ylab = "", xlab = "Year")
legend("topleft", legend = c("F"), bty = "n")

dev.off()

#####################################################################################
#  Miscellaneous functions
#  Written: 18 Sept 2019 by KWS
#  Last updated: April 2022
#####################################################################################
geomean <- function(x) {
  ## compute geometric mean of a time series x
  nx <- length(x)
  y <- prod(x)^(1 / nx)
  return(y)
}

#####################################################################################
dble_logistic <- function(x, a1 = 100, b1 = 0, a2 = 100, b2 = 50, m1 = 1, m2 = 0.4) {
  ## INPUT PARAMETERS:
  ##    x = vector or scalar of indepenent variable
  ##    a1 = ascending slope parameter, default is 100 ("knife edge" for most applications)
  ##    b1 = ascending location parameter: x giving 50% probability, default is 0
  ##    a2 = descending slope parameter
  ##    b2 = descending location parameter
  ##    m1 = maximum asymptotic level
  ##    m2 = minimum asymptotic level
  ## OUTPUT PARAMETERS:
  ##    P = values of fcn at x
  m2 <- 1 - m2
  P <- (m1 / (1 + exp(-a1 * (x - b1)))) * (1 - m2 / (1 + exp(-a2 * (x - b2))))
  return(P)
}

#####################################################################################
logistic <- function(x, a = 100, b = 0) {
  ## INPUT PARAMETERS:
  ##    x = vector or scalar of indepenent variable
  ##    a = slope parameter, default is 100 ("knife edge" for most applications)
  ##    b = location parameter: x giving 50% probability, default is 0
  ## OUTPUT PARAMETERS:
  ##    P = values of fcn at x
  P <- 1 / (1 + exp(-a * (x - b)))
  return(P)
}

#####################################################################################
M.lorenzen <- function(length, a, b) {
  Mage <- exp(a + b * log(length))
  Mage
}

#####################################################################################
pow <- function(x, a, b) {
  ## INPUT PARAMETERS:
  ##    x = vector or scalar of independent variable
  ##    a = coefficient
  ##    b = exponent
  ## OUTPUT PARAMETERS:
  ##    y = values of fcn at x

  y <- a * x^b
  return(y)
}

#####################################################################################
# Beverton-Holt (B-H) Stock-Recruitment (S-R) Function
## INPUT PARAMETERS:
##    S = vector or scalar of indepenent variable (spawners)
##    h = steepness, default is 0.75
##    R0 = recruitment of unfished popn, default is 100
##    Phi.0 = spawners per recruit of unfished popn, default is 1
## OUTPUT PARAMETERS:
##    recruits = values of fcn at S

BH.fcn <- function(S, h = 0.75, R0 = 100, Phi.0 = 1) {
  recruits <- (0.8 * R0 * h * S) / (0.2 * R0 * Phi.0 * (1 - h) + S * (h - 0.2))
  return(recruits)
}

#####################################################################################
vonBert <- function(ages, Linf, K, a0) {
  len <- Linf * (1 - exp(-K * (ages - a0))) # von Bertalanffy growth
  return(len)
}
#####################################################################################
baranov <- function(F.age, Z.age, N.age, wgt.age = NULL) {
  ## INPUT PARAMETERS:
  # F.age = vector of fishing mortality rate at age
  # Z.age = vector of total mortality rate at age including dead discards
  # N.age = vector of abundance at age
  # wgt.age = optional vector of weight at age
  ## OUTPUT PARAMETERS:
  # A list with total landings in numbers and optionally in weight

  L.age.n <- L.age.w <- rep(NA, times = length(N.age))

  L.age.n <- F.age * N.age * (1.0 - exp(-Z.age)) / Z.age
  L.n <- sum(L.age.n)

  if (!is.null(wgt.age)) {
    L.age.w <- wgt.age * L.age.n
    L.w <- sum(L.age.w)
  } else {
    L.w <- NA
  }

  return(list(L.N = L.n, L.W = L.w))
} # end fcn baranov

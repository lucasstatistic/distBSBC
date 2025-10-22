#' Simulate Data from BSBC Models
#'
#' Generates random samples from a Bivariate Simplex or Beta distribution
#' with a specified copula structure.
#'
#' @param n The number of observations to simulate.
#' @param copula A character string specifying the copula function.
#' @param theta The copula parameter (lambda).
#' @param dist A character string specifying the marginal distribution, \code{"Simplex"} or \code{"Beta"}.
#' @param par1 A numeric vector \code{c(mu, sigma)} for the first marginal distribution.
#' @param par2 A numeric vector \code{c(mu, sigma)} for the second marginal distribution.
#' @return A data frame with two columns, \code{y1} and \code{y2}, containing the simulated data.
#' @importFrom copula rCopula fgmCopula claytonCopula frankCopula gumbelCopula normalCopula
#' @importFrom gamlss.dist qBE qSIMPLEX
#' @export
rBSBC <- function(n, copula = c("FGM","Clayton","Frank","Gumbel","Gaussian"),
                  theta = 0.5,
                  dist = c("Simplex","Beta"),
                  par1 = c(0.5, 0.3),
                  par2 = c(0.5, 0.3)) {
  
  copulas_validas <- c("FGM","Clayton","Frank","Gumbel","Gaussian")
  copula <- match.arg(copula)
  dist <- match.arg(dist)
  
  # --- Theta range checks ---
  is_valid <- TRUE; msg <- ""
  if (copula == "FGM" && (theta < -1 || theta > 1)) {
    is_valid <- FALSE
    msg <- paste0("For FGM, theta must be in [-1, 1]. Value provided: ", theta)
  } else if (copula == "Clayton" && theta <= 0) {
    is_valid <- FALSE
    msg <- paste0("For Clayton, theta must be > 0. Value provided: ", theta)
  } else if (copula == "Frank" && theta == 0) {
    is_valid <- FALSE
    msg <- paste0("For Frank, theta \u2260 0. Value provided: ", theta)
  } else if (copula == "Gumbel" && theta < 1) {
    is_valid <- FALSE
    msg <- paste0("For Gumbel, theta must be \u2265 1. Value provided: ", theta)
  } else if (copula == "Gaussian" && (theta <= -1 || theta >= 1)) {
    is_valid <- FALSE
    msg <- paste0("For Gaussian, theta must be in (-1, 1). Value provided: ", theta)
  }
  
  if (!is_valid) {
    warning("Invalid theta value: ", msg, ". Returning NULL.")
    return(NULL)
  }
  
  # --- Package check ---
  if (!requireNamespace("copula", quietly = TRUE)) {
    stop("Package 'copula' is required for simulation.")
  }
  if (!requireNamespace("gamlss.dist", quietly = TRUE)) {
    stop("Package 'gamlss.dist' is required for Simplex/Beta quantiles.")
  }
  
  # --- Define Copula Object ---
  cop_obj <- switch(copula,
                    "FGM"     = copula::fgmCopula(theta, dim = 2),
                    "Clayton" = copula::claytonCopula(theta, dim = 2),
                    "Frank"   = copula::frankCopula(theta, dim = 2),
                    "Gumbel"  = copula::gumbelCopula(theta, dim = 2),
                    "Gaussian"= copula::normalCopula(theta, dim = 2)
  )
  
  # --- Generate Uniform Samples from Copula ---
  U <- copula::rCopula(n, copula = cop_obj)
  
  # --- Transform by Marginal Quantile Functions ---
  if (dist == "Beta") {
    # qBE assumes to be available from gamlss.dist
    Y1 <- gamlss.dist::qBE(U[,1], mu = par1[1], sigma = par1[2])
    Y2 <- gamlss.dist::qBE(U[,2], mu = par2[1], sigma = par2[2])
  } else if (dist == "Simplex") {
    # qSIMPLEX assumes to be available from gamlss.dist
    Y1 <- gamlss.dist::qSIMPLEX(U[,1], mu = par1[1], sigma = par1[2])
    Y2 <- gamlss.dist::qSIMPLEX(U[,2], mu = par2[1], sigma = par2[2])
  }
  
  return(data.frame(y1 = Y1, y2 = Y2))
}
#-------------------------------------
#------------------------------------------------------------------
# Simplex
sim1 <- rBSBC(100, copula = "FGM", theta = 0.5,  dist = "Simplex",
              par1 = c(0.5, 0.3), par2 = c(0.5, 0.3))

y <- data.frame(sim1[,1],sim1[,2])
est1 <- estimBSB(y, dist = "Simplex", copula = "FGM") 
summary.BSBC(est1)

#-----------------
# Beta
sim2 <- rBSBC(100, copula = "Gumbel", theta = 0.5,  dist = "Beta",
              par1 = c(0.5, 0.3), par2 = c(0.5, 0.3))

y <- data.frame(sim2[,1],sim2[,2])
est2 <- estimBSB(y, dist = "Beta", copula = "FGM") 
summary.BSBC(est2)
#----------------------------------------------------------------
#----------------------------------------------------------------
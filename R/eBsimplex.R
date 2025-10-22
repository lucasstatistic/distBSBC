#' Bivariate Simplex Joint Expectation (FGM Copula)
#'
#' Calculates the joint expectation E[X*Y] for the Bivariate Simplex
#' distribution with the FGM copula, using either Bessel function integration
#' or Struve function approximations.
#'
#' @param theta A numeric vector of parameters: \code{c(mu_x, mu_y, sigma_x, sigma_y, lambda)}.
#'   Note: This function is specific to the FGM copula structure where \code{lambda} is in [-1, 1].
#' @param method The calculation method: \code{"bessel"} (numerical integration of Bessel K)
#'   or \code{"struve"} (using Struve H function, assuming FGM is used).
#' @param tol_struve Tolerance for the Struve series approximation (if \code{RandomFieldsUtils} is not available).
#' @param maxk Maximum iterations for the Struve series.
#' @param int_rel_tol Relative tolerance for numerical integration (if \code{method="bessel"}).
#' @param int_abs_tol Absolute tolerance for numerical integration (if \code{method="bessel"}).
#' @param int_subdivisions Maximum subdivisions for numerical integration (if \code{method="bessel"}).
#' @return The joint expectation E[X*Y].
#' @importFrom stats integrate
#' @importFrom base besselK
#' @export
eBsimplex <- function(theta,
                      method = c("struve","bessel"),
                      tol_struve = 1e-12,
                      maxk = 2000,
                      int_rel_tol = 1e-8,
                      int_abs_tol = 0,
                      int_subdivisions = 500) {
  
  method <- match.arg(method)
  
  mu_x <- theta[1]; mu_y <- theta[2]
  sigma_x <- theta[3]; sigma_y <- theta[4]
  lambda <- theta[5]
  
  # --- Parameter checks ---
  if (!(0 <= mu_x && mu_x <= 1)) stop("mu_x out of range [0,1]")
  if (!(0 <= mu_y && mu_y <= 1)) stop("mu_y out of range [0,1]")
  if (!(sigma_x > 0)) stop("sigma_x must be > 0")
  if (!(sigma_y > 0)) stop("sigma_y must be > 0")
  if (!(-1 <= lambda && lambda <= 1)) stop("lambda out of range [-1,1]")
  
  # --- Pre-calculations ---
  # ... (ex, ey, cx, cy, ax, ay as in your original code) ...
  ex <- 1/mu_x - 1
  ey <- 1/mu_y - 1
  
  cx <- 1 / (sigma_x * sqrt(2*pi))
  cy <- 1 / (sigma_y * sqrt(2*pi))
  
  ax <- (ex + 1)^2 / (sigma_x^2 * ex)
  ay <- (ey + 1)^2 / (sigma_y^2 * ey)
  
  K <- function(x, v) base::besselK(x, v)
  
  # --- Bessel Method ---
  if (method == "bessel") {
    # ... (Bessel integration logic from your original code) ...
    # Assumes safe_integrate is defined locally or available (using stats::integrate)
    safe_integrate <- function(f) {
      val <- tryCatch(
        integrate(f, lower = 1, upper = Inf,
                  rel.tol = int_rel_tol, abs.tol = int_abs_tol,
                  subdivisions = int_subdivisions)$value,
        error = function(e) NA_real_
      )
      return(val)
    }
    
    J0x <- safe_integrate(function(x) K(ax * (x^2 + 1) / x, -1))
    J1x <- safe_integrate(function(x) (1/x) * K(ax * (x^2 + 1) / x, 0))
    J0y <- safe_integrate(function(y) K(ay * (y^2 + 1) / y, -1))
    J1y <- safe_integrate(function(y) (1/y) * K(ay * (y^2 + 1) / y, 0))
    
    if (any(is.na(c(J0x, J1x, J0y, J1y)))) {
      warning("Bessel integrals failed; result returned as NA")
      return(NA_real_)
    }
    
    E <- mu_x*mu_y + lambda * (2*cx^2*exp(2*ax)*(1/ex * J1x + J0x) - mu_x) *
      (2*cy^2*exp(2*ay)*(1/ey * J1y + J0y) - mu_y)
    return(E)
  }
  
  # --- Struve Method (Approximation) ---
  if (method == "struve") {
    # The modified_struve helper function must be defined within the package scope.
    # ... (Struve approximation logic from your original code, including RandomFieldsUtils check) ...
    
    # Helper: modified_struve via series (for internal use if RFUtils not available)
    modified_struve <- function(z, nu, tol = 1e-12, max.iter = 2000) {
      if (length(z) > 1) {
        return(sapply(z, modified_struve, nu = nu, tol = tol, max.iter = max.iter))
      }
      if (z == 0) return(0)
      
      k <- 0L
      term <- ((-1)^0 * (z/2)^(2*0 + nu + 1)) / (gamma(1.5) * gamma(nu + 1.5))
      s <- term
      while (abs(term) > tol && k < max.iter) {
        k <- k + 1L
        term <- ((-1)^k * (z/2)^(2*k + nu + 1)) / (gamma(k + 1.5) * gamma(k + nu + 1.5))
        s <- s + term
      }
      return(s)
    }
    
    
    if (requireNamespace("RandomFieldsUtils", quietly = TRUE)) {
      L <- function(x, v) RandomFieldsUtils::struveH(x, v)
    } else {
      L <- function(x, v) modified_struve(x, v, tol = tol_struve, max.iter = maxk)
    }
    
    # Calculate Struve and Bessel values at 2*ax and 2*ay
    K0_2ax <- K(2*ax, 0); K1_2ax <- K(2*ax, 1)
    K0_2ay <- K(2*ay, 0); K1_2ay <- K(2*ay, 1)
    Lm1_2ax <- L(2*ax, -1); L0_2ax <- L(2*ax, 0)
    Lm1_2ay <- L(2*ay, -1); L0_2ay <- L(2*ay, 0)
    
    # Revised E expression
    Ax <- (K0_2ax * Lm1_2ax + K1_2ax * L0_2ax)
    Ay <- (K0_2ay * Lm1_2ay + K1_2ay * L0_2ay)
    
    E <- mu_x*mu_y + lambda * ((cx^2 * pi * Ax) - mu_x) * ((cy^2 * pi * Ay) - mu_y)
    
    # Numerical safeguard
    E <- min(max(E, 0), 1)
    
    return(E)
  }
}
#---------------------------------------------------------------
# Simplex
sim1 <- rBSBC(100, copula = "FGM", theta = 0.5,  dist = "Simplex",
              par1 = c(0.5, 0.3), par2 = c(0.5, 0.3))

y <- data.frame(sim1[,1],sim1[,2])
est1 <- estimBSB(y, dist = "Simplex", copula = "FGM") 

theta <- c(est1$parameters[1],est1$parameters[2],est1$parameters[3],
           est1$parameters[4], est1$parameters[5])

eBsimplex(theta, method = "struve")
eBsimplex(theta, method = "bessel")  

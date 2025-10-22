#' Bivariate Simplex/Beta Distribution Copula (BSBC) Negative Log-Likelihood
#'
#' Calculates the negative log-likelihood of the Bivariate Simplex or Beta
#' distribution with a specified copula structure. This function is typically
#' used as the objective function for maximum likelihood estimation (MLE).
#'
#' @param par A numeric vector of parameters for the model:
#'   \code{par[1]} and \code{par[2]} are the link-transformed means (mu1, mu2)
#'   \code{par[3]} and \code{par[4]} are the log-transformed dispersion (sigma1, sigma2)
#'   \code{par[5]} is the copula parameter (lambda/theta).
#' @param y A two-column matrix or data frame of response variables, with values in (0, 1).
#' @param dist A character string specifying the marginal distribution, either \code{"Simplex"} or \code{"Beta"}.
#' @param copula A character string specifying the copula function to use, one of
#'   \code{"FGM"}, \code{"Clayton"}, \code{"Frank"}, \code{"Gaussian"}, or \code{"Gumbel"}.
#' @return The negative log-likelihood value (a scalar). Returns \code{NA} or \code{1e6} on error or invalid parameter space.
#' @references Based on models combining Simplex or Beta marginals with copulas.
#' @importFrom stats plogis tanh qnorm
#' @export
densitBSB <- function(par, y, dist = c("Simplex", "Beta"),
                      copula = c("FGM","Clayton","Frank","Gaussian", "Gumbel")) {
  
  # Validação de dist (in English: Distribution validation)
  dist <- match.arg(dist)
  # Validação de copula (in English: Copula validation)
  copula <- match.arg(copula)
  
  # Function bodies for dSIMPLEX, pSIMPLEX, dBE, pBE are assumed to be available
  # (e.g., loaded from gamlss.dist or provided internally)
  
  suppressWarnings({
    mu1    <- plogis(par[1])
    mu2    <- plogis(par[2])
    
    sigma1 <- exp(par[3])
    sigma2 <- exp(par[4])
    
    # Check for invalid means (must be in (0, 1))
    if (any(is.na(mu1) | is.na(mu2) | mu1 <= 0 | mu1 >= 1 | mu2 <= 0 | mu2 >= 1)) {
      return(1e6)
    }
    
    if (copula %in% c("FGM","Gaussian")) {
      lambda <- tanh(par[5])    # restricts to (-1,1)
    } else {
      lambda <- par[5]
    }
    
    y1 <- y[,1]
    y2 <- y[,2]
    
    # --- Marginal Densities and CDFs ---
    if(dist == "Simplex") {
      # Assumes dSIMPLEX and pSIMPLEX are available (e.g., from gamlss.dist)
      d1 <- dSIMPLEX(y1, mu1, sigma1, log = TRUE)
      d2 <- dSIMPLEX(y2, mu2, sigma2, log = TRUE)
      u  <- pSIMPLEX(y1, mu1, sigma1)
      v  <- pSIMPLEX(y2, mu2, sigma2)
      
    } else if(dist == "Beta") {
      # Assumes dBE and pBE are available (e.g., from gamlss.dist)
      d1 <- dBE(y1, mu1, sigma1, log = TRUE)
      d2 <- dBE(y2, mu2, sigma2, log = TRUE)
      u  <- pBE(y1, mu1, sigma1)
      v  <- pBE(y2, mu2, sigma2)
    }
    
    # Clamp CDFs to avoid numerical issues at boundaries
    u <- pmin(pmax(u, 1e-6), 1 - 1e-6)
    v <- pmin(pmax(v, 1e-6), 1 - 1e-6)
    
    # --- Copula Density (Log-scale) ---
    if (copula == "FGM") {
      dens_cop <- log1p(lambda * (1 - 2*u) * (1 - 2*v))
      
    } else if (copula == "Clayton") {
      dens_cop <- log((1+lambda) * u^(-1-lambda) * v^(-1-lambda) *
                        (u^(-lambda) + v^(-lambda) - 1)^(-2 - 1/lambda))
      
    } else if (copula == "Frank") {
      th <- lambda
      # Note: The original code's expression for Frank's derivative is complex.
      # Using the standard expression: c(u,v;theta) = -th*exp(-th*(u+v))*(1-exp(-th))/((1-exp(-th*u)-exp(-th*v)+exp(-th*(u+v)))^2)
      a <- th*exp(-th*(u + v))*(-1+exp(-th))
      b <- (1 - exp(-th*u) - exp(-th*v) + exp(-th*(u+v)))^2
      dens_cop <- log(a/b)
      
    } else if (copula == "Gaussian") {
      z1 <- qnorm(u)
      z2 <- qnorm(v)
      rho <- lambda
      # Log-density of Gaussian Copula
      dens_cop <- ((-0.5*log(1-rho^2) -
                      (rho^2*(z1^2+z2^2) - 2*rho*z1*z2) / (2*(1-rho^2))))
      
    } else if (copula == "Gumbel") {
      th <- lambda
      lu <- -log(u)
      lv <- -log(v)
      A  <- (lu^th + lv^th)^(1/th)
      
      logC <- -A
      log_term1 <- (th - 1)*(log(lu) + log(lv))
      log_term2 <- (2/th - 2)*log(lu^th + lv^th)
      log_term3 <- -log(u) - log(v)
      log_term4 <- log1p((th - 1)*lu^th*lv^th/(lu^th + lv^th)) # log(1 + (term))
      
      dens_cop <- logC + log_term1 + log_term2 + log_term3 + log_term4
    }
    
    # Log-likelihood = log(f1) + log(f2) + log(c(u,v))
    ll <- d1 + d2 + dens_cop
    # Negative sum of log-likelihood (for minimization)
    return(-sum(ll))
  })
}
#--------------------------------------------------------------------
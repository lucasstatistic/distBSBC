# Helper: Clamps values between (0,1)
clamp01 <- function(x) pmin(pmax(x, 1e-12), 1 - 1e-12)

# --- Helper function for joint density (rescaled for plotting) ---
# Note: This function computes the joint density f(y1, y2) = f1(y1) * f2(y2) * c(u, v)
# It is rescaled (log(f) - max(log(f))) for numerical stability and visualization.
fxy <- function(y1, y2, param,
                dist = c("Simplex","Beta"),
                copula_type = c("FGM","Clayton","Frank","Gumbel","Gaussian")) {
  
  dist <- match.arg(dist)
  copula_type <- match.arg(copula_type)
  
  mu1 <- param[1]; mu2 <- param[2]
  sigma1 <- param[3]; sigma2 <- param[4]
  lambda <- param[5]
  
  if (length(y1) != length(y2)) stop("y1 and y2 must have the same length (use expand.grid).")
  
  # --- Marginal CDFs and Densities ---
  # Requires gamlss.dist::pSIMPLEX, dSIMPLEX, pBE, dBE to be available
  if (dist == "Simplex") {
    u <- gamlss.dist::pSIMPLEX(y1, mu1, sigma1)
    v <- gamlss.dist::pSIMPLEX(y2, mu2, sigma2)
    f1 <- gamlss.dist::dSIMPLEX(y1, mu1, sigma1)
    f2 <- gamlss.dist::dSIMPLEX(y2, mu2, sigma2)
  } else { # Beta
    u <- gamlss.dist::pBE(y1, mu1, sigma1)
    v <- gamlss.dist::pBE(y2, mu2, sigma2)
    f1 <- gamlss.dist::dBE(y1, mu1, sigma1)
    f2 <- gamlss.dist::dBE(y2, mu2, sigma2)
  }
  
  # --- Numerical protection ---
  u <- clamp01(u)
  v <- clamp01(v)
  logf1 <- log(pmax(f1, 1e-300))
  logf2 <- log(pmax(f2, 1e-300))
  
  # --- Copula Density (Log-scale) ---
  n <- length(u)
  dens_cop_log <- rep(NA_real_, n)
  eps <- 1e-12
  
  if (copula_type == "FGM") {
    # Lambda for Gaussian/FGM is restricted to (-1, 1) in estimBSB, but param[5] is raw.
    # We must ensure lambda is within valid bounds for plotting, here we rely on param[5] being the estimated value.
    if (copula_type == "Gaussian" || copula_type == "FGM") {
      lambda <- pmin(pmax(lambda, -1 + eps), 1 - eps)
    }
    
    dens_cop_log <- log1p(lambda * (1 - 2*u) * (1 - 2*v))
    
  } else if (copula_type == "Clayton") {
    val <- u^(-lambda) + v^(-lambda) - 1
    val <- pmax(val, eps)
    dens_cop_log <- log1p(lambda) + (-1 - lambda)*log(u) + (-1 - lambda)*log(v) +
      (-2 - 1/lambda) * log(val)
    
  } else if (copula_type == "Frank") {
    th <- lambda
    if (abs(th) < 1e-10) {
      dens_cop_log <- rep(0, n)
    } else {
      num <- th * exp(-th*(u + v)) * (1 - exp(-th))
      den <- (1 - exp(-th*u) - exp(-th*v) + exp(-th*(u+v)))^2
      den <- pmax(den, eps)
      dens_cop_log <- log(pmax(abs(num), eps)) - log(den)
    }
  } else if (copula_type == "Gumbel") {
    th <- lambda
    lu <- pmax(-log(u), eps)
    lv <- pmax(-log(v), eps)
    A <- (lu^th + lv^th)^(1/th)
    logC <- -A
    log_term1 <- (th - 1) * (log(lu) + log(lv))
    log_term2 <- (2/th - 2) * log(lu^th + lv^th)
    log_term3 <- -log(u) - log(v)
    frac <- (th - 1) * lu^th * lv^th / pmax(lu^th + lv^th, eps)
    frac <- pmax(frac, -0.999999)
    log_term4 <- log1p(frac)
    dens_cop_log <- logC + log_term1 + log_term2 + log_term3 + log_term4
  } else if (copula_type == "Gaussian") {
    # Use the same logic as in densitBSB for consistency
    rho <- lambda
    z1 <- qnorm(u)
    z2 <- qnorm(v)
    dens_cop_log <- ((-0.5*log(1-rho^2) -
                        (rho^2*(z1^2+z2^2) - 2*rho*z1*z2) / (2*(1-rho^2))))
  }
  
  
  # --- Joint Density ---
  log_z <- logf1 + logf2 + dens_cop_log
  
  # Rescale for visualization (prevents overflow and underflow)
  maxlog <- max(log_z, na.rm = TRUE)
  z_scaled <- exp(log_z - maxlog)
  attr(z_scaled, "scale_factor") <- exp(maxlog)
  z_scaled[is.na(z_scaled) | is.infinite(z_scaled)] <- min(z_scaled[!is.na(z_scaled) & !is.infinite(z_scaled)], na.rm = TRUE)
  return(z_scaled)
}
#-------------------------
#' Plot BSBC Joint Density
#'
#' Generates a 3D surface or 2D contour plot of the BSBC joint density function.
#'
#' @param y1 A vector of y1 values (or data points range) used to define the grid.
#' @param y2 A vector of y2 values (or data points range) used to define the grid.
#' @param param A vector of 5 fitted parameters: \code{c(mu1, mu2, sigma1, sigma2, lambda)}.
#' @param dist A character string for the marginal distribution.
#' @param copula_type A character string for the copula function.
#' @param plot_type The type of plot: \code{"surface3d"} (using \code{persp}) or \code{"contour"} (using \code{filled.contour}).
#' @param title The main title for the plot.
#' @param n_grid The number of points for the grid (higher = smoother plot).
#' @return Plots the density to the active graphics device.
#' @importFrom graphics persp filled.contour axis contour title
#' @importFrom grDevices colorRampPalette adjustcolor
#' @export
plot_BSBC <- function(y1, y2, param,
                                dist = c("Simplex","Beta"),
                                copula_type = c("FGM","Clayton","Frank","Gumbel","Gaussian"),
                                plot_type = c("surface3d","contour"),
                                title = NULL,
                                n_grid = 500) {
  
  plot_type <- match.arg(plot_type)
  dist <- match.arg(dist)
  copula_type <- match.arg(copula_type)
  
  # --- Grid creation ---
  y1_seq <- seq(min(y1), max(y1), length.out = n_grid)
  y2_seq <- seq(min(y2), max(y2), length.out = n_grid)
  
  # --- Grid completo ---
  grid <- expand.grid(y1 = y1_seq, y2 = y2_seq)
  grid$z <- fxy(grid$y1, grid$y2, param, dist, copula_type) # CHAMA fxy AQUI
  
  # --- Limpeza de NA/Inf ---
  min_z <- min(grid$z[!is.na(grid$z) & !is.infinite(grid$z)], na.rm = TRUE)
  if (is.infinite(min_z) | length(min_z) == 0) min_z <- 0
  grid$z[is.na(grid$z) | is.infinite(grid$z)] <- min_z
  
  # --- Matriz zmat ---
  zmat <- matrix(grid$z, nrow = n_grid, ncol = n_grid, byrow = TRUE)
  
  # --- Paleta azul → amarelo ---
  col_fun <- grDevices::colorRampPalette(c("lightblue", "lemonchiffon"))
  cols <- col_fun(100)
  
  z_range <- range(zmat, na.rm = TRUE)
  map_to_col <- function(z) {
    idx <- round((z - z_range[1]) / diff(z_range) * (length(cols)-1)) + 1
    cols[pmin(pmax(idx,1), length(cols))]
  }
  
  if (plot_type == "surface3d") {
    # --- Superfície 3D ---
    graphics::persp(x = y1_seq, y = y2_seq, z = zmat,
                    theta = 50, phi = 20, expand = 0.6,
                    col = "lemonchiffon",
                    border = "lightblue",
                    ticktype = "detailed",
                    xlab = "y1", ylab = "y2", zlab = "dCopula",
                    main = ifelse(is.null(title), "3D Surface", title),
                    box = TRUE,
                    cex.main = 1,
                    cex.lab = 1,
                    cex.axis = 0.7)
  } else if (plot_type == "contour") {
    # --- Contorno 2D ---
    graphics::filled.contour(x = y1_seq, y = y2_seq, z = zmat,
                             color.palette = function(n) col_fun(n),
                             zlim = z_range,
                             plot.title = graphics::title(main = ifelse(is.null(title), "Contour Plot", title),
                                                          xlab = "y1", ylab = "y2"),
                             plot.axes = {
                               graphics::axis(1); graphics::axis(2)
                               graphics::contour(x = y1_seq, y = y2_seq, z = zmat, add = TRUE,
                                                 lwd = 1.2, col = "gray40")
                             },
                             key.title = graphics::title("dCopula"))
  }
}
#----------------------------------------------------------------
# Simplex
sim1 <- rBSBC(100, copula = "FGM", theta = 0.5,  dist = "Simplex",
              par1 = c(0.5, 0.3), par2 = c(0.5, 0.3))

y <- data.frame(sim1[,1],sim1[,2])
est1 <- estimBSB(y, dist = "Simplex", copula = "FGM") 
#summaryBSBC(est1)

y1 <- sim1[,1]
y2 <- sim2[,2]

param <- c(est1$parameters[1],est1$parameters[2],est1$parameters[3],
           est1$parameters[4], est1$parameters[5])

plot_BSBC(y1, y2, param, dist = "Simplex",
                    copula_type = "FGM",
                    plot_type = "surface3d",
                    title = NULL, n_grid = 100)

plot_BSBC(y1, y2, param, dist = "Simplex",
                    copula_type = "FGM",
                    plot_type = "contour",
                    title = NULL, n_grid = 100)
#-----------------
# Beta
sim2 <- rBSBC(100, copula = "FGM", theta = 0.5,  dist = "Beta",
              par1 = c(0.5, 0.3), par2 = c(0.5, 0.3))

y <- data.frame(sim2[,1],sim2[,2])
est2 <- estimBSB(y, dist = "Beta", copula = "FGM") 
#summaryBSBC(est2)

y1 <- sim2[,1]
y2 <- sim2[,2]

param <- c(est2$parameters[1],est2$parameters[2],est2$parameters[3],
           est2$parameters[4], est2$parameters[5])

plot_BSBC(y1, y2, param, dist = "Beta",
                    copula_type = "FGM",
                    plot_type = "surface3d",
                    title = NULL, n_grid = 100)

plot_BSBC(y1, y2, param, dist = "Beta",
                    copula_type = "FGM",
                    plot_type = "contour",
                    title = NULL, n_grid = 100)
#----------------------------------------------------------------
#--------------------------------------------------------------
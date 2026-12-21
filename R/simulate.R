dist_ellipse <- function(init_dist, direction, anis) {
  d1 <- init_dist * cos((direction - anis[1]) * (pi/180))
  d2 <- init_dist * sin((direction - anis[1]) * (pi/180))
  sqrt(d1^2 + (d2 / anis[2])^2)
}

# map angles (radian) to [-pi, pi)
wrap_angle <- function(angle) {
  atan2(sin(angle), cos(angle))
}

shift_center <- function(p1, p2, t, t_lim) {
  p1.coord <- sp::coordinates(p1)
  p2.coord <- sp::coordinates(p2)
  p.coord <- t(c(p1.coord) + outer(c(p2.coord - p1.coord), t - min(t_lim)) / (max(t_lim) - min(t_lim)))
  p <- sp::SpatialPoints(p.coord, proj4string = p1@proj4string)
  return(p)
}

gauss1d <- function(x, x0, bw) {
  exp(-(x - x0)^2 / bw)
}

gauss2d <- function(x, x0, bw, anis) {
  theta <- geosphere::bearing(x, x0)
  d <- sp::spDists(x, x0)
  dd <- dist_ellipse(d, theta, anis)
  exp(-dd^2 / (bw / anis[2]))
}

#' Spatiotemporal Random Surface Generator
#'
#' @param sgrid spatial grid
#' @param tgrid temporal grid
#' @param vgrid grid of values multiplied to the kernels
#' @param anis_angle anisotropy angle, the angle of the main axis direction
#' @param anis_ratio anisotropy ratio, the ratio of the minor range to the major range
#' @param sbw spatial bandwidth
#' @param tbw temporal bandwidth
#' @param n number of grid points to sample
#' @param seed random seed
#'
#' @return a function that takes spatial and temporal coordinates and returns values of the random surface
#'
#' @export
#'
st_rand_surface <- function(sgrid, tgrid, vgrid = c(-1, 1),
                            anis_angle = 1:180, anis_ratio = 1,
                            sbw, tbw, n = 101, seed) {

  if(!is(sgrid, "Spatial")) sgrid <- as(sgrid, "Spatial")
  if(!missing(seed)) set.seed(seed)

  sx <- sample(length(sgrid), n, replace = TRUE)
  tx <- sample(        tgrid, n, replace = TRUE)
  vx <- sample(        vgrid, n, replace = TRUE)
  ax <- sample(   anis_angle, n, replace = TRUE)
  rx <- sample(   anis_ratio, n, replace = TRUE)

  function(s, t) {
    if(!is(s, "Spatial")) s <- as(s, "Spatial")

    Map(\(si, ti, vi, ai, ri) {
      ss <- gauss2d(s, sgrid[si, ], bw = sbw, anis = c(ai, ri))
      tt <- exp(-(t - ti)^2 / tbw)
      vi * outer(c(ss), tt, FUN = "*")
    }, sx, tx, vx, ax, rx) |> Reduce(f = `+`)
  }
}

#' Spatiotemporal Risk Simulation
#'
#' @param s spatial coordinate
#' @param t index of time groups (a vector)
#' @param base_rate baseline rate
#' @param ps center of the spatial cluster(s)
#' @param pt center of the temporal trend
#' @param pst_start starting center of the spatiotemporal cluster
#' @param pst_end ending center of the spatiotemporal cluster
#' @param bw_s bandwidth of the spatial cluster(s)
#' @param bw_t bandwidth of the temporal trend
#' @param bw_st bandwidth of the spatiotemporal cluster
#' @param anis_s anisotropy parameters of the spatial cluster(s); see notes of [gstat::vgm()]
#' @param anis_st anisotropy parameters of the spatiotemporal cluster; see notes of [gstat::vgm()]
#' @param rr_s ratio of the highest and lowest disease rates for the spatial cluster(s)
#' @param rr_t ratio of the highest and lowest disease rates for the temporal trend
#' @param rr_st ratio of the highest and lowest disease rates for the spatiotemporal cluster
#' @param t_lim time limits
#' @param t_turn turning point in time
#' @param t_par time parameter
#' @param n_arm number of spiral arms
#' @param arm_bw bandwidth of spiral arms
#' @param arm_tight spiral tightness parameter
#' @param arm_eye size of the spiral center as a fraction of `bw_st`
#' @param arm_rot angular velocity of the spinning spiral (in degrees per unit time)
#' @param interact_mode mode of space-time interaction:
#'   0. none
#'   1. convergence–dissipation
#'   2. outward rippling
#'   3. expansion–contraction gaussian
#'   4. expansion–contraction spinning spiral
#' @param ... arguments to be passed to \code{st_risk()}
#'
#' @return a \eqn{s \times t} matrix of disease rates
#'
#' @name simulation
#' @export
#'
st_risk <- function(s, t, base_rate,
                    ps, pt, pst_start, pst_end,
                    bw_s, bw_t, bw_st,
                    anis_s = c(0, 1), anis_st = c(0, 1),
                    rr_s, rr_t, rr_st,
                    t_lim, t_turn, t_par,
                    n_arm, arm_bw, arm_tight, arm_eye, arm_rot,
                    interact_mode = 0) {

  if(!is(s, "Spatial")) s <- as(s, "Spatial")
  if(!is(ps, "Spatial")) ps <- as(ps, "Spatial")

  ps <- ps[rep_len(seq_along(ps), 2), ]
  bw_s <- rep_len(bw_s, 2)
  rr_s <- rep_len(rr_s, 2)
  if(!is.list(anis_s)) anis_s <- list(anis_s)
  anis_s <- rep_len(anis_s, 2)

  eff_s1 <- log(rr_s[1]) * gauss2d(s, ps[1, ], bw = bw_s[1], anis = anis_s[[1]])
  eff_s2 <- log(rr_s[2]) * gauss2d(s, ps[2, ], bw = bw_s[2], anis = anis_s[[2]])
  eff_s <- (eff_s1 + eff_s2) / 2
  eff_t <- log(rr_t) * gauss1d(t, pt, bw = bw_t)
  eff_main <- matrix(eff_s, length(s), length(t)) +
              matrix(eff_t, length(s), length(t), byrow = TRUE)

  if(interact_mode %in% 1:4) {
    center <- shift_center(pst_start, pst_end, t, t_lim)
    theta <- sapply(seq_along(center), \(i) geosphere::bearing(s, center[i]))
    d <- sp::spDists(s, center)
    dd <- dist_ellipse(d, theta, anis_st)
    eff_interact <- switch(interact_mode, {
      # 1
      exp(-(t(dd)^2 / (bw_st / anis_st[2]) + (t - t_turn)^2 / t_par))
    }, {
      # 2
      r <- t_par * pmax(0, t - t_turn)
      exp(-((t(dd) - r)^2 / (bw_st / anis_st[2])))
    }, {
      # 3
      h <- bw_st * exp(-(t - t_turn)^2 / t_par)
      exp(-t(dd)^2 / (h / anis_st[2]))
    }, {
      # 4
      n_arm <- as.integer(n_arm)
      spiral <- 0
      for (k in 0:(n_arm - 1)) {
        dtheta <- t(theta * (pi/180) - arm_tight * log(dd) - 2*pi*k / n_arm)
        spiral <- spiral + exp(-(wrap_angle(dtheta - arm_rot * (pi/180) * t) / arm_bw)^2)
      }
      eye <- exp(-dd^2 / (bw_st * arm_eye))
      spiral <- pmax(spiral, t(eye))
      h <- bw_st * exp(-(t - t_turn)^2 / t_par)
      spiral * exp(-t(dd)^2 / (h / anis_st[2]))
    })
    res <- eff_main + t(log(rr_st) * eff_interact)
  } else {
    res <- eff_main
  }

  rate <- exp(log(base_rate) + res)
  return(rate)
}

#' @rdname simulation
#' @export
#'
st_risk1 <- function(...) {
  st_risk(..., interact_mode = 1L)
}

#' @rdname simulation
#' @export
#'
st_risk2 <- function(...) {
  st_risk(..., interact_mode = 2L)
}

#' @rdname simulation
#' @export
#'
st_risk3 <- function(...) {
  st_risk(..., interact_mode = 3L)
}

#' @rdname simulation
#' @export
#'
st_risk4 <- function(..., n_arm = 3L, arm_bw = 0.5, arm_tight = 1.0, arm_eye = 0.01, arm_rot = 0) {
  st_risk(...,
          n_arm = n_arm,
          arm_bw = arm_bw,
          arm_tight = arm_tight,
          arm_eye = arm_eye,
          arm_rot = arm_rot,
          interact_mode = 4L)
}

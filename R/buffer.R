#' Create Circular Buffers
#'
#' @param data data for which buffers need to be added
#' @param ref background data used to generate buffers
#' @param buffvar <[`tidy-select`][tidyselect::language]> variables for which buffers are created
#' @param timevar <[`tidy-select`][tidyselect::language]> time variable
#' @param sdist,tdist buffer sizes for space (in meters) and time
#'
#' @return input data with buffered columns
#'
#' @export
#'
buffer <- function(data, ref, buffvar, timevar, sdist, tdist) {

  output <- data
  data <- check_sf(data)
  ref <- check_sf(ref)

  buffvar <- names(tidyselect::eval_select(rlang::enquo(buffvar), data = ref))
  timevar <- names(tidyselect::eval_select(rlang::enquo(timevar), data = ref))

  if(length(timevar) != 1) {
    rlang::abort(c("`timevar` must specify a single column.",
                   "x" = sprintf("%d columns selected.", length(timevar))))
  }

  g1 <- sf::st_geometry(data); g1x <- unique(g1)
  g2 <- sf::st_geometry(ref); g2x <- unique(g2)
  dmat <- sf::st_distance(g1x, g2x)
  t1 <- data[[timevar]]; t1x <- unique(t1)
  t2 <- ref[[timevar]]
  indx <- cbind(match(g1, g1x), match(t1, t1x))

  buffcol <- Map(\(ds, dt) {
    buff <- sapply(t1x, \(t) {
      ref1 <- ref[t2 >= t - dt & t2 <= t + dt, ]
      pos <- match(sf::st_geometry(ref1), g2x)
      apply(dmat, 1, \(d) {
        ref2 <- ref1[d[pos] < ds, buffvar, drop = FALSE]
        as.list(
          colMeans(sf::st_drop_geometry(ref2), na.rm = TRUE)
        )
      })
    })
    purrr::list_transpose(buff[indx])
  }, sdist, tdist) |>
    purrr::imap_dfc(~ setNames(as.data.frame(.x),
                               paste0(names(.x), "_buffer", .y)))

  output[names(buffcol)] <- buffcol
  return(output)
}

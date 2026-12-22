check_spatial <- function(x) {
  if(!is(x, "Spatial")) {
    as(x, "Spatial")
  } else x
}

check_sf <- function(x) {
  if(!is(x, "sf")) {
    sf::st_as_sf(x)
  } else x
}

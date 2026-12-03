#' Ground surface properties
#'
#' Describes the ground under a worker: its shortwave albedo, longwave
#' emissivity and the fraction of net radiation conducted into the ground.
#' These set the ground surface temperature and the radiation the globe
#' receives from below in [generate_twl()].
#'
#' `"asphalt"` has albedo 0.12, emissivity 0.95 and `g_fraction` 0.35.
#' `"bare_soil"` (dry, compacted, low-organic earth, crushed rock or gravel
#' fill, e.g. a landfill tipping platform or unsealed haul road) has albedo
#' 0.25, emissivity 0.92 and `g_fraction` 0.30.
#'
#' @param type Surface type, `"asphalt"` or `"bare_soil"`.
#' @param albedo,emissivity,g_fraction Override the type's value. `albedo` and
#'   `g_fraction` must be in `[0, 1)`, `emissivity` in `(0, 1]`.
#'
#' @return A list of class `meteoHazard_ground_surface` with numeric elements
#'   `albedo`, `emissivity` and `g_fraction`.
#' @export
#' @examples
#' ground_surface("bare_soil")
#' ground_surface("asphalt", albedo = 0.2)
ground_surface <- function(type = c("asphalt", "bare_soil"), albedo = NULL,
                           emissivity = NULL, g_fraction = NULL) {
  type <- rlang::arg_match(type)
  base <- switch(type,
    asphalt = list(albedo = 0.12, emissivity = 0.95, g_fraction = 0.35),
    bare_soil = list(albedo = 0.25, emissivity = 0.92, g_fraction = 0.30)
  )
  given <- purrr::compact(list(albedo = albedo, emissivity = emissivity, g_fraction = g_fraction))
  out <- utils::modifyList(base, given)

  .check_single_number(out$albedo, "albedo", 0, 1, lower_open = FALSE, upper_open = TRUE)
  .check_single_number(out$emissivity, "emissivity", 0, 1, lower_open = TRUE, upper_open = FALSE)
  .check_single_number(out$g_fraction, "g_fraction", 0, 1, lower_open = FALSE, upper_open = TRUE)

  structure(out, class = "meteoHazard_ground_surface")
}

# Abort unless `x` is one non-NA number within the interval.
.check_single_number <- function(x, name, lo, hi, lower_open, upper_open) {
  ok <- is.numeric(x) && length(x) == 1L && !is.na(x) &&
    (if (lower_open) x > lo else x >= lo) &&
    (if (upper_open) x < hi else x <= hi)
  if (!ok) {
    cli::cli_abort(
      "`{name}` must be a single number in {if (lower_open) '(' else '['}{lo}, {hi}{if (upper_open) ')' else ']'}.",
      class = "meteoHazard_input_error"
    )
  }
  invisible(x)
}

# Accept a type name or a ground_surface object; otherwise abort.
.as_ground_surface <- function(surface) {
  if (inherits(surface, "meteoHazard_ground_surface")) {
    return(surface)
  }
  if (is.character(surface) && length(surface) == 1L && !is.na(surface) &&
    surface %in% c("asphalt", "bare_soil")) {
    return(ground_surface(surface))
  }
  cli::cli_abort(
    "`surface` must be \"asphalt\", \"bare_soil\" or a `ground_surface()` object.",
    class = "meteoHazard_input_error"
  )
}

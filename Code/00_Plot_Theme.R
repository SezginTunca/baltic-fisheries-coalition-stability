# 00_Plot_Theme.R
# Centralized Okabe-Ito / Academic color palette, canonical factor orderings, barycentric simplex geometry,
# bilinear phase-surface interpolation, and unified publication theme shared across all 17 figures.

PAL_ACADEMIC <- c(
  navy = "#1B2A41",
  blue = "#0072B2",
  vermilion = "#D55E00",
  teal = "#009E73",
  amber = "#E69F00",
  purple = "#CC79A7",
  grey = "#7F8C8D"
)

BAR_ALPHA <- 0.92

SCENARIO_LABELS <- c(
  BS = "Historical climate",
  S1 = "Cool and high-salinity",
  S2 = "Warm and low-salinity"
)

SCENARIO_AXIS_LABELS <- c(
  "Historical climate" = "Historical\nclimate",
  "Cool and high-salinity" = "Cool and\nhigh-salinity",
  "Warm and low-salinity" = "Warm and\nlow-salinity"
)

STRUCTURE_LABELS <- c(
  NC = "Non-cooperation",
  GC = "Full cooperation",
  C1 = "Denmark and Poland",
  C2 = "Denmark and Sweden",
  C3 = "Poland and Sweden"
)

SPECIES_LEVELS <- c("Sprat", "Herring", "Cod")
COUNTRY_LEVELS <- c("Denmark", "Poland", "Sweden")

PAL_STRUCTURE <- c(
  "Non-cooperation" = PAL_ACADEMIC[["grey"]],
  "Full cooperation" = PAL_ACADEMIC[["navy"]],
  "Denmark and Poland" = PAL_ACADEMIC[["blue"]],
  "Denmark and Sweden" = PAL_ACADEMIC[["vermilion"]],
  "Poland and Sweden" = PAL_ACADEMIC[["teal"]]
)

LTY_STRUCTURE <- c(
  "Non-cooperation" = "dashed",
  "Full cooperation" = "solid",
  "Denmark and Poland" = "dotdash",
  "Denmark and Sweden" = "longdash",
  "Poland and Sweden" = "dotted"
)

PAL_COUNTRY <- c(
  "Denmark" = PAL_ACADEMIC[["navy"]],
  "Poland" = PAL_ACADEMIC[["blue"]],
  "Sweden" = PAL_ACADEMIC[["teal"]]
)

PAL_STATUS <- c(
  "Gain under full cooperation" = PAL_ACADEMIC[["navy"]],
  "Loss without transfer" = PAL_ACADEMIC[["vermilion"]]
)

PRICE_LEVELS <- c(
  "Historical prices (2012 euros)",
  "Baltic dockside (2020-2024, 2012 euros)",
  "Matched aggregate port prices (2020-2021, 2012 euros)"
)

PAL_PRICE <- c(
  "Historical prices (2012 euros)" = PAL_ACADEMIC[["navy"]],
  "Baltic dockside (2020-2024, 2012 euros)" = PAL_ACADEMIC[["teal"]],
  "Matched aggregate port prices (2020-2021, 2012 euros)" = PAL_ACADEMIC[["blue"]]
)

LTY_PRICE <- c(
  "Historical prices (2012 euros)" = "solid",
  "Baltic dockside (2020-2024, 2012 euros)" = "twodash",
  "Matched aggregate port prices (2020-2021, 2012 euros)" = "dashed"
)

PAL_ICES <- c(
  "Unconstrained baseline" = PAL_ACADEMIC[["navy"]],
  "Unilateral coalition limit floor (from year 10)" = PAL_ACADEMIC[["vermilion"]],
  "Symmetric statutory limit cap" = PAL_ACADEMIC[["teal"]],
  "Composite 2023-2024 post-collapse stock" = PAL_ACADEMIC[["blue"]],
  "Persistent cod collapse and bycatch moratorium" = PAL_ACADEMIC[["amber"]]
)

S6_LEVELS <- c(
  "Historical (2012 euros) - 15-year annually balanced",
  "Historical (2012 euros) - Capitalized 81-year escrow",
  "Baltic dockside (2020-2024) - 15-year annually balanced",
  "Baltic dockside (2020-2024) - Capitalized 81-year escrow",
  "Aggregate ports (2020-2021) - 15-year annually balanced",
  "Aggregate ports (2020-2021) - Capitalized 81-year escrow"
)

PAL_S6 <- c(
  "Historical (2012 euros) - 15-year annually balanced" = "#1B2A41",
  "Historical (2012 euros) - Capitalized 81-year escrow" = "#8FA3B8",
  "Baltic dockside (2020-2024) - 15-year annually balanced" = "#009E73",
  "Baltic dockside (2020-2024) - Capitalized 81-year escrow" = "#7FD1B9",
  "Aggregate ports (2020-2021) - 15-year annually balanced" = "#0072B2",
  "Aggregate ports (2020-2021) - Capitalized 81-year escrow" = "#89BBE0"
)

theme_balmar <- function(base_size = 11.5) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(color = "grey78", fill = NA, linewidth = 0.4),
      strip.background = ggplot2::element_rect(fill = "#F2F4F7", color = "grey78", linewidth = 0.4),
      strip.text = ggplot2::element_text(face = "bold", size = 10.2, color = "#111111", margin = ggplot2::margin(4, 6, 4, 6)),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.spacing.x = grid::unit(0.55, "lines"),
      panel.spacing.y = grid::unit(0.48, "lines"),
      plot.title = ggplot2::element_text(face = "bold", size = 12.2, color = "#111111", margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(size = 9.8, color = "grey25", margin = ggplot2::margin(b = 7)),
      axis.title.x = ggplot2::element_text(size = 10.8, color = "#111111", margin = ggplot2::margin(t = 7)),
      axis.title.y = ggplot2::element_text(size = 10.8, color = "#111111", margin = ggplot2::margin(r = 8)),
      axis.text = ggplot2::element_text(size = 9.6, color = "grey15"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 9.8, color = "#111111"),
      legend.key.width = grid::unit(2.1, "lines"),
      legend.key.height = grid::unit(0.95, "lines"),
      legend.margin = ggplot2::margin(2, 0, 2, 0),
      legend.box.margin = ggplot2::margin(0, 0, 0, 0),
      plot.margin = ggplot2::margin(6, 12, 6, 12)
    )
}

bary_to_xy <- function(u_dk, u_pl, u_se) {
  data.frame(
    x = as.numeric(u_pl) + 0.5 * as.numeric(u_se),
    y = (sqrt(3) / 2) * as.numeric(u_se)
  )
}

clip_poly_halfplane_u12 <- function(poly, a, b, c) {
  # Keeps points satisfying a * u1 + b * u2 >= c (with tol)
  n <- nrow(poly)
  if (n == 0) return(poly)
  vals <- a * poly$u1 + b * poly$u2 - c
  out_u1 <- numeric(0); out_u2 <- numeric(0)
  for (i in seq_len(n)) {
    j <- if (i == 1) n else i - 1L
    vi <- vals[i]; vj <- vals[j]
    ui1 <- poly$u1[i]; ui2 <- poly$u2[i]
    uj1 <- poly$u1[j]; uj2 <- poly$u2[j]
    in_i <- vi >= -1e-11
    in_j <- vj >= -1e-11
    if (in_i != in_j) {
      t <- vj / (vj - vi)
      out_u1 <- c(out_u1, uj1 + t * (ui1 - uj1))
      out_u2 <- c(out_u2, uj2 + t * (ui2 - uj2))
    }
    if (in_i) {
      out_u1 <- c(out_u1, ui1)
      out_u2 <- c(out_u2, ui2)
    }
  }
  data.frame(u1 = out_u1, u2 = out_u2)
}

compute_core_simplex_polygon <- function(v_N, fr_vec, v_2p) {
  # Returns (x, y) polygon vertices of the normalized Free-Rider Core in grand-coalition share simplex
  poly <- data.frame(u1 = c(0, 1, 0), u2 = c(0, 0, 1))
  f1 <- fr_vec[["DK"]] / v_N; f2 <- fr_vec[["PL"]] / v_N; f3 <- fr_vec[["SE"]] / v_N
  v12 <- v_2p[["DKPL"]] / v_N; v13 <- v_2p[["DKSE"]] / v_N; v23 <- v_2p[["PLSE"]] / v_N

  poly <- clip_poly_halfplane_u12(poly,  1,  0, f1)
  poly <- clip_poly_halfplane_u12(poly,  0,  1, f2)
  poly <- clip_poly_halfplane_u12(poly, -1, -1, f3 - 1)
  poly <- clip_poly_halfplane_u12(poly,  1,  1, v12)
  poly <- clip_poly_halfplane_u12(poly,  0, -1, v13 - 1)
  poly <- clip_poly_halfplane_u12(poly, -1,  0, v23 - 1)
  if (nrow(poly) < 3) return(data.frame(x = numeric(0), y = numeric(0)))
  u3 <- pmax(0, 1 - poly$u1 - poly$u2)
  xy <- bary_to_xy(poly$u1, poly$u2, u3)
  xy
}

upsample_phase_grid <- function(df, x_col, y_col, z_col, nx = 90, ny = 90) {
  xs <- sort(unique(df[[x_col]]))
  ys <- sort(unique(df[[y_col]]))
  mat <- matrix(NA_real_, nrow = length(xs), ncol = length(ys))
  for (i in seq_along(xs)) {
    for (j in seq_along(ys)) {
      v <- df[[z_col]][abs(df[[x_col]] - xs[i]) < 1e-10 & abs(df[[y_col]] - ys[j]) < 1e-10]
      if (length(v) > 0) mat[i, j] <- v[1]
    }
  }
  xg <- seq(min(xs), max(xs), length.out = nx)
  yg <- seq(min(ys), max(ys), length.out = ny)
  out <- expand.grid(x_fine = xg, y_fine = yg)
  z_fine <- numeric(nrow(out))
  for (k in seq_len(nrow(out))) {
    xv <- out$x_fine[k]; yv <- out$y_fine[k]
    ix <- max(1L, min(length(xs) - 1L, findInterval(xv, xs, rightmost.closed = TRUE)))
    iy <- max(1L, min(length(ys) - 1L, findInterval(yv, ys, rightmost.closed = TRUE)))
    tx <- if (xs[ix + 1L] > xs[ix]) (xv - xs[ix]) / (xs[ix + 1L] - xs[ix]) else 0
    ty <- if (ys[iy + 1L] > ys[iy]) (yv - ys[iy]) / (ys[iy + 1L] - ys[iy]) else 0
    z_fine[k] <- (1 - tx) * (1 - ty) * mat[ix, iy] +
                 tx * (1 - ty) * mat[ix + 1L, iy] +
                 (1 - tx) * ty * mat[ix, iy + 1L] +
                 tx * ty * mat[ix + 1L, iy + 1L]
  }
  out$z_fine <- z_fine
  names(out) <- c(x_col, y_col, z_col)
  out
}

scale_fill_phase_balmar <- function(name = "Free-rider core margin (million 2012 euros)", limits = NULL) {
  ggplot2::scale_fill_gradient2(
    name = name,
    low = "#D55E00",
    mid = "#F7F8FA",
    high = "#0072B2",
    midpoint = 0,
    limits = limits,
    oob = scales::squish
  )
}

patchwork_tag_theme <- function() {
  ggplot2::theme(
    plot.tag = ggplot2::element_text(face = "bold", size = 12, color = "#111111"),
    plot.tag.position = c(0.01, 0.99)
  )
}

theme_stack_top <- function() {
  ggplot2::theme(
    plot.margin = ggplot2::margin(4, 10, 2, 10),
    legend.box.margin = ggplot2::margin(-2, 0, 0, 0)
  )
}

theme_stack_bottom <- function() {
  ggplot2::theme(
    plot.margin = ggplot2::margin(2, 10, 4, 10),
    legend.box.margin = ggplot2::margin(-2, 0, 0, 0)
  )
}

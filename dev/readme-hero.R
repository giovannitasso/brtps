# Hero figure of the README: one version for GitHub's light theme and one for
# the dark theme, both on a transparent background. README.Rmd sources this
# file; it needs ggplot2, gridExtra and ragg (and uses pngquant if installed).
hero_plot <- function(fit, mode = c("light", "dark"), n = 150, ndraws = 1000,
                      nlines = 30, seed = 1) {
  mode <- match.arg(mode)
  pal <- if (mode == "light") {
    list(ink = "#191919", ink2 = "#666666", neg = "#257de0", mid = "#efefef",
         pos = "#ec4647", sd_lo = "#cce3fd", sd_hi = "#0e3d7e",
         dot = "#191919", ring = "#ffffff", line = "#191919", shadow = "#0b0b0b",
         light = "#ffffff", max_shadow = 0.13, max_light = 0.22, glow = 0,
         contour = 0.20, draws = 0.20)
  } else {
    list(ink = "#efefef", ink2 = "#9c9c9c", neg = "#338ced", mid = "#383838",
         pos = "#eb6263", sd_lo = "#0e3d7e", sd_hi = "#b6d5f8",
         dot = "#ffffff", ring = "#191919", line = "#efefef", shadow = "#000000",
         light = "#ffffff", max_shadow = 0.12, max_light = 0.18, glow = 0.18,
         contour = 0.22, draws = 0.26)
  }

  # Posterior summaries of the field on a fine grid
  grid <- expand.grid(s1 = seq(0, 1, length.out = n), s2 = seq(0, 1, length.out = n))
  pr <- predict(fit, newdata = grid, type = "spatial", ndraws = ndraws, seed = seed)
  grid$mean <- pr$mean
  grid$sd <- pr$sd

  # Shaded relief of the posterior mean (the field read as a surface)
  z <- matrix(grid$mean, n, n)
  h <- 1 / (n - 1)
  zx <- (z[c(2:n, n), ] - z[c(1, 1:(n - 1)), ]) / (2 * h)
  zy <- (z[, c(2:n, n)] - z[, c(1, 1:(n - 1))]) / (2 * h)
  ex <- 0.10                                   # vertical exaggeration
  slope <- atan(ex * sqrt(zx^2 + zy^2))
  aspect <- atan2(zy, -zx)
  az <- (360 - 315 + 90) * pi / 180            # light from the north-west
  alt <- 45 * pi / 180
  hs <- pmax(sin(alt) * cos(slope) + cos(alt) * sin(slope) * cos(az - aspect), 0)
  rel <- as.vector(hs) - median(hs)
  grid$shadow <- pmin(pmax(-rel, 0) * 1.2, pal$max_shadow)
  grid$highlight <- pmin(pmax(rel, 0) * 1.2, pal$max_light)

  # A few posterior draws, to show where the sign of the field is uncertain
  dr <- predict(fit, newdata = grid[, c("s1", "s2")], type = "spatial",
                summary = FALSE, ndraws = nlines, seed = seed + 1)
  lines <- data.frame(s1 = rep(grid$s1, times = nlines),
                      s2 = rep(grid$s2, times = nlines),
                      z = as.vector(t(dr)),
                      draw = rep(seq_len(nlines), each = nrow(grid)))

  sites <- fit$model_info$coords
  lim <- max(abs(grid$mean))
  font <- "Inter"

  base <- ggplot2::theme_void(base_family = font) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(colour = pal$ink, face = "bold", size = 15,
                                         margin = ggplot2::margin(b = 3)),
      plot.subtitle = ggplot2::element_text(colour = pal$ink2, size = 10.5,
                                            margin = ggplot2::margin(b = 10)),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(colour = pal$ink2, size = 10, vjust = 0.9),
      legend.text = ggplot2::element_text(colour = pal$ink2, size = 9),
      plot.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      panel.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      legend.background = ggplot2::element_rect(fill = "transparent", colour = NA),
      plot.margin = ggplot2::margin(10, 18, 6, 18)
    )
  bar <- ggplot2::guide_colourbar(barwidth = grid::unit(150, "pt"),
                                  barheight = grid::unit(5, "pt"),
                                  ticks = FALSE, frame.colour = NA)
  glow <- ggplot2::geom_point(data = sites, ggplot2::aes(s1, s2), inherit.aes = FALSE,
                              size = 3.6, alpha = pal$glow, colour = pal$dot, stroke = 0)
  core <- ggplot2::geom_point(data = sites, ggplot2::aes(s1, s2), inherit.aes = FALSE,
                              shape = 21, size = 1.35, stroke = 0.35,
                              fill = pal$dot, colour = pal$ring)

  p_mean <- ggplot2::ggplot(grid, ggplot2::aes(s1, s2)) +
    ggplot2::geom_raster(ggplot2::aes(fill = mean), interpolate = TRUE) +
    ggplot2::geom_raster(ggplot2::aes(alpha = shadow), fill = pal$shadow, interpolate = TRUE) +
    ggplot2::geom_raster(ggplot2::aes(alpha = highlight), fill = pal$light, interpolate = TRUE) +
    ggplot2::geom_contour(ggplot2::aes(z = mean), breaks = setdiff(seq(-3, 3, 0.25), 0),
                          colour = pal$line, alpha = pal$contour, linewidth = 0.25) +
    ggplot2::geom_contour(ggplot2::aes(z = mean), breaks = 0,
                          colour = pal$line, alpha = 0.6, linewidth = 0.45) +
    glow + core +
    ggplot2::scale_fill_gradient2(low = pal$neg, mid = pal$mid, high = pal$pos,
                                  midpoint = 0, limits = c(-lim, lim),
                                  name = "u(s)", guide = bar) +
    ggplot2::scale_alpha_identity() +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(title = "Posterior mean of the spatial field",
                  subtitle = "Shaded relief and contour lines; dots are the 150 observed sites") +
    base

  p_sd <- ggplot2::ggplot(grid, ggplot2::aes(s1, s2)) +
    ggplot2::geom_raster(ggplot2::aes(fill = sd), interpolate = TRUE) +
    ggplot2::geom_contour(data = lines, ggplot2::aes(s1, s2, z = z, group = draw),
                          breaks = 0, colour = pal$line, alpha = pal$draws, linewidth = 0.28,
                          inherit.aes = FALSE) +
    glow + core +
    ggplot2::scale_fill_gradient(low = pal$sd_lo, high = pal$sd_hi,
                                 name = "Posterior SD", guide = bar) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(title = "Posterior uncertainty",
                  subtitle = sprintf("Standard deviation, with the zero line of %d posterior draws", nlines)) +
    base

  gridExtra::arrangeGrob(round_panels(p_mean), round_panels(p_sd), ncol = 2)
}

# Clips every panel of a ggplot to a rectangle with rounded corners.
round_panels <- function(p, r = grid::unit(16, "pt")) {
  g <- ggplot2::ggplotGrob(p)
  for (i in grep("^panel", g$layout$name)) {
    g$grobs[[i]] <- grid::grobTree(
      g$grobs[[i]],
      vp = grid::viewport(clip = grid::roundrectGrob(r = r, gp = grid::gpar(col = NA)))
    )
  }
  g
}

save_hero <- function(plot, file, width = 11, height = 6.1, res = 160) {
  ragg::agg_png(file, width = width, height = height, units = "in", res = res,
                background = "transparent")
  grid::grid.draw(plot)
  grDevices::dev.off()
  if (nzchar(Sys.which("pngquant"))) {          # optional: smaller files
    system2("pngquant", c("--force", "--skip-if-larger", "--quality=85-98",
                          "--output", shQuote(file), shQuote(file)))
  }
  invisible(file)
}

# Shared panel geometry. Points are animals, the wide bar is the group center,
# the narrow bars are +/- 1 SE where the panel shows model means. Facets are in
# DISPLAY order (PKO first); models never see this ordering.
theme_panel <- function() {
  theme_classic(base_size = BASE) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = BASE,
        margin = margin(b = 2)
      ),
      axis.text.x = element_text(
        face = "bold",
        size = BASE * 0.95,
        colour = "grey20"
      ),
      axis.title.y = element_text(size = BASE, margin = margin(r = 3)),
      axis.line = element_line(linewidth = 0.35),
      axis.ticks = element_line(linewidth = 0.35),
      panel.spacing = unit(0.7, "lines"),
      plot.margin = margin(3, 3, 1, 3),
      plot.caption = element_text(
        size = BASE * 0.875,
        colour = "grey10",
        lineheight = 1.05,
        hjust = 0.5,
        margin = margin(t = 2)
      )
    )
}

panel <- function(
  d,
  bars,
  ylab,
  ybreaks = waiver(),
  ylabels = waiver(),
  trans = "identity",
  zero = TRUE,
  note = NULL,
  open = NULL,
  top = 0.08
) {
  d <- mutate(d, GT = factor(as.character(GT), GT_DISP), Tx = factor(Tx, TX_LEV))
  bars <- mutate(
    bars,
    GT = factor(as.character(GT), GT_DISP),
    Tx = factor(Tx, TX_LEV)
  )
  n_df <- count(d, GT, Tx)
  tr <- if (trans == "log10") log10 else identity
  inv <- if (trans == "log10") function(x) 10^x else identity
  rng <- tr(range(c(d$y, bars$mid, bars[["lo"]], bars[["hi"]]), na.rm = TRUE))
  span <- diff(rng)
  lo_l <- if (trans == "log10") {
    rng[1] - span * 0.18
  } else if (zero) {
    min(0, rng[1] - span * 0.16)
  } else {
    rng[1] - span * 0.22
  }
  lims <- c(lo_l, rng[2] + span * top)
  n_y <- lims[1] + diff(lims) * 0.035

  p <- ggplot() +
    {
      if ("lo" %in% names(bars)) {
        geom_errorbar(
          data = bars,
          aes(Tx, ymin = lo, ymax = hi, colour = Tx),
          width = 0.18,
          linewidth = 0.45
        )
      }
    } +
    geom_errorbar(
      data = bars,
      aes(Tx, ymin = mid, ymax = mid, colour = Tx),
      width = 0.5,
      linewidth = 0.6
    ) +
    geom_beeswarm(
      data = mutate(d, .open = if (is.null(open)) FALSE else .data[[open]]),
      aes(Tx, y, colour = Tx, group = Tx, shape = interaction(Sex, .open)),
      size = 1.15, cex = 2.2, alpha = 0.85, stroke = 0.32
    ) +
    scale_shape_manual(values = c(F.FALSE = 16, M.FALSE = 17, F.TRUE = 1, M.TRUE = 2),
                       guide = "none") +
    geom_text(
      data = n_df,
      aes(Tx, inv(n_y), label = paste0("n=", n)),
      size = BASE * 0.30,
      colour = "grey35"
    ) +
    facet_grid(~GT) +
    scale_colour_manual(values = TX_COL, guide = "none") +
    labs(x = NULL, y = ylab, caption = note) +
    theme_panel()

  if (trans == "log10") {
    p +
      scale_y_log10(
        limits = inv(lims),
        expand = c(0, 0),
        breaks = ybreaks,
        labels = ylabels
      )
  } else {
    p +
      scale_y_continuous(
        limits = lims,
        expand = c(0, 0),
        breaks = ybreaks,
        labels = ylabels
      )
  }
}

# Place the treatment guide in an unoccupied corner of the panel.
treatment_legend <- function(position = c(0.03, 0.97), size = 10) {
  list(
    guides(
      colour = guide_legend(
        title = NULL,
        override.aes = list(shape = 15, size = 3, alpha = 1)
      ),
      shape = "none"
    ),
    theme(
      legend.position = "inside",
      legend.position.inside = position,
      legend.justification.inside = round(position),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(size + 2, "pt"),
      legend.text = element_text(size = size),
      legend.margin = margin(0, 0, 0, 0)
    )
  )
}

# Figure 1. From the release folder, run Rscript code/main_analysis.R,
# then Rscript code/figure_layout.R. No Quarto document is required.
# The five optional PNGs come from code/recrop_representative_dmv_figshare.py.
# A uses four DMV fields with 200 um bars. B uses a different PKO PFF mouse
# (6835-3) with a 50 um bar. A preview with any missing fields has its own name.
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
})

OUT <- "results"
panel_file <- file.path(OUT, "panels", "panels.rds")
if (!file.exists(panel_file))
  stop("Missing results/panels/panels.rds. Run Rscript code/main_analysis.R first.", call. = FALSE)
PANELS <- readRDS(panel_file)
need <- c("brainstem", "dmv_od", "beam", "dotblot", "il1b", "db_il1b")
missing <- setdiff(need, names(PANELS))
if (length(missing)) {
  stop(
    "results/panels/panels.rds lacks: ",
    paste(missing, collapse = ", "),
    " -- rerun Rscript code/main_analysis.R first"
  )
}


# Presentation-only overrides. No data or model is recomputed.
PANELS$dotblot <- PANELS$dotblot + labs(y = "Duodenal aggregated α-Syn\n(signal per ng/µl protein)")
PANELS$db_il1b <- PANELS$db_il1b + labs(x = "Duodenal aggregated α-Syn\n(signal per ng/µl protein)")
PANELS$brainstem <- PANELS$brainstem + labs(y = "pS129 inclusions per\nassessable DMV/NTS section")
for (nm in need) {
  for (i in seq_along(PANELS[[nm]]$layers)) {
    if (inherits(PANELS[[nm]]$layers[[i]]$geom, "GeomPoint")) {
      PANELS[[nm]]$layers[[i]]$aes_params$size <- 1.35
    }
  }
  PANELS[[nm]] <- PANELS[[nm]] + theme(
    plot.caption = element_text(size = 6.5, lineheight = 1.08, hjust = 0.5),
    plot.caption.position = "panel"
  )
}
# The captions come from the fitted models in main_analysis.R.
row3 <- align_plots(PANELS$dmv_od, PANELS$dotblot, PANELS$il1b,
                    align = "h", axis = "tb")
row4 <- align_plots(PANELS$db_il1b, PANELS$beam,
                    align = "h", axis = "tb")

LAB <- 9 # panel letter size, points
TXT <- 8 # image label size, points
DPI <- 600 # micrographs downsampled to this at final display size
W <- 6.0 # Neuroscience Letters full-page figure
H <- 9.0
MIN_SHORT <- 1.25 # journal minimum panel size, 1/16 page
MIN_LONG <- 2.25

DMV_DIR <- file.path("images", "figure_crops")
BS <- list(
  wt_pbs = file.path(DMV_DIR, "rep_4723-2_96_WT_PBS_1250x350um_bar200um_wb.png"),
  wt_pff = file.path(DMV_DIR, "rep_4719-1_96_WT_PFF_1250x350um_bar200um_wb.png"),
  pko_pbs = file.path(DMV_DIR, "rep_4691-3_93_PKO_PBS_1250x350um_bar200um_wb.png"),
  pko_pff = file.path(DMV_DIR, "rep_6825-2_93_PKO_PFF_1250x350um_bar200um_wb.png")
)
INSET <- file.path(DMV_DIR, "inset_6835-3_93_PKO_PFF_320x172um_bar50um.png")
# Keep the original geometry when a field is absent, including the WT PBS
# image previously used to calculate the height of both rows.
FIELD_ASPECT <- 438 / 1562
INSET_ASPECT <- 430 / 800
files <- c(unlist(BS), inset = INSET)
available <- file.exists(files)
names(available) <- names(files)
if (any(available) && !requireNamespace("magick", quietly = TRUE)) {
  warning("Install the R package magick to display the available micrographs.")
  available[] <- FALSE
}
if (!all(available)) {
  message("Figure 1 preview. Text replaces unavailable fields:\n  ",
          paste(files[!available], collapse = "\n  "),
          "\nTo add images, run python3 code/recrop_representative_dmv_figshare.py ",
          "with the Figshare sections, then rerun Rscript code/figure_layout.R.")
}
stem <- file.path(OUT, if (all(available)) "figure1_refined" else "figure1_preview")

# Use the source IDs to identify exactly which image a reader can recover.
descriptions <- c(
  pko_pbs = "Mouse 4691-3  /  XY05-01",
  pko_pff = "Mouse 6825-2  /  XY13-05",
  wt_pbs  = "Mouse 4723-2  /  XY09-01",
  wt_pff  = "Mouse 4719-1  /  XY01-09R",
  inset   = "Mouse 6835-3  /  XY01-13R"
)
photo <- function(key, xc, yc, wn) {
  inset <- key == "inset"
  hn <- wn * W * (if (inset) INSET_ASPECT else FIELD_ASPECT) / H
  x <- xc - wn / 2
  y <- yc - hn / 2
  if (available[[key]]) {
    pic <- magick::image_read(files[[key]])
    info <- magick::image_info(pic)
    size <- if (inset) c(800, 430) else c(1562, 438)
    if (nrow(info) != 1 || info$width != size[1] || info$height != size[2])
      stop("Unexpected crop dimensions for ", files[[key]], ". Regenerate the crops.")
    want <- round(wn * W * DPI)
    if (info$width > want) pic <- magick::image_resize(pic, paste0(want, "x"))
    layer <- draw_image(pic, x = x, y = y, width = wn, height = hn)
  } else {
    title <- if (inset) "Higher-power DMV view" else "Representative DMV field"
    block <- ggdraw() +
      draw_grob(grid::rectGrob(gp = grid::gpar(fill = "#F2F5F7", col = NA))) +
      draw_label(title, y = 0.71, size = 7.5, fontface = "bold", color = "#283D4A") +
      draw_label(descriptions[[key]], y = 0.49, size = 7, color = "#354C5A") +
      draw_label("Image omitted", y = 0.26, size = 7, color = "#536571")
    layer <- draw_plot(block, x = x, y = y, width = wn, height = hn)
  }
  list(layer = layer, box = c(x, y, wn, hn))
}
inch <- function(v) v / H # vertical inches -> normalised

f <- ggdraw()
cur <- 1 - inch(0.05)

# -- A: DMV micrographs, 2 x 2, PKO row first ------------------------------
wn_dmv <- 0.432
stopifnot(0.075 + 2 * wn_dmv + 0.042 < 0.995)
hn_dmv <- wn_dmv * W * FIELD_ASPECT / H
col_x <- c(0.075 + wn_dmv / 2, 0.075 + wn_dmv * 1.5 + 0.042)
f <- f +
  draw_label("PBS", x = col_x[1], y = cur - inch(0.07), size = TXT, fontface = "bold") +
  draw_label("PFF", x = col_x[2], y = cur - inch(0.07), size = TXT, fontface = "bold")
cur <- cur - inch(0.17)

row_y <- c(cur - hn_dmv / 2, cur - hn_dmv * 1.5 - inch(0.07))
for (j in seq_along(col_x)) {
  for (i in seq_along(row_y)) {
    # PKO on the top row now, wildtype below.
    key <- c("pko_pbs", "wt_pbs", "pko_pff", "wt_pff")[(j - 1) * 2 + i]
    f <- f + photo(key, col_x[j], row_y[i], wn_dmv)$layer
  }
}
f <- f +
  draw_label("PKO",
    x = col_x[1] - wn_dmv / 2 - 0.012, y = row_y[1],
    hjust = 1, size = TXT, fontface = "bold"
  ) +
  draw_label("WT",
    x = col_x[1] - wn_dmv / 2 - 0.012, y = row_y[2],
    hjust = 1, size = TXT, fontface = "bold"
  )
cur <- row_y[2] - hn_dmv / 2 - inch(0.08)
band2_top <- cur

# -- B and C side by side: inset left, brainstem result enlarged right ------
B_W_IN <- 2.40
B_H_IN <- B_W_IN * INSET_ASPECT
BAND2_H_IN <- 2.26 # height of the B/C band
C_X_IN <- 3.00 # left edge of the brainstem panel
C_W_IN <- 2.95
stopifnot(
  min(B_W_IN, B_H_IN) >= MIN_SHORT,
  max(B_W_IN, B_H_IN) >= MIN_LONG,
  C_X_IN + C_W_IN <= W - 0.05
)

wn_ins <- B_W_IN / W
hn_ins <- B_H_IN / H
ins <- photo("inset", 0.075 + wn_ins / 2, cur - inch(BAND2_H_IN / 2), wn_ins)
f <- f + ins$layer
bx <- ins$box
f <- f + draw_label("PKO PFF · separate animal", x = bx[1] + bx[3]/2,
  y = bx[2] + bx[4] + inch(0.10), size = 7, fontface = "plain")
at <- function(fx, fy) c(bx[1] + fx * bx[3], bx[2] + (1 - fy) * bx[4])

f <- f + draw_plot(
  PANELS$brainstem,
  x = C_X_IN / W,
  y = cur - inch(BAND2_H_IN),
  width = C_W_IN / W,
  height = inch(BAND2_H_IN)
)
band2_bot <- cur - inch(BAND2_H_IN)

# These arrowheads label features in the inset only.
if (available[["inset"]]) {
  p_closed <- at(0.723, 0.656)
  p_open <- at(0.250, 0.358)
  f <- f +
    draw_label("▶", x = p_closed[1], y = p_closed[2], size = 8) +
    draw_label("▷", x = p_open[1], y = p_open[2], size = 8)
}
cur <- band2_bot - inch(0.30)

# -- D to H: five plots, three across then two across ----------------------
MARGIN_IN <- 0.05
COL_GAP_IN <- 0.15
ROW3_H_IN <- 2.30 # must stay >= 2.25: these panels are narrower than 2.25

pw3 <- ((W - 2 * MARGIN_IN - 2 * COL_GAP_IN) / 3) / W
px3 <- (MARGIN_IN + (0:2) * (pw3 * W + COL_GAP_IN)) / W
ph3 <- inch(ROW3_H_IN)
py3 <- cur - ph3

pw4 <- ((W - 2 * MARGIN_IN - COL_GAP_IN) / 2) / W
px4 <- (MARGIN_IN + (0:1) * (pw4 * W + COL_GAP_IN)) / W
py4 <- inch(MARGIN_IN)
ph4 <- py3 - inch(0.28) - py4
stopifnot(ph4 > 0)

f <- f +
  draw_plot(row3[[1]], x = px3[1], y = py3, width = pw3, height = ph3) +
  draw_plot(row3[[2]], x = px3[2], y = py3, width = pw3, height = ph3) +
  draw_plot(row3[[3]], x = px3[3], y = py3, width = pw3, height = ph3) +
  draw_plot(row4[[1]], x = px4[1], y = py4, width = pw4, height = ph4) +
  draw_plot(row4[[2]], x = px4[2], y = py4, width = pw4, height = ph4)

lab_y <- c(py3 + ph3 - 0.003, py4 + ph4 - 0.003)
f <- f +
  draw_label("A", x = 0.005, y = 0.993, hjust = 0, size = LAB, fontface = "bold") +
  draw_label("B",
    x = 0.005, y = bx[2] + bx[4] + inch(0.10), hjust = 0,
    size = LAB, fontface = "bold"
  ) +
  draw_label("C",
    x = C_X_IN / W - 0.012, y = band2_top - inch(0.08), hjust = 0,
    size = LAB, fontface = "bold"
  ) +
  draw_label("D", x = px3[1], y = lab_y[1], hjust = 0, size = LAB, fontface = "bold") +
  draw_label("E", x = px3[2], y = lab_y[1], hjust = 0, size = LAB, fontface = "bold") +
  draw_label("F", x = px3[3], y = lab_y[1], hjust = 0, size = LAB, fontface = "bold") +
  draw_label("G", x = px4[1], y = lab_y[2], hjust = 0, size = LAB, fontface = "bold") +
  draw_label("H", x = px4[2], y = lab_y[2], hjust = 0, size = LAB, fontface = "bold")

# -- Write ------------------------------------------------------------------
ggsave(paste0(stem, ".pdf"), f, width = W, height = H, device = cairo_pdf)
ggsave(paste0(stem, ".png"), f, width = W, height = H, dpi = 300, bg = "white")
svg_out <- requireNamespace("svglite", quietly = TRUE)
if (svg_out) {
  ggsave(paste0(stem, ".svg"), f, width = W, height = H,
         device = svglite::svglite, bg = "white")
}
cat(sprintf("Wrote %s.{pdf,png%s}, %.2f x %.2f in\n", stem,
            if (svg_out) ",svg" else "", W, H))
# -- Panel size check -------------------------------------------------------
blocks <- list(
  "A DMV block" = c(2 * wn_dmv * W + 0.042 * W, 0.17 + 2 * hn_dmv * H + 0.07),
  "B inset" = c(wn_ins * W, hn_ins * H),
  "C brainstem" = c(C_W_IN, BAND2_H_IN),
  "D-F plots" = c(pw3 * W, ph3 * H),
  "G-H plots" = c(pw4 * W, ph4 * H)
)
for (nm in names(blocks)) {
  b <- blocks[[nm]]
  ok <- min(b) >= MIN_SHORT && max(b) >= MIN_LONG
  cat(sprintf(
    "%-12s %.2f x %.2f in  %s\n", nm, b[1], b[2],
    if (ok) "" else "** under the 1.25 x 2.25 minimum **"
  ))
  if (!ok) warning(nm, " is under the journal minimum panel size")
}

# -- Edge check -------------------------------------------------------------
# The device clips at the page boundary silently, so a caption that outgrows
# its panel loses characters rather than erroring. Anything reaching the
# outermost 3 px of the 300 dpi PNG is clipped already or about to be.
pg <- png::readPNG(paste0(stem, ".png"))
nr <- dim(pg)[1]
nc <- dim(pg)[2]
hits <- c(
  left = min(pg[, 1:3, 1:3]) < 200 / 255,
  right = min(pg[, (nc - 2):nc, 1:3]) < 200 / 255,
  top = min(pg[1:3, , 1:3]) < 200 / 255,
  bottom = min(pg[(nr - 2):nr, , 1:3]) < 200 / 255
)
if (any(hits)) {
  warning(
    "ink reaches the page edge (", paste(names(hits)[hits], collapse = ", "),
    ") -- something is being clipped; check the captions"
  )
}
cat(sprintf(
  "edge check: %s\n",
  if (any(hits)) {
    paste("CLIPPED at", paste(names(hits)[hits], collapse = ", "))
  } else {
    "clear on all four sides"
  }
))

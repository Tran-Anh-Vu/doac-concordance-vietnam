figure_devices <- function(stem, draw, width = 160, height = 160) {
  inch <- c(width, height) / 25.4
  grDevices::pdf(paste0(stem, ".pdf"), width = inch[1], height = inch[2], family = "sans", useDingbats = FALSE)
  tryCatch(draw(), finally = dev.off())
  grDevices::svg(paste0(stem, ".svg"), width = inch[1], height = inch[2], family = "sans")
  tryCatch(draw(), finally = dev.off())
  grDevices::png(paste0(stem, ".png"), width = inch[1], height = inch[2], units = "in", res = 300, type = "cairo")
  tryCatch(draw(), finally = dev.off())
  grDevices::tiff(paste0(stem, ".tiff"), width = inch[1], height = inch[2], units = "in", res = 600, compression = "lzw", type = "cairo")
  tryCatch(draw(), finally = dev.off())
}
draw_flow <- function(d) {
  grid::grid.newpage()
  txt <- function(label, x, y, size = 8, bold = FALSE) {
    grid::grid.text(label, x, y,
      gp = grid::gpar(fontsize = size, fontface = if (bold) "bold" else "plain", col = "#233746")
    )
  }
  box <- function(label, x, y, w, h, fill = "white", dashed = FALSE, size = 8) {
    grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = fill, col = "#4B5563", lty = if (dashed) 2 else 1))
    txt(label, x, y, size)
  }
  arrow <- function(x0, y0, x1, y1) {
    grid::grid.lines(c(x0, x1), c(y0, y1),
      arrow = grid::arrow(length = grid::unit(1.6, "mm"), type = "open"), gp = grid::gpar(col = "#4B5563", lwd = .7)
    )
  }
  # Screening counts from Figure 1.
  stopifnot(363 - 52 == 311, 22 + 17 + 13 == 52, 311 - 28 - 4 == 279, 279 - 53 == nrow(d))
  box("Patients aged >=80 years with documented AF\nreceiving oral anticoagulation at admission\n(n = 363)", .35, .91, .53, .11)
  arrow(.35, .855, .35, .725)
  box("Records excluded (n = 52)\nMechanical heart valve (n = 22)\nModerate-to-severe mitral stenosis (n = 17)\nAcute VTE treatment (n = 13)", .77, .795, .40, .105, dashed = TRUE, size = 7)
  arrow(.35, .795, .57, .795)
  box("Records selected for anticoagulant-treatment review\n(n = 311)", .35, .68, .53, .09)
  arrow(.35, .635, .35, .53)
  box("Records excluded (n = 32)\nTransferred to lower-level facilities (n = 28)\nIncomplete anticoagulant data (n = 4)\nIn-hospital deaths (n = 0)", .77, .585, .40, .10, dashed = TRUE, size = 7)
  arrow(.35, .585, .57, .585)
  box("Records with evaluable anticoagulant information\n(n = 279)", .35, .485, .53, .09)
  arrow(.35, .44, .35, .32)
  box("VKA documented at admission\n(n = 53)", .77, .385, .40, .065, dashed = TRUE)
  arrow(.35, .385, .57, .385)
  box(sprintf("Patients receiving a DOAC at admission\n(n = %d)\nFull admission-DOAC cohort", nrow(d)), .35, .275, .53, .095)
  grid::grid.lines(c(.35, .35), c(.2275, .19), gp = grid::gpar(col = "#4B5563"))
  grid::grid.lines(c(.15, .80), c(.19, .19), gp = grid::gpar(col = "#4B5563"))
  for (x in c(.15, .475, .80)) arrow(x, .19, x, .145)
  box(sprintf("Switched from DOAC to VKA\nat discharge\n(n = %d)", sum(d$discharge_strategy == "Switched to VKA")), .15, .09, .27, .11, size = 7)
  box(sprintf("DOAC continued at discharge\n(n = %d)\nPrimary paired concordance analysis", sum(d$paired)), .475, .09, .33, .11, fill = "#E6F0F6", size = 7)
  box(sprintf("No oral anticoagulant documented\nat discharge\n(n = %d)", sum(d$discharge_strategy == "No OAC documented")), .80, .09, .27, .11, size = 7)
}
draw_alluvial <- function(m) {
  stopifnot(sum(m) == 219)
  grid::grid.newpage()
  scale <- 1600
  rect <- function(x, y, w, h, fill, edge = NA, lwd = 1) {
    grid::grid.rect(x / scale, 1 - y / scale, w / scale, h / scale,
      just = c("left", "top"), gp = grid::gpar(fill = fill, col = edge, lwd = lwd)
    )
  }
  text <- function(label, x, y, size = 9, just = "left", bold = FALSE) {
    grid::grid.text(label, x / scale, 1 - y / scale,
      just = just, gp = grid::gpar(fontsize = size, col = "#233746", fontface = if (bold) "bold" else "plain")
    )
  }
  line <- function(x, y) grid::grid.lines(x / scale, 1 - y / scale, gp = grid::gpar(col = "#D7E4EC", lwd = 1))
  top <- 150
  bottom <- 1150
  gap <- 12
  unit <- (bottom - top - 3 * gap) / sum(m)
  xleft <- 345
  xright <- 1195
  nodew <- 28
  heights_a <- rowSums(m) * unit
  heights_b <- colSums(m) * unit
  ay <- top + c(0, cumsum(heights_a + gap)[1:3])
  by <- top + c(0, cumsum(heights_b + gap)[1:3])
  ac <- ay
  bc <- by
  palette <- c("#C9E2EF", "#155A84", "#4F86AE", "#79B9D6")
  ease <- function(t) 3 * t^2 - 2 * t^3
  t <- seq(0, 1, length.out = 100)
  for (i in 1:4) {
    for (j in 1:4) {
      if (m[i, j] > 0) {
        h <- m[i, j] * unit
        x <- (xleft + nodew) + (xright - xleft - nodew) * t
        y0 <- ac[i] + (bc[j] - ac[i]) * ease(t)
        y1 <- y0 + h
        col <- if (i == 1 & j == 1) palette[1] else if (i != 1 & j == 1) palette[2] else if (i == 1 & j != 1) palette[4] else palette[3]
        grid::grid.polygon(c(x, rev(x)) / scale, 1 - c(y0, rev(y1)) / scale, gp = grid::gpar(fill = col, col = NA))
        ac[i] <- ac[i] + h
        bc[j] <- bc[j] + h
      }
    }
  }
  for (i in 1:4) {
    rect(xleft, ay[i], nodew, heights_a[i], "#F5F9FC", "#294F68", 1.7)
    rect(xright, by[i], nodew, heights_b[i], "#F5F9FC", "#294F68", 1.7)
  }
  label_positions <- function(centers, gap = 96) {
    v <- centers
    for (i in 2:4) v[i] <- max(v[i], v[i - 1] + gap)
    if (v[4] > 1230) v <- v - (v[4] - 1230)
    v
  }
  centers_a <- ay + heights_a / 2
  centers_b <- by + heights_b / 2
  la <- label_positions(centers_a, 94)
  lb <- label_positions(centers_b, 96)
  labels <- c("Concordant", "Underdosing", "Overdosing", "Renal-threshold\nnonconcordance")
  for (i in 1:4) {
    line(c(xleft, 327, 312), c(centers_a[i], centers_a[i], la[i]))
    line(c(xright + nodew, 1245, 1260), c(centers_b[i], centers_b[i], lb[i]))
    text(sprintf("%s\nn = %d", labels[i], rowSums(m)[i]), 305, la[i], 8.7, "right")
    text(sprintf("%s\nn = %d", labels[i], colSums(m)[i]), 1275, lb[i], 8.1)
  }
  text("Admission regimen status", 345, 72, 10, "centre", TRUE)
  text("Discharge regimen status", 1220, 72, 10, "centre", TRUE)
  pos <- list(c(180, 1340), c(835, 1340), c(180, 1430), c(835, 1430))
  for (i in 1:4) {
    xy <- pos[[i]]
    rect(xy[1], xy[2] - 14, 48, 28, palette[i])
    text(transition_levels[i], xy[1] + 64, xy[2], 8.1)
  }
}
create_figures <- function(d, secondary, output_dir) {
  figure_devices(file.path(output_dir, "figures", "Figure_1_Participant_flow"), function() draw_flow(d), 180, 210)
  figure_devices(
    file.path(output_dir, "figures", "Figure_2_DOAC_regimen_transitions"),
    function() draw_alluvial(secondary$transition_matrix[, 1:4]), 160, 160
  )
  writeLines(
    c(
      "Figure 1. Participant flow and analytic cohorts.",
      "Screening counts are manuscript-level aggregate recruitment metadata. The admission-DOAC cohort and discharge-pathway counts are derived from the supplied analysis dataset."
    ),
    file.path(output_dir, "figures", "Figure_1_caption.txt")
  )
  writeLines(
    c(
      "Figure 2. Transitions between four mutually exclusive DOAC-regimen concordance states from admission to discharge among the paired cohort (n = 219).",
      "Ribbon width is proportional to patient count. Seven alternative discharge pathways are not shown. Zero-count flows are omitted."
    ),
    file.path(output_dir, "figures", "Figure_2_caption.txt")
  )
}

# Figure 1: Markov model structure (LDP vs OD, severe haemophilia A)
library(ggplot2)
if (!l10n_info()$`UTF-8`) invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")))
EMERALD <- "#1a9e77"; INK <- "#1d1d1b"; INK2 <- "#52514e"; MUTED <- "#8a8984"
out_dir <- "results"; dir.create(out_dir, showWarnings = FALSE)

bw <- 0.62; bh <- 0.17                      # half box width / height
st <- data.frame(name = c("Base state", "Joint bleeding", "Target joint", "Death"),
                 x = c(0, 0, 0, 2.15), y = c(3, 2, 1, 2),
                 fill = c("#E8F5F0", "#E8F5F0", "#E8F5F0", "#EFEFF1"),
                 col = c(EMERALD, EMERALD, EMERALD, MUTED))
r <- 0.13; th <- seq(-30, 210, length.out = 80) * pi / 180
loops <- do.call(rbind, lapply(1:3, function(i) data.frame(g = i, x = st$x[i] + 0.25 + r * cos(rev(th)),
                                                          y = st$y[i] + bh + r * 0.62 + r * sin(rev(th)))))
loops <- loops[loops$y >= st$y[loops$g] + bh + 0.005 | TRUE, ]
arr <- arrow(length = unit(1.8, "mm"), type = "closed", angle = 22)
lw <- 0.45

p <- ggplot() +
  # progression
  geom_segment(aes(x = 0, y = 3 - bh, xend = 0, yend = 2 + bh + 0.02), arrow = arr, linewidth = lw, colour = INK) +
  geom_segment(aes(x = 0, y = 2 - bh, xend = 0, yend = 1 + bh + 0.02), arrow = arr, linewidth = lw, colour = INK) +
  geom_curve(aes(x = -bw, y = 3, xend = -bw - 0.01, yend = 1), curvature = 0.55, arrow = arr, linewidth = lw, colour = INK) +
  # death
  geom_curve(aes(x = bw, y = 3, xend = 2.15 - 0.18, yend = 2 + bh + 0.02), curvature = -0.3, arrow = arr, linewidth = lw, colour = MUTED) +
  geom_segment(aes(x = bw, y = 2, xend = 2.15 - bw * 0.62 - 0.02, yend = 2), arrow = arr, linewidth = lw, colour = MUTED) +
  geom_curve(aes(x = bw, y = 1, xend = 2.15 - 0.18, yend = 2 - bh - 0.02), curvature = 0.3, arrow = arr, linewidth = lw, colour = MUTED) +
  # stay loops
  geom_path(data = loops, aes(x, y, group = g), arrow = arr, linewidth = lw, colour = INK, lineend = "round") +
  # boxes
  geom_rect(data = st[1:3, ], aes(xmin = x - bw, xmax = x + bw, ymin = y - bh, ymax = y + bh),
            fill = st$fill[1:3], colour = st$col[1:3], linewidth = 0.6) +
  geom_rect(aes(xmin = 2.15 - bw * 0.62, xmax = 2.15 + bw * 0.62, ymin = 2 - bh, ymax = 2 + bh),
            fill = st$fill[4], colour = st$col[4], linewidth = 0.6) +
  geom_text(data = st, aes(x, y, label = name), size = 3.3, colour = INK, fontface = "bold") +
  coord_fixed(xlim = c(-1.25, 2.75), ylim = c(0.7, 3.42), expand = FALSE) +
  theme_void(base_family = "sans")

ggsave(file.path(out_dir, "Figure1_model_structure.png"), p, width = 5.2, height = 3.5, dpi = 1200, bg = "white")
ggsave(file.path(out_dir, "Figure1_model_structure.tiff"), p, device = "tiff", width = 5.2, height = 3.5, dpi = 1200, bg = "white", compression = "lzw")
ggsave(file.path(out_dir, "Figure1_model_structure.pdf"), p, width = 5.2, height = 3.5, device = cairo_pdf, bg = "white")

# =============================================================================
# Low-dose prophylaxis (LDP) vs on-demand (OD) treatment for children with
# severe haemophilia A in Indonesia: Markov cost-utility model
#
# R replication of the Excel model (Markov_Hemophilia_A_v13_final.xlsm):
#   - deterministic base case for hospital Class 1, 2 (reference) and 3
#   - one-way deterministic sensitivity analysis (tornado diagram)
#   - probabilistic sensitivity analysis (1,000 Monte Carlo iterations)
#   - cost-effectiveness plane and acceptability curve
#
# Input : parameters.csv (same folder)
# Output: results/ folder (results.txt, psa_draws.csv, dsa.csv, figures)
#
# Run   : Rscript ldp_od_markov.R      (requires the ggplot2 package)
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))
if (!l10n_info()$`UTF-8`) invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")))  # needed for the × and → symbols in labels

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
if (length(script_dir) == 0 || is.na(script_dir)) script_dir <- getwd()
out_dir <- file.path(script_dir, "results")
dir.create(out_dir, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Parameters
# ---------------------------------------------------------------------------
par_tab <- read.csv(file.path(script_dir, "parameters.csv"), stringsAsFactors = FALSE)
base <- setNames(as.list(par_tab$value), par_tab$name)

EXCHANGE <- 16475              # IDR per USD (2025)
GDP      <- 85017231.67        # GDP per capita 2024 (IDR)
WTP      <- c("1x" = GDP, "2x" = 2 * GDP, "3x" = 3 * GDP)
N_CYCLES <- 80                 # annual cycles, age 12 to 92

# ---------------------------------------------------------------------------
# 2. Markov model
#    States: BS = base state, JB = joint bleeding, TJ = target joint, D = death
#    Mortality: base state = age-specific background mortality (WHO life table);
#               JB and TJ = background mortality x SMR (LDP 1.4, OD 2.1)
#    Transitions to other states are applied conditional on survival, so each
#    row of the transition matrix sums to one.
# ---------------------------------------------------------------------------
run_model <- function(p, inpatient_cost = p$dmc_inpatient) {
  st_L <- c(BS = 1, JB = 0, TJ = 0, D = 0)
  st_O <- st_L
  cost_L <- cost_O <- q_L <- q_O <- 0
  for (cyc in seq_len(N_CYCLES)) {
    bg <- p[[paste0("tpBStoDeath_", 10 * ceiling(cyc / 10))]]
    dL <- min(1, bg * p$SMR_LDP)
    dO <- min(1, bg * p$SMR_OD)

    B <- unname(st_L[1]); C <- unname(st_L[2]); Dt <- unname(st_L[3]); DL <- unname(st_L[4])
    st_L <- c(BS = B * (1 - bg) * (1 - p$tpBStoJB - p$tpBStoTJ),
              JB = B * (1 - bg) * p$tpBStoJB + C * (1 - dL) * (1 - p$tpJBtoTJ),
              TJ = B * (1 - bg) * p$tpBStoTJ + C * (1 - dL) * p$tpJBtoTJ + Dt * (1 - dL),
              D  = B * bg + C * dL + Dt * dL + DL)
    R <- unname(st_O[1]); S <- unname(st_O[2]); T <- unname(st_O[3]); DO <- unname(st_O[4])
    st_O <- c(BS = R * (1 - bg) * (1 - p$tpBStoJB_od - p$tpBStoTJ_od),
              JB = R * (1 - bg) * p$tpBStoJB_od + S * (1 - dO) * (1 - p$tpJBtoTJ_od),
              TJ = R * (1 - bg) * p$tpBStoTJ_od + S * (1 - dO) * p$tpJBtoTJ_od + T * (1 - dO),
              D  = R * bg + S * dO + T * dO + DO)

    disc_o <- (1 + p$d_outcome)^cyc
    disc_c <- (1 + p$d_cost)^cyc
    q_L <- q_L + sum(st_L[1:3] * c(p$u_BS, p$u_JB, p$u_TJ)) / disc_o
    q_O <- q_O + sum(st_O[1:3] * c(p$u_BS, p$u_JB, p$u_TJ)) / disc_o

    # productivity losses: caregivers below age 18, patients from 18 until retirement
    age <- p$age_start + cyc - 1
    ic <- if (age < p$age_caregiver_end) "ic_" else if (age < p$age_retirement) "icA_" else NA
    ind_L <- if (is.na(ic)) 0 else sum(st_L[1:3] * c(p[[paste0(ic, "BS_LDP")]], p[[paste0(ic, "JB_LDP")]], p[[paste0(ic, "TJ_LDP")]]))
    ind_O <- if (is.na(ic)) 0 else sum(st_O[1:3] * c(p[[paste0(ic, "BS_OD")]], p[[paste0(ic, "JB_OD")]], p[[paste0(ic, "TJ_OD")]]))

    # LDP: inpatient care at one third of the OD rate (40% base state, 50% JB/TJ)
    dmc_L  <- sum(st_L[1:3] * c(p$dmc_BS_LDP, p$dmc_JB_LDP, p$dmc_TJ_LDP)) +
              p$inpatient_ratio_LDP * sum(st_L[1:3] * c(0.4, 0.5, 0.5) * inpatient_cost)
    dmc_O  <- sum(st_O[1:3] * c(p$dmc_BS_OD, p$dmc_JB_OD, p$dmc_TJ_OD)) +
              sum(st_O[1:3] * c(0.4, 0.5, 0.5) * inpatient_cost)
    dnmc_L <- sum(st_L[1:3] * c(p$dnmc_BS_LDP, p$dnmc_JB_LDP, p$dnmc_TJ_LDP))
    dnmc_O <- sum(st_O[1:3] * c(p$dnmc_BS_OD, p$dnmc_JB_OD, p$dnmc_TJ_OD))
    drug_L <- sum(st_L[1:3]) * p$dc_LDP
    drug_O <- sum(st_O[1:3]) * p$dc_OD

    cost_L <- cost_L + (dmc_L + dnmc_L + ind_L + drug_L) / disc_c
    cost_O <- cost_O + (dmc_O + dnmc_O + ind_O + drug_O) / disc_c
  }
  c(cost_LDP = unname(cost_L), cost_OD = unname(cost_O), qaly_LDP = unname(q_L), qaly_OD = unname(q_O),
    dC = unname(cost_L - cost_O), dQ = unname(q_L - q_O), alive_LDP = unname(1 - st_L["D"]), alive_OD = unname(1 - st_O["D"]))
}

fmt  <- function(v, d = 0) formatC(v, format = "f", digits = d, big.mark = ",")
icer <- function(r) r[["dC"]] / r[["dQ"]]

# ---------------------------------------------------------------------------
# 3. Deterministic results by hospital class
# ---------------------------------------------------------------------------
classes <- list("Class 1" = base$inpatient_class1, "Class 2 (reference)" = base$dmc_inpatient, "Class 3" = base$inpatient_class3)
det <- lapply(classes, function(ic) run_model(base, ic))
b <- det[["Class 2 (reference)"]]

# ---------------------------------------------------------------------------
# 4. One-way deterministic sensitivity analysis
# ---------------------------------------------------------------------------
dsa_rows <- par_tab[par_tab$in_dsa == 1, ]
dsa <- do.call(rbind, lapply(seq_len(nrow(dsa_rows)), function(i) {
  k <- dsa_rows$name[i]
  lo <- base; lo[[k]] <- dsa_rows$lower[i]
  hi <- base; hi[[k]] <- dsa_rows$upper[i]
  data.frame(param = k, lower_value = dsa_rows$lower[i], upper_value = dsa_rows$upper[i],
             icer_lower = icer(run_model(lo)), icer_upper = icer(run_model(hi)))
}))
dsa$width <- abs(dsa$icer_upper - dsa$icer_lower)
dsa <- dsa[order(-dsa$width), ]
write.csv(dsa, file.path(out_dir, "dsa.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Probabilistic sensitivity analysis
#    Costs: gamma. Utilities, background mortality and the joint bleeding ->
#    target joint transitions (two-way rows): beta.
#    Base-state rows (three outgoing transitions: stay, joint bleeding, target
#    joint, conditional on survival): Dirichlet, so every sampled row is
#    non-negative and sums to one. Dirichlet concentration = mean of the
#    alpha + beta of the two beta distributions it replaces (moment-matched to
#    the SE in Table 1).
# ---------------------------------------------------------------------------
rdirichlet1 <- function(alpha) { g <- rgamma(length(alpha), shape = alpha); g / sum(g) }
dir_par <- function(jb, tj) {
  rj <- par_tab[par_tab$name == jb, ]; rt <- par_tab[par_tab$name == tj, ]
  n <- mean(c(rj$a + rj$b, rt$a + rt$b))
  list(n = n, alpha = n * c(rj$value, rt$value, 1 - rj$value - rt$value))
}
DIR_L <- dir_par("tpBStoJB", "tpBStoTJ")
DIR_O <- dir_par("tpBStoJB_od", "tpBStoTJ_od")

# full transition matrix of one arm in one cycle (rows: from BS, JB, TJ, D)
trans_matrix <- function(p, cyc, arm) {
  bg <- p[[paste0("tpBStoDeath_", 10 * ceiling(cyc / 10))]]
  if (arm == "LDP") { d <- min(1, bg * p$SMR_LDP); a <- p$tpBStoJB; b <- p$tpBStoTJ; c <- p$tpJBtoTJ }
  else              { d <- min(1, bg * p$SMR_OD);  a <- p$tpBStoJB_od; b <- p$tpBStoTJ_od; c <- p$tpJBtoTJ_od }
  rbind(BS = c((1 - bg) * (1 - a - b), (1 - bg) * a, (1 - bg) * b, bg),
        JB = c(0, (1 - d) * (1 - c), (1 - d) * c, d),
        TJ = c(0, 0, 1 - d, d),
        D  = c(0, 0, 0, 1))
}
check_matrices <- function(p) {
  worst <- c(min_entry = Inf, max_entry = -Inf, max_row_error = 0)
  for (cyc in seq_len(N_CYCLES)) for (arm in c("LDP", "OD")) {
    m <- trans_matrix(p, cyc, arm)
    worst <- c(min(worst[1], min(m)), max(worst[2], max(m)), max(worst[3], max(abs(rowSums(m) - 1))))
  }
  setNames(worst, c("min_entry", "max_entry", "max_row_error"))
}

set.seed(20261105)
N_PSA <- 1000
psa_rows <- par_tab[par_tab$in_psa == 1 & !par_tab$name %in% c("tpBStoJB", "tpBStoTJ", "tpBStoJB_od", "tpBStoTJ_od"), ]
psa <- t(vapply(seq_len(N_PSA), function(i) {
  p <- base
  for (j in seq_len(nrow(psa_rows))) {
    k <- psa_rows$name[j]
    p[[k]] <- if (psa_rows$dist[j] == "beta") rbeta(1, psa_rows$a[j], psa_rows$b[j])
              else rgamma(1, shape = psa_rows$a[j], scale = psa_rows$b[j])
  }
  xl <- rdirichlet1(DIR_L$alpha); p$tpBStoJB <- xl[1]; p$tpBStoTJ <- xl[2]
  xo <- rdirichlet1(DIR_O$alpha); p$tpBStoJB_od <- xo[1]; p$tpBStoTJ_od <- xo[2]
  r <- run_model(p); chk <- check_matrices(p)
  c(dC = r[["dC"]], dQ = r[["dQ"]], tpBStoJB = xl[1], tpBStoTJ = xl[2], tpBStoBS = xl[3],
    tpBStoJB_od = xo[1], tpBStoTJ_od = xo[2], tpBStoBS_od = xo[3], chk)
}, numeric(11)))
psa <- as.data.frame(psa)
write.csv(psa, file.path(out_dir, "psa_draws.csv"), row.names = FALSE)

p_ce <- function(w) mean(w * psa$dQ - psa$dC > 0)
wtp_grid <- seq(0, 600e6, by = 1e6)
ceac <- sapply(wtp_grid, p_ce)
crossing <- wtp_grid[which(ceac >= 0.5)[1]]

# ---------------------------------------------------------------------------
# 6. Results file
# ---------------------------------------------------------------------------
sink(file.path(out_dir, "results.txt"))
cat("R version:", R.version.string, "| ggplot2", as.character(packageVersion("ggplot2")), "\n\n")
cat("DETERMINISTIC RESULTS (discounted; IDR, USD at", EXCHANGE, ")\n")
for (nm in names(det)) {
  r <- det[[nm]]
  cat(sprintf("%-20s LDP %s (USD %s) | OD %s (USD %s) | QALY %.3f vs %.3f | dC %s (USD %s) | dQ %.3f | ICER %s\n",
              nm, fmt(r[["cost_LDP"]]), fmt(r[["cost_LDP"]] / EXCHANGE), fmt(r[["cost_OD"]]), fmt(r[["cost_OD"]] / EXCHANGE),
              r[["qaly_LDP"]], r[["qaly_OD"]], fmt(r[["dC"]]), fmt(r[["dC"]] / EXCHANGE), r[["dQ"]],
              if (r[["dC"]] < 0) "LDP dominant" else sprintf("IDR %s (USD %s) per QALY", fmt(icer(r)), fmt(icer(r) / EXCHANGE))))
}
cat(sprintf("\nAlive at cycle 80: LDP %.4f, OD %.4f\n", b[["alive_LDP"]], b[["alive_OD"]]))
cat("\nPSA (", N_PSA, " iterations, seed 20261105)\n", sep = "")
cat(sprintf("Dirichlet concentration (base-state rows): LDP %.1f, OD %.1f\n", DIR_L$n, DIR_O$n))
cat(sprintf("Validity check over %d iterations x %d cycles x 2 arms (%s matrices): smallest entry %.6f, largest entry %.6f, largest |row sum - 1| %.1e\n",
            N_PSA, N_CYCLES, format(N_PSA * N_CYCLES * 2, big.mark = ","), min(psa$min_entry), max(psa$max_entry), max(psa$max_row_error)))
cat(sprintf("Smallest sampled probability of remaining in the base state: LDP %.3f, OD %.3f\n", min(psa$tpBStoBS), min(psa$tpBStoBS_od)))
cat(sprintf("Matrices with any negative entry: %d; with a row not summing to 1: %d\n",
            sum(psa$min_entry < 0), sum(psa$max_row_error > 1e-12)))
cat(sprintf("Mean incremental cost IDR %s million (95%% CI %s to %s million)\n", fmt(mean(psa$dC) / 1e6, 1),
            fmt(quantile(psa$dC, 0.025) / 1e6, 1), fmt(quantile(psa$dC, 0.975) / 1e6, 1)))
cat(sprintf("Mean incremental QALY %.3f (95%% CI %.3f to %.3f)\n", mean(psa$dQ), quantile(psa$dQ, 0.025), quantile(psa$dQ, 0.975)))
cat(sprintf("Quadrants: NE %.1f%%, SE %.1f%%, NW %.1f%%, SW %.1f%%\n", 100 * mean(psa$dQ > 0 & psa$dC > 0),
            100 * mean(psa$dQ > 0 & psa$dC <= 0), 100 * mean(psa$dQ <= 0 & psa$dC > 0), 100 * mean(psa$dQ <= 0 & psa$dC <= 0)))
for (k in names(WTP)) cat(sprintf("P(cost-effective) at %s GDP: %.1f%%\n", k, 100 * p_ce(WTP[[k]])))
cat(sprintf("CEAC crossing (LDP >= 50%%): about IDR %s million per QALY\n", fmt(crossing / 1e6)))
cat("\nDSA (top 12, ICER in IDR million per QALY)\n")
print(transform(head(dsa, 12), icer_lower = round(icer_lower / 1e6, 1), icer_upper = round(icer_upper / 1e6, 1))[, c("param", "lower_value", "upper_value", "icer_lower", "icer_upper")], row.names = FALSE)
sink()

# ---------------------------------------------------------------------------
# 7. Figures (emerald / indigo, no grid; PNG + TIFF at 1200 dpi, vector PDF)
# ---------------------------------------------------------------------------
EMERALD <- "#1a9e77"; INDIGO <- "#5b4bc4"; INK <- "#1d1d1b"; INK2 <- "#52514e"; MUTED <- "#8a8984"; RULE <- "#c9c8c2"
theme_pub <- theme_classic(base_size = 9, base_family = "sans") +
  theme(axis.line = element_line(colour = RULE, linewidth = 0.4), axis.ticks = element_line(colour = RULE, linewidth = 0.4),
        axis.text = element_text(colour = MUTED), axis.title = element_text(colour = INK2),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(colour = INK),
        legend.key.size = unit(0.35, "cm"), plot.margin = margin(10, 14, 6, 6))
save_fig <- function(plot, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".png")), plot, width = w, height = h, dpi = 1200, bg = "white")
  ggsave(file.path(out_dir, paste0(name, ".tiff")), plot, device = "tiff", width = w, height = h, dpi = 1200, bg = "white", compression = "lzw")
  ggsave(file.path(out_dir, paste0(name, ".pdf")), plot, width = w, height = h, device = cairo_pdf, bg = "white")
}

labels <- c(dc_LDP = "Drug cost, LDP", dc_OD = "Drug cost, OD", dmc_inpatient = "Inpatient cost per year",
            inpatient_ratio_LDP = "Relative inpatient rate, LDP vs OD", SMR_LDP = "SMR, LDP", SMR_OD = "SMR, OD",
            dmc_TJ_LDP = "Direct medical cost, target joint, LDP", dmc_TJ_OD = "Direct medical cost, target joint, OD",
            dmc_BS_LDP = "Direct medical cost, base state, LDP", dmc_BS_OD = "Direct medical cost, base state, OD",
            u_BS = "Utility, base state", u_JB = "Utility, joint bleeding", u_TJ = "Utility, target joint",
            tpBStoJB = "Base state → joint bleeding, LDP", tpBStoTJ = "Base state → target joint, LDP",
            tpJBtoTJ = "Joint bleeding → target joint, LDP", tpBStoJB_od = "Base state → joint bleeding, OD",
            tpBStoTJ_od = "Base state → target joint, OD", tpJBtoTJ_od = "Joint bleeding → target joint, OD",
            icA_TJ_OD = "Productivity loss, target joint (adult), OD", icA_TJ_LDP = "Productivity loss, target joint (adult), LDP",
            dnmc_TJ_LDP = "Non-medical cost, target joint, LDP", dnmc_TJ_OD = "Non-medical cost, target joint, OD",
            age_retirement = "Retirement age (60–70)")
lab <- function(k) ifelse(k %in% names(labels), labels[k], k)

# Figure 2: tornado
bi <- icer(b) / 1e6
top <- head(dsa, 12)
top$label <- factor(lab(top$param), levels = rev(lab(top$param)))
bars <- rbind(data.frame(label = top$label, v = top$icer_lower / 1e6 - bi, which = "Lower value"),
              data.frame(label = top$label, v = top$icer_upper / 1e6 - bi, which = "Upper value"))
bars$xmin <- pmin(bars$v, 0); bars$xmax <- pmax(bars$v, 0)
bars$y <- as.numeric(bars$label)
span <- diff(range(c(bars$xmin, bars$xmax)))
bars$lab <- ifelse(abs(bars$v) > 0.02 * span, ifelse(bars$v > 0, paste0("+", fmt(bars$v)), fmt(bars$v)), "")
bars$hj <- ifelse(bars$v < 0, 1.1, -0.1)
thr <- 3 * GDP / 1e6 - bi
fig2 <- ggplot(bars) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.29, ymax = y + 0.29, fill = which), colour = "white", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = INK, linewidth = 0.6) +
  geom_label(data = subset(bars, lab != ""), aes(x = v, y = y, label = lab, hjust = hj), size = 2.4, colour = INK2,
             fill = "white", label.size = 0, label.padding = unit(0.06, "lines")) +
  annotate("label", fill = "white", label.size = 0, x = 0, y = nrow(top) + 0.95, label = paste0("0 = base case ICER (IDR ", fmt(bi), " million per QALY)"), hjust = 0.5, size = 2.6, colour = INK) +
  scale_fill_manual(values = c("Lower value" = EMERALD, "Upper value" = INDIGO)) +
  scale_y_continuous(breaks = seq_len(nrow(top)), labels = levels(top$label), expand = expansion(add = c(0.6, 1.3))) +
  scale_x_continuous(expand = expansion(mult = 0.09), labels = function(x) ifelse(x > 0, paste0("+", fmt(x)), fmt(x))) +
  labs(x = "Change in ICER from base case (IDR million per QALY gained)", y = NULL) +
  theme_pub + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_text(colour = INK2, size = 8))
save_fig(fig2, "Figure2_tornado", 7.0, 4.6)

# Figure 3: cost-effectiveness plane
xmax <- max(psa$dQ) * 1.08
wtp_df <- data.frame(name = paste0("WTP ", c("1×", "2×", "3×"), " GDP per capita"), slope = WTP / 1e6)
fig3 <- ggplot(psa, aes(dQ, dC / 1e6)) +
  geom_hline(yintercept = 0, colour = RULE, linewidth = 0.4) +
  geom_point(shape = 21, size = 1.25, stroke = 0.15, fill = EMERALD, colour = "white", alpha = 0.9) +
  geom_abline(data = wtp_df, aes(intercept = 0, slope = slope, linetype = name), colour = INK, linewidth = 0.4) +
  geom_point(data = data.frame(dQ = mean(psa$dQ), dC = mean(psa$dC)), shape = 21, size = 3, stroke = 0.6, fill = INDIGO, colour = "white") +
  annotate("segment", x = mean(psa$dQ), xend = mean(psa$dQ) + 0.2, y = mean(psa$dC) / 1e6, yend = mean(psa$dC) / 1e6 + 0.35 * max(psa$dC) / 1e6, colour = INK2, linewidth = 0.3) +
  annotate("label", x = mean(psa$dQ) + 0.205, y = mean(psa$dC) / 1e6 + 0.35 * max(psa$dC) / 1e6, label = "Mean", label.size = 0, label.padding = unit(0.1, "lines"), fill = "white", hjust = 0, size = 2.6, colour = INK) +
  scale_linetype_manual(values = c("dotted", "dotdash", "dashed")) +
  scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
  scale_y_continuous(labels = function(x) fmt(x)) +
  labs(x = "Incremental QALYs, LDP vs OD", y = "Incremental cost, LDP vs OD (IDR million)") +
  theme_pub + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1), legend.key.width = unit(0.9, "cm"),
                    legend.background = element_blank())
save_fig(fig3, "Figure3_CE_plane", 6.4, 4.8)

# Figure 4: cost-effectiveness acceptability curve (evaluated every IDR 10 million)
gp <- seq(0, 600e6, by = 10e6)
cp <- sapply(gp, p_ce)
ceac_df <- rbind(data.frame(w = gp / 1e6, p = cp, arm = "LDP"), data.frame(w = gp / 1e6, p = 1 - cp, arm = "OD"))
mk <- data.frame(w = WTP / 1e6, p = sapply(WTP, p_ce), k = paste0(c("1×", "2×", "3×"), " GDP"))
fig4 <- ggplot(ceac_df, aes(w, p, colour = arm)) +
  geom_vline(data = mk, aes(xintercept = w), colour = RULE, linewidth = 0.4, linetype = "dashed") +
  geom_hline(yintercept = 0.5, colour = RULE, linewidth = 0.3) +
  geom_line(linewidth = 0.9, lineend = "round") +
  geom_point(data = mk, aes(w, p), inherit.aes = FALSE, shape = 21, size = 2, stroke = 0.4, fill = EMERALD, colour = "white") +
  geom_text(data = mk, aes(w - 6, p + 0.045, label = paste0(round(100 * p), "%")), inherit.aes = FALSE, hjust = 1, size = 2.6, colour = INK) +
  geom_text(data = mk, aes(w, 1.04, label = k), inherit.aes = FALSE, size = 2.4, colour = MUTED) +
  scale_colour_manual(values = c(LDP = EMERALD, OD = INDIGO)) +
  scale_y_continuous(limits = c(0, 1.06), breaks = seq(0, 1, 0.2), labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Willingness to pay (IDR million per QALY gained)", y = "Probability cost-effective") +
  theme_pub + theme(legend.position = c(0.98, 0.04), legend.justification = c(1, 0), legend.background = element_blank())
save_fig(fig4, "Figure4_CEAC", 6.4, 4.0)

cat(readLines(file.path(out_dir, "results.txt")), sep = "\n")

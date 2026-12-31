#-----------------------------------------------------------------------------------
#  11_submission_figures.R  -  Submission versions of Figures 1-4 and S1-S7
#
#  Draws all figures from the saved estimates (no re-imputation) at their size in the manuscript.
#  Input : work/cohorts.rds, estimates_all.rds, estimates_years.rds, imputations_15y.rds (Figures S4 and S5), gcomputation.rds (Figure S7)
#  Output: output/03_submission_figures/ (PNG, 600 dpi; PDF, vector)
#-----------------------------------------------------------------------------------

sd_dir <- dir_create(OUT_DIR, "03_submission_figures")
co  <- readRDS(file.path(WORK_DIR, "cohorts.rds")); chs <- co$cohorts[order(-sapply(co$cohorts, `[[`, "H"))]
est <- readRDS(file.path(WORK_DIR, "estimates_all.rds")) %>% filter(method == "MAR")
yrs <- readRDS(file.path(WORK_DIR, "estimates_years.rds"))
big <- function(x) format(x, big.mark = ",", trim = TRUE)
f1  <- function(x) formatC(x, format = "f", digits = 1)
DC6 <- paste0("Discharge mRS ", 0:5); LAB6 <- paste("mRS", 0:5)
PAL <- setNames(c("#12406f", "#2f7fd6", "#86b8ee", "#f2a679", "#e2652a", "#8a3410", "#333333"), paste("mRS", 0:6))
C_IND <- "#2f4a6d"; C_DEP <- "#e8833a"; C_DEAD <- "#d4d4d4"
AGE_Y <- setNames(c("<65 years", "65–74 years", "75–84 years", "≥85 years"), AGE_LABELS)

th <- function(base = 8) theme_classic(base_size = base, base_family = FIG_FONT) +
  theme(axis.line = element_line(linewidth = 0.35, colour = "black"), axis.ticks = element_line(linewidth = 0.35, colour = "black"),
        axis.ticks.length = unit(1.2, "mm"), axis.text = element_text(colour = "black", size = base - 0.5), axis.title = element_text(size = base),
        panel.grid.major.y = element_line(colour = "#e9e9e9", linewidth = 0.25),
        plot.title = element_text(size = base + 2, face = "bold", hjust = 0, margin = margin(b = 5)), plot.title.position = "plot",
        strip.background = element_blank(), strip.text = element_text(size = base, face = "bold", colour = "black"),
        legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = base - 0.5),
        legend.key.width = unit(7, "mm"), legend.key.height = unit(3.5, "mm"), plot.margin = margin(4, 5, 4, 4))
th_main <- function() th(8.5) + theme(plot.title = element_text(size = 10))       # Figures 1-4: all text 8-10 points; panel letters only
save_sub <- function(p, name, w, h) {
  for (e in c("png", "pdf")) {
    tmp <- tempfile(fileext = paste0(".", e))
    if (e == "png") ggsave(tmp, p, width = w, height = h, dpi = 600, device = ragg::agg_png, bg = "white") else ggsave(tmp, p, width = w, height = h, device = cairo_pdf, bg = "white")
    stopifnot(file.copy(tmp, file.path(sd_dir, paste0(name, ".", e)), overwrite = TRUE)); unlink(tmp)
  }
}
xs <- function(right = 0.02) scale_x_continuous(breaks = seq(0, 15, 3), expand = expansion(mult = c(0, right)))
ys <- function(by = 20) scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by), expand = expansion(mult = c(0, 0.02)))
XT <- "Time since stroke onset (years)"
OUTC <- c("Alive" = "Alive", "mRS 0-2" = "Alive and independent")
YLAB <- c("Alive" = "Patients alive (%)", "mRS 0-2" = "Patients alive and independent (%)")
curves <- function(x) x %>% mutate(across(c(est, lcl, ucl), ~ 100 * .x))
clamp <- function(x) {                                                         # only floating-point error may fall outside 0-100
  stopifnot(!anyNA(x$lcl), !anyNA(x$ucl), x$lcl > -1e-6, x$ucl < 100 + 1e-6)
  x %>% mutate(lcl = pmax(lcl, 0), ucl = pmin(ucl, 100))
}

# ---- Figure 1 --------------------------------------------------------------------
d1 <- est %>% filter(H == 15, group %in% DC6, outcome %in% names(OUTC)) %>% curves() %>% clamp() %>% mutate(g = factor(sub("Discharge ", "", group), levels = LAB6))
n1 <- d1 %>% distinct(g, n) %>% arrange(g); leg1 <- sprintf("%s at discharge (n = %s)", n1$g, big(n1$n))
spread <- function(y, gap) { o <- order(y); v <- y[o]; for (i in seq_along(v)[-1]) v[i] <- max(v[i], v[i - 1] + gap); y[o] <- v; y }
fig1 <- function(o, tag) { d <- d1 %>% filter(outcome == o); e <- d %>% filter(time == 15); e$yl <- spread(e$est, 6.5)
  ggplot(d, aes(time, est, colour = g, fill = g)) + geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.16, colour = NA) + geom_line(linewidth = 0.7) +
    geom_text(data = e, aes(x = 15.25, y = yl, label = g), colour = "black", hjust = 0, size = 2.85, family = FIG_FONT, show.legend = FALSE) +
    scale_colour_manual(values = PAL[LAB6], labels = leg1) + scale_fill_manual(values = PAL[LAB6], labels = leg1) +
    xs(0) + ys() + coord_cartesian(xlim = c(0, 15), clip = "off") + labs(title = tag, x = XT, y = YLAB[[o]]) +
    guides(colour = guide_legend(nrow = 3, override.aes = list(linewidth = 1)), fill = guide_legend(nrow = 3)) + th_main() + theme(plot.margin = margin(4, 36, 6, 4)) }
save_sub(fig1("Alive", "A") / fig1("mRS 0-2", "B") + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "Figure1", 6.2, 5.9)

# ---- Figures 2 and 3 -------------------------------------------------------------
bars <- function(y, labs_y, title = NULL, xlab = TRUE, ylab = NULL) {
  y$lab <- factor(labs_y, levels = rev(labs_y)); L <- c("Alive and independent", "Alive and requiring assistance", "After death")
  long <- data.frame(lab = rep(y$lab, 3), s = factor(rep(L, each = nrow(y)), levels = rev(L)), v = c(y$indep_est, y$dep_est, 15 - y$alive_est))
  ggplot(long, aes(v, lab, fill = s)) + geom_col(width = 0.7) +
    geom_text(data = y %>% filter(indep_est >= 1), aes(indep_est / 2, lab, label = f1(indep_est)), inherit.aes = FALSE, colour = "white", size = 2.9, family = FIG_FONT) +
    geom_text(data = y %>% filter(dep_est >= 1), aes(indep_est + dep_est / 2, lab, label = f1(dep_est)), inherit.aes = FALSE, size = 2.9, family = FIG_FONT) +
    scale_fill_manual(values = setNames(c(C_IND, C_DEP, C_DEAD), L), breaks = L) + scale_x_continuous(breaks = seq(0, 15, 3), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, 15), clip = "off") + labs(title = title, x = if (xlab) "Mean time spent in each state over 15 years (years)" else NULL, y = ylab) +
    th_main() + theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), legend.key.width = unit(4, "mm"), plot.margin = margin(4, 9, 4, 4))
}
y2 <- yrs$by_dc[match(c("All patients", DC6), yrs$by_dc$group), ]
save_sub(bars(y2, sprintf("%s (n = %s)", c("All patients", paste(LAB6, "at discharge")), big(y2$n))), "Figure2", 6.2, 3.71)
f3 <- function(g, t, yl, x) { y <- yrs$by_age[yrs$by_age$group == g, ]; bars(y, sprintf("%s (n = %s)", AGE_Y[y$age], big(y$n)), t, x, yl) }
save_sub(f3("All patients", "A", "All patients", FALSE) / f3("Discharge mRS 0-2", "B", "Discharge mRS 0–2", FALSE) / f3("Discharge mRS 3-5", "C", "Discharge mRS 3–5", TRUE) +
           plot_layout(guides = "collect") & theme(legend.position = "bottom"), "Figure3", 6.2, 5.8)

# ---- Figure 4 --------------------------------------------------------------------
heat <- function(v, title, lo, hi) {
  y <- yrs$by_age[yrs$by_age$group %in% DC6, ]; k <- function(s) y[[paste0(v, "_", s)]]
  h <- data.frame(dc = factor(sub("Discharge mRS ", "", y$group), levels = 5:0), age = factor(AGE_Y[y$age], levels = AGE_Y), est = k("est"),
                  lab = paste0(f1(k("est")), ifelse(y$n < 30, "†", "")), ci = sprintf("(%s–%s)", f1(pmax(k("lcl"), 0)), f1(k("ucl"))))
  rgb1 <- colorRamp(c(lo, hi), space = "Lab")(h$est / max(h$est)) / 255; lin <- ifelse(rgb1 <= 0.03928, rgb1 / 12.92, ((rgb1 + 0.055) / 1.055)^2.4)
  h$white <- as.vector(lin %*% c(0.2126, 0.7152, 0.0722)) < 0.179                 # text colour with the higher contrast
  ggplot(h, aes(age, dc, fill = est)) + geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(aes(label = lab, colour = white), fontface = "bold", size = 3.2, vjust = -0.1, family = FIG_FONT) + geom_text(aes(label = ci, colour = white), size = 2.85, vjust = 1.3, family = FIG_FONT) +
    scale_fill_gradient(low = lo, high = hi, limits = c(0, max(h$est)), guide = "none") + scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(title = title, x = "Age at stroke onset", y = "mRS score at discharge") +
    th_main() + theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid.major.y = element_blank())
}
save_sub(heat("indep", "A", "#f3f6fa", C_IND) / plot_spacer() / heat("dep", "B", "#fdf1e8", "#e07a30") +
           plot_layout(heights = c(1, 0.04, 1)), "Figure4", 6.2, 5.9)

# ---- Figure S1 -------------------------------------------------------------------
nf <- co$flow[[2]]                                                             # registered, in-hospital deaths, missing discharge mRS, analyzed
bx <- function(x0, x1, y0, y1, l, bold = FALSE, fill = "white", lh = 1.12) list(annotate("rect", xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill, colour = "black", linewidth = 0.4),
  annotate("text", x = (x0 + x1) / 2, y = (y0 + y1) / 2, label = l, size = 2.75, lineheight = lh, family = FIG_FONT, fontface = if (bold) "bold" else "plain"))
sg <- function(x, y, x2, y2, a = TRUE) if (a) annotate("segment", x = x, y = y, xend = x2, yend = y2, linewidth = 0.4, arrow = arrow(length = unit(1.7, "mm"), type = "closed")) else
  annotate("path", x = c(x, x2), y = c(y, y2), linewidth = 0.4)
PER <- c("June 2007 – July 2010", "July 2010 – July 2015", "July 2015 – September 2019"); cx <- c(17, 50, 83)
s1 <- ggplot() + coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) + theme_void() + sg(50, 87, 50, 67.5) + sg(50, 77.5, 58, 77.5) + sg(50, 58, 50, 52, FALSE) + sg(17, 52, 83, 52, FALSE) +
  bx(15, 85, 86, 99.5, sprintf("Patients with ischemic stroke enrolled in the Fukuoka Stroke Registry\nStroke onset: June 2007 – September 2019\nn = %s", big(nf[1]))) +
  bx(58, 98, 72.5, 82.5, sprintf("Excluded: died during hospitalization\nn = %s", big(nf[2]))) + bx(30, 70, 57.5, 67.5, sprintf("Patients discharged alive\nn = %s", big(nf[4])), TRUE)
for (i in 1:3) { z <- chs[[i]]; cc <- sum(complete.cases(z$data[, z$tp$col])); n <- nrow(z$data)
  s1 <- s1 + sg(cx[i], 52, cx[i], 46.5) + sg(cx[i], 33, cx[i], 28.5) + bx(cx[i] - 15.8, cx[i] + 15.8, 33, 46.5, sprintf("G%d: %d-year follow-up cohort\n%s\nn = %s", i, z$H, PER[i], big(n)), TRUE, "#eef3f9") +
    bx(cx[i] - 15.8, cx[i] + 15.8, 0.5, 28.5, sprintf("Complete mRS data\nat all scheduled assessments\nthrough %d years\nn = %s\n\nMissing mRS data\nat one or more assessments\nn = %s", z$H, big(cc), big(n - cc)), lh = 0.98) }
save_sub(s1, "FigureS1", 6.27, 4.34)

# ---- Figure S2 -------------------------------------------------------------------
tl <- c("Discharge", "3 mo", "6 mo", paste(1:15, "y")); L7 <- c(LAB6, "mRS 6 (death)")
dS2 <- est %>% filter(H == 15, group %in% c("All", DC6), outcome %in% paste("mRS", 0:6)) %>%
  mutate(m = factor(ifelse(outcome == "mRS 6", L7[7], outcome), levels = rev(L7)), t = factor(match(time, sort(unique(time))), labels = tl))
stk <- function(g, title, legend = FALSE) ggplot(dS2 %>% filter(group == g), aes(t, 100 * est, fill = m)) + geom_col(width = 0.86) +
  scale_fill_manual(values = setNames(PAL, L7), breaks = rev(L7)) + scale_y_continuous(breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.01))) + labs(title = title, x = NULL, y = "Proportion (%)") +
  th() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6.5), legend.position = if (legend) "right" else "none", legend.key.width = unit(4, "mm"),
               legend.key.height = unit(4.5, "mm"), plot.title = element_text(size = if (legend) 10 else 8.5))
nn <- function(g) big(dS2$n[dS2$group == g][1])
hdB <- wrap_elements(full = grid::textGrob("B   By mRS score at discharge", x = 0.008, hjust = 0, gp = grid::gpar(fontsize = 10, fontface = "bold", fontfamily = FIG_FONT)))
rowB <- function(i) stk(DC6[i], sprintf("%s at discharge (n = %s)", LAB6[i], nn(DC6[i]))) | stk(DC6[i + 1], sprintf("%s at discharge (n = %s)", LAB6[i + 1], nn(DC6[i + 1])))
topA <- (stk("All", sprintf("A   All patients (n = %s)", nn("All")), TRUE) | plot_spacer()) + plot_layout(widths = c(1, 0.12))
save_sub(topA / hdB / rowB(1) / rowB(3) / rowB(5) + plot_layout(heights = c(1.15, 0.12, 1, 1, 1)), "FigureS2", 6.27, 9.05)

# ---- Figure S3 -------------------------------------------------------------------
G3N <- c("All" = "All patients", "Discharge mRS 0-2" = "mRS 0–2 at discharge", "Discharge mRS 3-5" = "mRS 3–5 at discharge")
dS3 <- est %>% filter(H == 15, outcome == "Alive", group %in% names(G3N)) %>% curves() %>% clamp() %>%
  inner_join(yrs$expected_curve %>% mutate(group = ifelse(group == "All patients", "All", group), expected = 100 * expected), by = c("group", "time")) %>% mutate(g = factor(G3N[group], levels = G3N))
cS3 <- setNames(c("#333333", "#2f7fd6", "#e2652a"), G3N); LT <- c("Patients with stroke", "General population (expected)")
s3p <- function(gs, title) { d <- dS3 %>% filter(group %in% gs); d$g <- droplevels(d$g); rb <- step_ribbon(as.data.frame(d %>% select(g, time, lcl, ucl)), "g")
  ggplot(d, aes(time, colour = g)) + geom_ribbon(data = rb, aes(ymin = lcl, ymax = ucl, fill = g), alpha = 0.18, colour = NA, show.legend = FALSE) +
    geom_step(aes(y = est, linetype = LT[1]), linewidth = 0.65) + geom_step(aes(y = expected, linetype = LT[2]), linewidth = 0.6) +
    scale_colour_manual(values = cS3, labels = function(b) sprintf("%s (n = %s)", b, big(d$n[match(b, d$g)]))) + scale_fill_manual(values = cS3) + scale_linetype_manual(values = setNames(c("solid", "22"), LT), breaks = LT) +
    xs() + ys() + labs(title = title, x = XT, y = "Survival probability (%)") + guides(linetype = guide_legend(order = 2, nrow = 1), colour = guide_legend(order = 1, nrow = 1)) +
    th() + theme(legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(1, 0, 0, 0)) }
save_sub(s3p("All", "A   All patients") / s3p(names(G3N)[2:3], "B   By mRS score at discharge"), "FigureS3", 4.91, 7.09)

# ---- Figure S4 -------------------------------------------------------------------
c15 <- chs[[1]]; b15 <- c15$data[, c("mrs_dc", "age", "male")]
Y15 <- readRDS(file.path(WORK_DIR, sprintf("imputations_%s.rds", c15$key)))$imps[["delta_+0.00"]]
dS4 <- bind_rows(lapply(0:5, function(k) bind_rows(lapply(AGE_LABELS, function(a) { r <- which(b15$mrs_dc == k & age_group(b15$age) == a)
  bind_rows(lapply(names(OUTC), function(o) rbind({ v <- pool_prop(rep(as.numeric(o == "Alive" || k <= 2), length(Y15)), length(r)); data.frame(time = 0, est = v[["est"]], lcl = v[["lcl"]], ucl = v[["ucl"]]) },
    do.call(rbind, lapply(seq_along(c15$tp$year), function(j) { v <- pool_prop(vapply(Y15, function(Y) mean(outcome_indicator(Y[r, j], o)), numeric(1)), length(r))
      data.frame(time = c15$tp$year[j], est = v[["est"]], lcl = v[["lcl"]], ucl = v[["ucl"]]) }))) %>% mutate(outcome = o))) %>% mutate(dc = paste("mRS", k), age = AGE_Y[[a]]) }))))
rm(Y15)
dS4 <- dS4 %>% curves() %>% clamp() %>% mutate(age = factor(age, levels = AGE_Y), dc = factor(paste0(dc, "\nat discharge")), o = factor(paste0(c(Alive = "A   ", `mRS 0-2` = "B   ")[outcome], OUTC[outcome])))
cA <- setNames(c("#1b8a6b", "#2f7fd6", "#e39b2d", "#a3224a"), AGE_Y)
save_sub(ggplot(dS4, aes(time, est, colour = age, fill = age)) + geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.6) + facet_grid(dc ~ o, switch = "y", axes = "all", axis.labels = "margins") +
  scale_colour_manual(values = cA) + scale_fill_manual(values = cA) + xs() + ys(25) + labs(x = XT, y = "Proportion (%)") + th() +
  theme(strip.placement = "outside", strip.text.x = element_text(size = 10, hjust = 0), panel.spacing.x = unit(6, "mm"), panel.spacing.y = unit(3.5, "mm")), "FigureS4", 6.27, 9.05)

# ---- Figure S6 (three cohorts) -------------------------------------------------------------------
dS5 <- est %>% filter(group %in% DC6, outcome %in% names(OUTC)) %>% curves() %>% clamp() %>%
  mutate(g = factor(sub("Discharge ", "", group), levels = LAB6, labels = paste(LAB6, "at discharge")), G = factor(c("15" = "G1", "10" = "G2", "5" = "G3")[as.character(H)]))
cG <- setNames(PAL[LAB6], paste(LAB6, "at discharge"))
s5p <- function(o, tag) ggplot(dS5 %>% filter(outcome == o), aes(time, est, colour = g, fill = g, linetype = G)) + geom_ribbon(aes(ymin = lcl, ymax = ucl), alpha = 0.13, colour = NA, show.legend = FALSE) + geom_line(linewidth = 0.55) +
  facet_wrap(~g, ncol = 3, axes = "all", axis.labels = "margins") + scale_colour_manual(values = cG, guide = "none") + scale_fill_manual(values = cG, guide = "none") + scale_linetype_manual(values = c(G1 = "solid", G2 = "42", G3 = "11")) +
  xs() + ys(25) + labs(title = paste0(tag, "   ", OUTC[[o]]), x = XT, y = "Proportion (%)") + guides(linetype = guide_legend(override.aes = list(colour = "black"))) +
  th() + theme(strip.text = element_text(size = 7.5, face = "plain"), panel.spacing = unit(3, "mm"), legend.key.width = unit(9, "mm"))
save_sub(s5p("Alive", "A") / s5p("mRS 0-2", "B") + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "FigureS6", 4.91, 7.09)
# ---- Figure S5 (individual years) -------------------------------------------------------------------
# Distribution of individual years lived independently (all imputed datasets combined) by discharge mRS and age; same time calculation as 06_years_lived.R
Y15 <- readRDS(file.path(WORK_DIR, sprintf("imputations_%s.rds", c15$key)))$imps[["delta_+0.00"]]
dt6 <- diff(c(0, c15$tp$year)); IND <- sapply(Y15, function(Y) as.vector((cbind(b15$mrs_dc, Y) <= 2) %*% ((c(dt6, 0) + c(0, dt6)) / 2)))
rm(Y15)
COL6 <- c("All ages", unname(AGE_Y)); CAT6 <- c("<1 year", "1 to <10 years", "≥10 years")
cell6 <- do.call(rbind, lapply(0:5, function(k) do.call(rbind, lapply(seq_along(COL6), function(a) {
  r <- which(b15$mrs_dc == k & (a == 1 | as.integer(age_group(b15$age)) == a - 1)); x <- as.vector(IND[r, ])
  data.frame(dc = k, age = COL6[a], n = length(r), mean = mean(x), zero = 100 * mean(x == 0), lt1 = 100 * mean(x < 1), ge10 = 100 * mean(x >= 10), from = 0:14,
             pct = 100 * as.vector(table(factor(pmin(floor(x), 14), levels = 0:14))) / length(x)) }))))   # 15.0 years is included in the last bin
cell6 <- cell6 %>% mutate(age = factor(age, levels = COL6), dcl = factor(paste0("mRS ", dc, "\nat discharge")), cat = factor(CAT6[1 + (from >= 1) + (from >= 10)], levels = CAT6))
chk6 <- cell6 %>% filter(from == 0, dc == 4, age == COL6[2])                    # values quoted in the text: never independent (0 years), <1 year, and >=10 years
message(sprintf("Discharge mRS 4, <65 years (n = %d): 0 years %.1f%%, <1 year %.1f%%, >=10 years %.1f%%", chk6$n, chk6$zero, chk6$lt1, chk6$ge10))
lab6 <- cell6 %>% filter(from == 0) %>% mutate(ml = paste0("Mean ", f1(mean), ifelse(n < 30, "†", "")))
C6 <- setNames(c(C_DEP, "#b9c3cf", C_IND), CAT6)
save_sub(ggplot(cell6, aes(from + 0.5, pct, fill = cat)) + geom_col(width = 0.88) +
  geom_segment(data = lab6, aes(x = mean, xend = mean, y = 0, yend = 100), inherit.aes = FALSE, linetype = "22", linewidth = 0.35) +
  geom_text(data = lab6, aes(x = 7.5, y = 133, label = ml), inherit.aes = FALSE, size = 2.3, family = FIG_FONT) +
  geom_text(data = lab6, aes(x = 0, y = 113, label = sprintf("%.0f%%", lt1)), inherit.aes = FALSE, hjust = 0, size = 2.4, fontface = "bold", colour = "#b8560f", family = FIG_FONT) +
  geom_text(data = lab6, aes(x = 15, y = 113, label = sprintf("%.0f%%", ge10)), inherit.aes = FALSE, hjust = 1, size = 2.4, fontface = "bold", colour = C_IND, family = FIG_FONT) +
  facet_grid(dcl ~ age, switch = "y", axes = "all", axis.labels = "margins") + scale_fill_manual(values = C6) +
  scale_x_continuous(breaks = seq(0, 15, 5), limits = c(0, 15), expand = expansion(mult = 0.02)) + scale_y_continuous(breaks = seq(0, 100, 50), limits = c(0, 140), expand = c(0, 0)) +
  labs(x = "Years lived independently over 15 years", y = "Patients (%)") + th() +
  theme(strip.placement = "outside", panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(2.5, "mm"), legend.key.width = unit(4, "mm")), "FigureS5", 6.27, 7.5)
# ---- Figure S7 (differences between cohorts, unadjusted and standardized by g-computation) -------------------------------------------------------------------
g7 <- readRDS(file.path(WORK_DIR, "gcomputation.rds"))$diff %>% filter(model == "main")
GL7 <- c("All patients" = "All patients", "Discharge mRS 0-2" = "mRS 0–2 at discharge", "Discharge mRS 3-5" = "mRS 3–5 at discharge")
PL7 <- c("G2 - G1, 5 y" = "G2 vs G1\n5 years", "G3 - G1, 5 y" = "G3 vs G1\n5 years", "G2 - G1, 10 y" = "G2 vs G1\n10 years"); AL7 <- c("Unadjusted", "Adjusted for patient characteristics and acute treatment")
d7 <- rbind(g7 %>% transmute(pair, group, outcome, est = crude, lcl = crude_lcl, ucl = crude_ucl, adj = AL7[1]), g7 %>% transmute(pair, group, outcome, est = adj, lcl = adj_lcl, ucl = adj_ucl, adj = AL7[2])) %>%
  mutate(pair = factor(PL7[pair], levels = PL7), group = factor(GL7[group], levels = rev(GL7)), adj = factor(adj, levels = AL7))
lim7 <- ceiling(max(abs(c(d7$lcl, d7$ucl))) / 2) * 2
f7 <- function(o, tag) ggplot(d7 %>% filter(outcome == o), aes(est, group, colour = adj, shape = adj)) + geom_vline(xintercept = 0, linewidth = 0.35, colour = "grey40") +
  geom_errorbar(aes(xmin = lcl, xmax = ucl), orientation = "y", width = 0.22, linewidth = 0.45, position = position_dodge(width = -0.55)) + geom_point(size = 1.8, fill = "white", position = position_dodge(width = -0.55)) +
  facet_wrap(~pair, nrow = 1) + scale_colour_manual(values = setNames(c("grey55", C_IND), AL7)) + scale_shape_manual(values = setNames(c(21, 16), AL7)) +
  scale_x_continuous(limits = c(-lim7, lim7), breaks = seq(-10, 10, 5), labels = function(x) sub("-", "−", x)) + labs(title = paste0(tag, "   ", OUTC[[o]]), x = "Difference from G1 (percentage points, 95% CI)", y = NULL) +
  th() + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#e9e9e9", linewidth = 0.25), panel.spacing.x = unit(4, "mm"))
save_sub(f7("Alive", "A") / f7("mRS 0-2", "B") + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "FigureS7", 6.27, 4.9)
message("11_submission_figures.R: ", sd_dir)

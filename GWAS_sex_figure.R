years         <- 2016:2026
curating_from <- 2024   # publication years from here on are still being added to the Catalog

tab <- read.csv("gwas_sumstats_by_sex_and_year.csv", check.names = FALSE)
tab <- tab[tab$year %in% years, ]
d <- data.frame(
  year     = as.integer(tab$year),
  papers   = tab$papers,
  analysed = tab[["Female + male analyses of the same trait (any summary statistics)"]],
  sumstats = tab$with_sumstats,
  paired   = tab[["Female + male, same trait"]],
  none     = tab[["Preliminary combined sex"]])   # no single-sex summary statistics identified
d$other <- d$sumstats - d$paired - d$none         # other sex-specific or sex-limited
d$pct   <- round(100 * d$analysed / d$papers, 1)

BLUE <- "#257de0"; OTHER_SEX <- "#d9d9d9"; NO_SINGLE_SEX <- "#a6a6a6"; LIGHTBLUE <- "#84b9f3"
TEXT <- "#191919"; TEXT2 <- "#666666"; GRID <- "#e6e6e6"

# R's pdf() prints "-" as a minus sign (a longer dash); a soft hyphen prints as a true hyphen
# there. So labels with hyphens go through lab(), which swaps them only when drawing the PDF.
for_pdf <- FALSE
lab <- function(x) if (for_pdf) gsub("-", "\u00ad", x, fixed = TRUE) else x

year_axis <- function(bp) {
  axis(1, at = bp, labels = FALSE, lwd = 0, lwd.ticks = 0.5, tcl = -0.15)   # a tick for every year
  even <- d$year %% 2 == 0
  axis(1, at = bp[even], labels = d$year[even], lwd = 0, lwd.ticks = 0.6, cex.axis = 6.5 / 7)
  box(bty = "l", lwd = 0.6, col = TEXT)
  title(xlab = "Publication year", line = 1.8)
}
header <- function(letter, title_text) {
  mtext(lab(title_text), side = 3, line = 2.3, adj = 0, col = TEXT)
  mtext(letter, side = 3, line = 2.3, adj = 0, font = 2, cex = 8 / 7,
        at = grconvertX(0.01, from = "nfc", to = "user"))
}
curating <- function(x) {   # bracket above the years still being curated (x = bar or year positions)
  i   <- which(d$year >= curating_from)
  pad <- if (all(x == d$year)) 0.4 else 0.5
  x0  <- x[min(i)] - pad; x1 <- x[max(i)] + pad
  top <- par("usr")[4]
  y0  <- top * 1.03; y1 <- top * 1.06
  segments(c(x0, x0, x1), c(y0, y1, y0), c(x0, x1, x1), c(y1, y1, y1), col = TEXT2, lwd = 0.6, xpd = NA)
  text((x0 + x1) / 2, top * 1.08, "Ongoing Catalog curation", adj = c(0.5, 0), cex = 6 / 7, col = TEXT2, xpd = NA)
}

# Two-panel figure
draw <- function() {
  layout(matrix(1:2, nrow = 1), widths = c(1, 1.5))
  par(ps = 7, family = "sans", las = 1, mgp = c(2.4, 0.45, 0), tcl = -0.25, yaxs = "i",
      lwd = 0.6, col.axis = TEXT, col.lab = TEXT, fg = TEXT)

  # a: % of publications with paired sex-stratified analyses
  par(mar = c(3, 4.6, 3.8, 1))
  bp <- barplot(d$pct, space = 0.3, ylim = c(0, 11), col = NA, border = NA, axes = FALSE)
  abline(h = seq(2, 10, 2), col = GRID, lwd = 0.4)
  barplot(d$pct, space = 0.3, col = BLUE, border = NA, axes = FALSE, add = TRUE)
  axis(2, at = seq(0, 10, 2), lwd = 0, lwd.ticks = 0.6, cex.axis = 6.5 / 7)
  year_axis(bp)
  text(bp, d$pct + 0.15, sprintf("%.1f", d$pct), adj = c(0.5, 0), cex = 6 / 7, col = TEXT)
  title(ylab = lab("GWAS publications with paired\nsex-stratified analyses (%)"))
  header("a", "Sex-stratified GWAS are increasingly catalogued")
  curating(bp)

  # b: publications with full summary statistics, by what they deposited
  par(mar = c(3, 4.6, 3.8, 12))
  m <- rbind(d$paired, d$other, d$none)
  bp <- barplot(m, space = 0.3, ylim = c(0, 200), col = NA, border = NA, axes = FALSE)
  abline(h = seq(40, 200, 40), col = GRID, lwd = 0.4)
  barplot(m, space = 0.3, col = c(BLUE, OTHER_SEX, NO_SINGLE_SEX), border = "white", axes = FALSE, add = TRUE)
  axis(2, at = seq(0, 200, 40), lwd = 0, lwd.ticks = 0.6, cex.axis = 6.5 / 7)
  year_axis(bp)
  totals <- colSums(m)
  text(bp, totals + 3, totals, adj = c(0.5, 0), cex = 6 / 7, col = TEXT2)
  # key in the right margin, in the same order as the stack (top to bottom)
  lx  <- bp[ncol(m)] + 0.9
  ly  <- c(165, 105, 45)
  key <- c("No single-sex summary\nstatistics identified",
           "Other sex-specific or\nsex-limited summary\nstatistics",
           "Paired female- and\nmale-specific summary\nstatistics")
  rect(lx, ly - 5, lx + 0.45, ly + 5, col = c(NO_SINGLE_SEX, OTHER_SEX, BLUE), border = NA, xpd = NA)
  text(lx + 0.75, ly, lab(key), adj = c(0, 0.5), col = TEXT, xpd = NA)
  title(ylab = "GWAS publications with\nfull summary statistics")
  header("b", "Paired sex-stratified summary statistics remain uncommon")
  curating(bp)
}

# One-panel figure: analysed vs shared, gap shaded
draw_gap <- function() {
  par(ps = 7, family = "sans", las = 1, mgp = c(2.4, 0.45, 0), tcl = -0.25, yaxs = "i",
      lwd = 0.6, col.axis = TEXT, col.lab = TEXT, fg = TEXT, mar = c(5.2, 3.8, 5, 7.4))
  ran    <- 100 * d$analysed / d$papers
  shared <- 100 * d$paired / d$papers
  plot(d$year, ran, type = "n", xlim = range(d$year) + c(-0.5, 0.5), ylim = c(0, 11),
       axes = FALSE, xlab = "", ylab = "")
  abline(h = seq(2, 10, 2), col = GRID, lwd = 0.4)
  polygon(c(d$year, rev(d$year)), c(ran, rev(shared)), col = adjustcolor(LIGHTBLUE, 0.35), border = NA)
  lines(d$year, ran, col = LIGHTBLUE, lwd = 1.3, lty = 2)
  points(d$year, ran, pch = 17, col = LIGHTBLUE, cex = 0.75)
  lines(d$year, shared, col = BLUE, lwd = 1.3)
  points(d$year, shared, pch = 16, col = BLUE, cex = 0.75)
  axis(2, at = seq(0, 10, 2), lwd = 0, lwd.ticks = 0.6, cex.axis = 6.5 / 7)
  axis(1, at = d$year, labels = FALSE, lwd = 0, lwd.ticks = 0.5, tcl = -0.15)
  even <- d$year %% 2 == 0
  axis(1, at = d$year[even], labels = d$year[even], lwd = 0, lwd.ticks = 0.6, cex.axis = 6.5 / 7)
  box(bty = "l", lwd = 0.6, col = TEXT)
  title(xlab = "Publication year", line = 1.8)
  title(ylab = "GWAS publications (%)")
  n <- length(d$year)
  text(d$year[n] + 0.7, ran[n], lab("Ran sex-stratified\nanalyses"), adj = c(0, 0.5), xpd = NA)
  text(d$year[n] + 0.7, shared[n], lab("Shared female- and\nmale-specific\nsummary statistics"), adj = c(0, 0.5), xpd = NA)
  text(2021.9, 3, "Analysed but\nnot shared", cex = 6 / 7, col = TEXT2)
  mtext(lab("Sex-stratified analyses are increasing,\nbut many are not shared"), side = 3, line = 2.4, adj = 0, col = TEXT)
  curating(d$year)
  mtext("The GWAS Catalog is not comprehensive: analyses that were not curated are missed,\nso these percentages are lower bounds.",
        side = 1, line = 4, adj = 0, cex = 6 / 7, col = TEXT2, at = grconvertX(0.03, from = "nfc", to = "user"))
}

for_pdf <- TRUE
pdf("gwas_sex_stratified_figure.pdf", width = 7.2, height = 2.7, pointsize = 7)
draw(); invisible(dev.off())
pdf("gwas_sex_gap_figure.pdf", width = 3.5, height = 3.1, pointsize = 7)
draw_gap(); invisible(dev.off())
for_pdf <- FALSE
png("gwas_sex_stratified_figure.png", width = 7.2, height = 2.7, units = "in", res = 600, pointsize = 7)
draw(); invisible(dev.off())
png("gwas_sex_gap_figure.png", width = 3.5, height = 3.1, units = "in", res = 600, pointsize = 7)
draw_gap(); invisible(dev.off())
message("Figures saved in ", getwd())

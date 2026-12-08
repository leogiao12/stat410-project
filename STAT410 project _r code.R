# STAT 410 | Sephora face moisturizers
# Data: Nady Inky, Sephora Products and Skincare Reviews (Kaggle, v2, CC BY 4.0).

# Data ----
script <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
csv_path <- if (is.null(script)) "product_info.csv" else file.path(dirname(script), "product_info.csv")
if (!file.exists(csv_path)) csv_path <- file.choose()
raw <- read.csv(csv_path, na.strings = "", encoding = "UTF-8", stringsAsFactors = FALSE)
name <- gsub("\u00e8", "e", tolower(raw$product_name), fixed = TRUE)
category <- with(raw, primary_category == "Skincare" & secondary_category == "Moisturizers" &
                      tertiary_category %in% c("Moisturizers", "Night Creams"))
face <- grepl("\\b(creams?|cremes?|moisturi[sz]ers?)\\b", name, perl = TRUE)
body <- grepl("\\b(body|hand|foot|shave)\\b", name, perl = TRUE)
rows <- which(category & face & !body)
cols <- c("product_id", "brand_name", "product_name", "price_usd", "size",
          "primary_category", "secondary_category", "tertiary_category", "highlights")
products <- data.frame(row = seq_along(rows), source_row = rows, raw[rows, cols])

price <- products$price_usd
N <- length(price)
n <- 39
full_mean <- mean(price)
cat("Products:", N, "   Mean price (USD):", round(full_mean, 2), "\n")
project_results <- list()

# Groups ----
name <- tolower(products$product_name)
group <- rep("Other", N)
group[grepl("\\bcreams?\\b", name, perl = TRUE)] <- "Cream"
group[grepl("\\bgels?\\b", name, perl = TRUE)] <- "Gel"
by_name <- factor(group, levels = c("Cream", "Gel", "Other"))

label <- trimws(products$highlights)
group <- rep("Other highlights", N)
group[is.na(label) | label %in% c("", "[]")] <- "No highlights"
group[grepl("'Good for: Dryness'", label, fixed = TRUE)] <- "Dryness"
by_label <- factor(group, levels = c("Dryness", "Other highlights", "No highlights"))

# Systematic sampling ----
start <- 1 + (seq_len(N) - 1) %% 54
columns <- split(seq_len(N), start)
totals <- sapply(columns, function(i) sum(price[i]))
long <- 1:27
short <- 28:54
sys_var <- function(a, b) (27 / N)^2 * (1 - 3 / 27) / 3 * (var(a) + var(b))
exact_sys <- sys_var(totals[long], totals[short])

# All possible starts ----
long_means <- combn(long, 3, function(j) sum(totals[j]) / n)
short_means <- combn(short, 3, function(j) sum(totals[j]) / n)
pop_var <- function(x) mean((x - mean(x))^2)
stopifnot(abs(pop_var(long_means) + pop_var(short_means) - exact_sys) < 1e-8,
          abs(mean(long_means) + mean(short_means) - full_mean) < 1e-8)

all_starts <- data.frame(start = 1:54, band = rep(c("1-27", "28-54"), each = 27),
                         length = lengths(columns), total = totals, mean = totals / lengths(columns))
project_results$AllStarts <- all_starts

# Stratified sampling ----
make_strata <- function(group) {
  rows <- split(seq_len(N), group)
  size <- lengths(rows)
  weight <- size / N
  target <- n * weight
  take <- floor(target)
  extra <- head(order(target - take, decreasing = TRUE), n - sum(take))
  take[extra] <- take[extra] + 1
  multiplier <- weight^2 * (1 - take / size) / take
  list(rows = rows, size = size, take = take, weight = weight, multiplier = multiplier,
       exact_var = sum(multiplier * sapply(rows, function(i) var(price[i]))))
}
name_plan <- make_strata(by_name)
label_plan <- make_strata(by_label)

draw_strata <- function(plan) {
  rows <- lapply(seq_along(plan$rows), function(h) sample(plan$rows[[h]], plan$take[h]))
  means <- sapply(rows, function(i) mean(price[i]))
  vars <- sapply(rows, function(i) var(price[i]))
  list(rows = unlist(rows), means = means, estimate = sum(plan$weight * means),
       variance = sum(plan$multiplier * vars))
}

# 10,000 samples ----
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(410)
B <- 10000
methods <- c("Systematic", "Name", "Dryness")
estimates <- variances <- matrix(NA_real_, B, 3, dimnames = list(NULL, methods))
for (i in seq_len(B)) {
  a <- sample(long, 3)
  b <- sample(short, 3)
  s1 <- draw_strata(name_plan)
  s2 <- draw_strata(label_plan)
  estimates[i, ] <- c(sum(totals[c(a, b)]) / n, s1$estimate, s2$estimate)
  variances[i, ] <- c(sys_var(totals[a], totals[b]), s1$variance, s2$variance)
  if (i == 1) {
    first_starts <- c(a, b)
    first_name <- s1
    first_label <- s2
  }
}
project_results$Draws <- data.frame(draw = seq_len(B), estimates)

# First sample ----
project_results$SelectedStarts <- all_starts[first_starts, ]
strata_table <- function(method, plan, sample) {
  data.frame(method = method, stratum = names(plan$rows), N = plan$size, n = plan$take,
             weight = plan$weight, pop_mean = sapply(plan$rows, function(i) mean(price[i])),
             pop_sd = sapply(plan$rows, function(i) sd(price[i])), sample_mean = sample$means,
             contribution = plan$weight * sample$means)
}
project_results$Strata <- rbind(strata_table("Name", name_plan, first_name),
                 strata_table("Dryness", label_plan, first_label))
print(project_results$Strata[c("method", "stratum", "N", "n", "weight", "pop_mean")],
      digits = 4, row.names = FALSE)
project_results$SelectionAudit <- data.frame(row = products$row, product_id = products$product_id,
                      group_name = by_name, group_dryness = by_label, start = start,
                      systematic_draw1 = start %in% first_starts,
                      name_draw1 = products$row %in% first_name$rows,
                      dryness_draw1 = products$row %in% first_label$rows)

# Comparison ----
exact <- c(exact_sys, name_plan$exact_var, label_plan$exact_var)
comparison <- data.frame(method = methods, first_estimate = estimates[1, ],
                         first_est_var = variances[1, ], mc_mean = colMeans(estimates),
                         mc_bias = colMeans(estimates) - full_mean, mc_variance = apply(estimates, 2, var),
                         exact_variance = exact, exact_se = sqrt(exact), mean_est_var = colMeans(variances))
project_results$Comparison <- comparison
print(comparison[c("method", "first_estimate", "mc_mean", "mc_bias")],
      digits = 4, row.names = FALSE)
print(comparison[c("method", "first_est_var", "mean_est_var", "mc_variance", "exact_variance", "exact_se")],
      digits = 4, row.names = FALSE)

# List order ----
log_price <- log(price)
lags <- 1:162
correlations <- sapply(lags, function(k) cor(head(log_price, -k), tail(log_price, -k)))
project_results$OrderCheck <- data.frame(lag = lags, log_price_r = correlations)
brand <- products$brand_name
same_brand <- head(brand, -1) == tail(brand, -1)
set.seed(411)
shuffled <- replicate(2000, {
  prices <- sample(price)
  t <- sapply(columns, function(i) sum(prices[i]))
  sys_var(t[long], t[short])
})
metric <- c("full_list_mean", "n_brands", "n_adjacent_same_brand", "frac_adjacent_same_brand",
            "lag54", "lag108", "lag162", "reordered_var_2.5pct", "reordered_var_median",
            "reordered_var_97.5pct", "share_reorderings_at_or_below_observed")
value <- c(full_mean, length(unique(brand)), sum(same_brand), mean(same_brand),
           correlations[c(54, 108, 162)], quantile(shuffled, c(.025, .5, .975)),
           mean(shuffled <= exact_sys))
project_results$Diagnostics <- data.frame(metric, value)

# Plot settings
y <- products$price_usd
N <- length(y)
mu <- full_mean
starts <- sort(project_results$SelectedStarts$start)
comparison <- project_results$Comparison
draws <- project_results$Draws
ink <- "#222822"
muted <- "#4D564F"
light <- "#DEE2DB"
teal <- "#236A62"
ochre <- "#995A26"
slate <- "#496381"

panel <- function(x, y) {
  plot.new()
  plot.window(x, y, xaxs = "i", yaxs = "i")
}

new_figure <- function(panels = matrix(1L), heights = rep(1, nrow(panels))) {
  layout(panels, heights = heights)
  size <- min(1, dev.size("in")[1] / 6.45, dev.size("in")[2] / 3.5)
  par(family = "sans", las = 1, mar = c(0, 0, 0, 0), mgp = c(1.7, .4, 0),
      tcl = -.17, cex = size, mex = size, cex.axis = .86, col.axis = muted,
      fg = ink, col = ink, lend = "butt")
}

# Figure 1: Price bands
{
  new_figure()
  par(mar = c(2.7, 3.15, .55, .45))
  labs <- c("0-<25", "25-<50", "50-<75", "75-<100", "100-<150", "150-<200", "200+")
  v <- as.integer(table(cut(y, c(0, 25, 50, 75, 100, 150, 200, Inf), right = FALSE)))
  top <- ceiling((max(v)+8)/20)*20
  panel(c(.48, 7.52), c(0, top))
  ticks <- seq(0, top, 20)
  abline(h = ticks, col = light, lwd = .65)
  rect((1:7)-.31, 0, (1:7)+.31, v, col = teal, border = NA)
  text(1:7, v+top*.05, v, cex = .91)
  axis(1, at = 1:7, labels = labs, tick = FALSE, line = -.25, cex.axis = .88)
  axis(2, at = ticks, tick = FALSE, line = -.1)
  abline(h = 0, col = muted, lwd = .7)
  mtext("Price band (USD)", 1, 1.65, cex = .96)
  mtext("Products", 2, 2.15, las = 0, cex = .96)
}

# Figure 2: Six systematic starts
{
  new_figure(matrix(1:2, ncol = 1), heights = c(.34, .66))
  par(mar = c(.1, .2, 0, .2))
  panel(c(0, 100), c(0, 1))
  text(0, .9, "A   Add 54 to each row number", adj = 0, font = 2, cex = 1.02)
  row <- function(k, yy) {
    ix <- seq(k, N, by = 54)
    xs <- seq(16, 92, length.out = 7)[seq_along(ix)]
    text(0, yy, paste0("Start ", k), adj = 0, cex = .96)
    for (i in seq_len(length(ix) - 1)) {
      arrows(xs[i]+3.8, yy, xs[i+1]-3.8, yy, length = .053, angle = 28, col = muted, lwd = .8)
    }
    text(xs, yy, ix, cex = .99, col = teal, font = 2)
  }
  row(1, .56)
  row(28, .24)
  par(mar = c(2.6, 3.30, 2.15, .48))
  panel(c(.15, 54.84), c(.72, 7.42))
  mtext("B   Follow the six selected starts", 3, line = .79, at = .15, adj = 0, font = 2, cex = 1.02)
  lengths_by_start <- ifelse(1:54<=27, 7, 6)
  segments(1:54, 1, 1:54, lengths_by_start, col = "#A6B2AA", lwd = .80)
  abline(v = 27.5, col = "#C6C9C2", lty = 3, lwd = .75)
  i <- seq_len(length(starts)-1)
  segments(starts[i], lengths_by_start[starts[i]], starts[i+1], 1, col = ochre, lty = "42", lwd = 1.14)
  start_id <- 1+(seq_len(N)-1)%%54
  level <- 1+(seq_len(N)-1)%/%54
  points(start_id, level, pch = 16, col = "#8D9D93", cex = .5)
  segments(starts, 1, starts, lengths_by_start[starts], col = teal, lwd = 2.25)
  chosen <- start_id %in% starts
  points(start_id[chosen], level[chosen], pch = 21, bg = teal, col = "white", lwd = .34, cex = .86)
  axis(2, at = 1:7, tick = FALSE)
  axis(1, at = c(1, 9, 18, 27, 36, 45, 54), lwd = 0, lwd.ticks = .7)
  mtext("Starting position in the saved list", 1, 1.62, cex = .92)
  mtext("Position within start", 2, 2.05, las = 0, cex = .92)
}

# Figure 3: Correlation by row spacing
{
  new_figure()
  par(mar = c(2.55, 3.6, .35, .45))
  lag <- 54*(1:3)
  r <- project_results$OrderCheck$log_price_r[lag]
  panel(c(.42, 3.58), c(-.14, .265))
  ticks_y <- c(-.1, 0, .1, .2)
  abline(h = ticks_y, col = light, lwd = .75)
  rect(1:3-.32, pmin(0, r), 1:3+.32, pmax(0, r), col = teal, border = NA)
  abline(h = 0, col = muted, lwd = .85)
  text(1:3, r+ifelse(r>0, .025, -.027), sprintf("%+.3f", r), cex = .96, font = 2)
  axis(1, at = 1:3, labels = lag, tick = FALSE)
  axis(2, at = ticks_y, labels = sprintf("%.1f", ticks_y), tick = FALSE)
  mtext("Row spacing (lag)", 1, 1.60, cex = .95)
  mtext("Log-price correlation", 2, 2.55, las = 0, cex = .95)
}

# Figure 4: First systematic sample and full-list mean
{
  new_figure()
  par(mar = c(2.55, 7.55, .2, 1.35))
  a <- c(comparison$first_estimate[comparison$method == "Systematic"], mu)
  z <- c(2, 1)
  x0 <- floor((min(a)-.1)*5)/5
  x1 <- ceiling((max(a)+.13)*5)/5
  panel(c(x0, x1), c(.45, 2.55))
  xt <- seq(x0, x1, by = .2)
  abline(v = xt, col = light, lwd = .75)
  rect(x0, z-.20, a, z+.20, col = c(teal, "#69756E"), border = NA)
  text(a+.035, z, sprintf("$%.2f", a), adj = 0, cex = .95, font = 2)
  axis(2, z, labels = c("Systematic sample", "Full list"), tick = FALSE)
  axis(1, xt, labels = sprintf("%.1f", xt), lwd = 0, lwd.ticks = .7)
  mtext("Mean listed price (USD; zoomed axis)", 1, 1.62, cex = .94)
}

# Figure 6: Running mean across 10,000 draws
{
  new_figure(matrix(1:2, ncol = 1), heights = c(.85, .15))
  par(mar = c(2.05, 3.7, .4, 1.78))
  dat <- as.matrix(draws[c("Systematic", "Name", "Dryness")])
  j <- seq_len(nrow(dat))
  yy <- apply(dat, 2, cumsum)/j
  lim <- range(yy, mu)
  lim <- lim+c(-.07, .08)*diff(lim)
  panel(log10(c(1, max(j))), lim)
  ticks_y <- pretty(lim, 5)
  ticks_y <- ticks_y[ticks_y>=lim[1]&ticks_y<=lim[2]]
  abline(h = ticks_y, col = light, lwd = .7)
  tick <- c(1, 10, 100, 1000, 10000)
  colors <- c(teal, slate, ochre)
  styles <- c(1, 2, 3)
  for (k in 1:3) lines(log10(j), yy[, k], col = colors[k], lty = styles[k], lwd = 1.5)
  abline(h = mu, col = ink, lty = 5, lwd = 1.06)
  axis(1, log10(tick), c("1", "10", "100", "1,000", "10,000"), lwd = 0, lwd.ticks = .7)
  axis(2, ticks_y, tick = FALSE)
  mtext("Number of draws (log scale)", 1, 1.28, cex = .95)
  mtext("Running mean (USD)", 2, 2.55, las = 0, cex = .95)
  par(mar = c(0, 0, 0, 0))
  panel(c(0, 1), c(0, 1))
  legend("center", horiz = TRUE, legend = c("Systematic", "Name strata", "Highlight strata", "Full list"),
         col = c(colors, ink), lty = c(styles, 5), lwd = 1.5, bty = "n",
         cex = .82, x.intersp = .65, seg.len = 2)
}


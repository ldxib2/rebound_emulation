library(mgcv)

# Paths & setup: source setup_paths.R (same folder) ---------------------------
# Sets cfg (all absolute paths + config.json blocks) - see setup_paths.R header.
source(file.path(this.path::this.dir(), "..", "setup_paths.R"))

## ---- Config ----------------------------------------------------------------
data_path    <- file.path(cfg$data_predictions_dir, "preds_qmc_GtCO2.csv")
emulator_dir <- cfg$data_emulators_gams_dir   # bam_/gam_ surrogate models live in emulators/gams/
fig_dir      <- cfg$data_figures_dir
sampler      <- cfg$vars$sampler
emulator_id  <- "em_Diff_GtCO2"
n_sample     <- 100000L
seed         <- 123
top_n        <- 15
trace        <- FALSE

## ---- Data -------------------------------------------------------------------
data <- read.csv(data_path)

# subset data to remove factor vars created
dat <- data[data$emulator == emulator_id, c(1:10)] # subset on emulator then remove cols
# come back here when we want to sample from emulator uncertainty
 

set.seed(seed)
samp <- dat
# smaller sampling not neccessary after subsetting
#samp <- samp[sample(nrow(samp), min(n_sample, nrow(samp))), ]
row.names(samp) <- NULL

## ---- Formula ----------------------------------------------------------------
x <- setdiff(names(samp), "prediction")
f <- reformulate(
  c(sprintf("s(%s)", x),
    combn(x, 2, FUN = \(z) sprintf("ti(%s,%s)", z[1], z[2]))),
  response = "prediction"
)

## ---- Sobol-style variance shares --------------------------------------------
# Evaluated explicitly on `newdata` so both models are decomposed over the
# same sample. `normalize = TRUE` rescales shares to sum to 1 (approximate).
sobol <- function(model, newdata, normalize = FALSE) {
  th   <- as.data.frame(predict(model, newdata = newdata, type = "terms"))
  yhat <- predict(model, newdata = newdata, type = "response")
  S <- vapply(th, var, numeric(1)) / var(yhat)
  if (normalize) S / sum(S) else S
}

## ---- Fit once, then reuse saved models --------------------------------------
load_or_fit <- function(path, fit, ...) {
  if (file.exists(path)) return(readRDS(path))
  m <- fit(...)
  saveRDS(m, path)
  m
}

b <- load_or_fit(file.path(emulator_dir, paste0("bam_model_", emulator_id, ".rds")), bam, f, data = samp,
                 method = "fREML", discrete = TRUE, select = TRUE,
                 nthreads = max(1, parallel::detectCores() - 1),
                 control = gam.control(trace = trace))
# n <- load_or_fit(file.path(emulator_dir, "gam_model.rds"), gam, f, data = samp,
#                  method = "REML", select = TRUE,
#                  control = gam.control(trace = trace))

## ---- Results table ----------------------------------------------------------
#S_gam <- sobol(n, samp)
S_bam <- sobol(b, samp)

res <- data.frame(
  term = names(S_bam),
  #gam  = unname(S_gam[names(S_bam)]),   # align by term name, not position
  bam  = unname(S_bam)
)
res$effect    <- ifelse(grepl("^ti\\(", res$term), "interaction", "main")
#res$variables <- gsub("^(s|ti)\\((.*)\\)$", "\\2", res$term)
#res$mean      <- (res$gam + res$bam) / 2
res <- res[order(-res$bam),] #, -res$gam), ]
res$rank <- seq_len(nrow(res))
#res <- res[, c("rank", "term", "effect", "variables", "gam", "bam", "mean")]

head(res, top_n)

# Table-ready: percentages + CSV export
res_pct <- res
#res_pct$gam  <- sprintf("%5.1f%%", 100 * res_pct$gam)
res_pct$bam  <- sprintf("%5.1f%%", 100 * res_pct$bam)
#res_pct$mean <- sprintf("%5.1f%%", 100 * res_pct$mean)
write.csv(res_pct, file.path(fig_dir, paste0(emulator_id,"_", sampler,
                                            "_",  "sobol_indices.csv")), row.names = FALSE)

## ---- Main vs interaction shares ---------------------------------------------
aggregate(cbind(bam) ~ effect, data = res, FUN = sum)

## ---- Agreement between the two fits -----------------------------------------
#with(res, cor(gam, bam))
#max(abs(res$gam - res$bam))
#plot(res$gam, res$bam); abline(0, 1)

## ---- Sanity checks ----------------------------------------------------------
# Shares of var(predictions); sums to ~1 only if terms are orthogonal over the
# sample (i.e. inputs sampled independently). Here inputs come from data, so
# ~0.6 is expected -- the decomposition is approximate.
#sum(res$gam); sum(res$bam)

#summary(n)$r.sq; summary(n)$dev.expl
summary(b)$r.sq; summary(b)$dev.expl

s <- summary(b)$s.table
s[order(-s[, "edf"]), ]     # wiggliest terms

b$sp; sum(b$edf); b$gcv.ubre; b$converged

## ---- Rank stability across subsamples (optional) -----------------------------
top_terms_by_seed <- function(sd, m = 20000) {
  set.seed(sd)
  names(sort(sobol(b, samp[sample(nrow(samp), m), ]), decreasing = TRUE))[1:10]
}
lapply(c(1, 2, 3), top_terms_by_seed)

## ---- Plots ------------------------------------------------------------------
plot(b, pages = 6, scale = 0)
par(mfrow = c(1, 1),
    mar = c(4, 4, 2, 1),      # inner margins: bottom, left, top, right (lines)
    oma = c(0, 0, 2, 0))  
vis.gam(b, view = c("trans_turnover", "trans_rebound"), plot.type = "persp")
vis.gam(b, view = c("heat_rebound", "trans_rebound"),     plot.type = "contour")
vis.gam(b, view = c("trans_rebound", "trans_turnover"),     plot.type = "contour")

labels <- vapply(b$smooth, `[[`, character(1), "label")
plot(b, select = match(res$term[1], labels))
gam.check(b)

# WGCNA: depth-dependent temporal trajectories
# Run from the wgcna directory. Reuses the existing network (no reconstruction).

library(dplyr)
library(tidyr)
library(ggplot2)
library(splines)
library(lme4)
library(lmerTest)

setwd("/home/gospozha/haifa/hiba/sp_align/wgcna")

#### load WGCNA and updated metadata ####
load("WGCNA.zoox.Rdata")
newMeta <- read.csv("../MetaData_cluster_genet.csv", colClasses = "character",
                    na.strings = c("", "NA"))

out <- "WGCNA_splines_manuscript"
dir.create(out, showWarnings = FALSE)

MEs <- as.data.frame(bwnet$MEs)
modules <- setdiff(colnames(MEs), "ME0")
modules <- modules[order(as.integer(sub("ME", "", modules)))]
ids <- rownames(MEs)
stopifnot(!anyDuplicated(ids), !anyDuplicated(newMeta$id),
          identical(ids, rownames(datExpr)),
          setequal(ids, as.character(MetaData$id)))

# Match by sample ID, retaining only samples used for the network.
idx <- match(ids, newMeta$id)
stopifnot(!anyNA(idx))
meta <- newMeta[idx, , drop = FALSE]
old <- MetaData[match(ids, as.character(MetaData$id)), , drop = FALSE]
for (v in c("depth", "month", "species")) {
  stopifnot(identical(as.character(old[[v]]), meta[[v]]))
}
stopifnot(!anyNA(meta$genet_id), all(nzchar(meta$genet_id)))

months <- c("Dec", "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul",
            "Aug", "Sep", "Oct", "Nov")
meta$depth <- factor(meta$depth, levels = c("5", "10", "25", "40"))
meta$month <- factor(meta$month, levels = months)
meta$month_num <- match(meta$month, months)
meta$cluster <- factor(meta$cluster)
meta$species <- factor(meta$species) # morphotype, not a technical batch
meta$genet_id <- factor(meta$genet_id)
stopifnot(!anyNA(meta$depth), !anyNA(meta$month_num))

# Standardize each eigengene across ALL retained network samples, as before.
# Do not standardize separately by depth: this would remove amplitude differences.
stopifnot(length(modules) > 0, all(is.finite(as.matrix(MEs[, modules]))),
          all(sapply(MEs[, modules, drop = FALSE], sd) > 0))
MEdata <- cbind(meta, as.data.frame(scale(MEs[, modules, drop = FALSE])))

# Check metadata completeness
stopifnot(!anyNA(MEdata[, c(
  "depth", "month_num", "species", "genet_id", "cluster"
)]))

MEdata <- droplevels(MEdata)

# Check temporal coverage and cluster distribution
table(MEdata$depth, MEdata$month)
table(MEdata$depth, MEdata$cluster)
table(MEdata$month, MEdata$cluster)
rownames(MEdata) <- MEdata$id

print(table(MEdata$depth, MEdata$cluster))
print(table(MEdata$depth, MEdata$species))
print(table(MEdata$depth, MEdata$month))
print(c(samples = nrow(MEdata), genets = nlevels(MEdata$genet_id),
        replicated_genets = sum(table(MEdata$genet_id) > 1)))
stopifnot(nlevels(MEdata$depth) == 4, nlevels(MEdata$species) == 2,
          any(table(MEdata$genet_id) > 1),
          all(tapply(as.character(MEdata$cluster), MEdata$genet_id,
                     function(x) length(unique(x))) == 1))
write.csv(MEdata[, c("id", "depth", "month", "cluster", "species", "genet_id")],
          file.path(out, "included_samples.csv"), row.names = FALSE)

#### natural spline basis ####
# Same four df and equally weighted month positions as the sensitivity script.
# Noncyclic spline: no assumption that November joins December.
B <- ns(1:12, df = 4, Boundary.knots = c(1, 12))
colnames(B) <- paste0("sp", 1:4)
# Restrict predictions to the observed time range common to all depths.
lo <- max(tapply(MEdata$month_num, MEdata$depth, min))
hi <- min(tapply(MEdata$month_num, MEdata$depth, max))
stopifnot(hi > lo, all(rowSums(table(MEdata$depth, MEdata$month) > 0) >= 5))
grid <- seq(lo, hi, length.out = 221)
# Center spline columns over the common prediction grid: the depth main
# effect now tests time-averaged differences at the same covariate values.
Bmean <- colMeans(predict(B, newx = grid))
add_splines <- function(d) {
  sp <- sweep(predict(B, newx = d$month_num), 2, Bmean, "-")
  colnames(sp) <- colnames(B)
  cbind(d, sp)
}
MEdata <- add_splines(MEdata)

fixed <- ~ depth * (sp1 + sp2 + sp3 + sp4) + cluster + species
X <- model.matrix(fixed, MEdata)
print(c(parameters = ncol(X), rank = qr(X)$rank))
stopifnot(qr(X)$rank == ncol(X), nrow(X) > ncol(X))

#### model for each module ####
# One REML mixed model per ME. All tests below are joint Satterthwaite F-tests
# from this same model (no mixing likelihood ratio and F-tests).
models <- setNames(lapply(modules, function(me) {
  lmerTest::lmer(as.formula(paste(me, "~ depth * (sp1 + sp2 + sp3 + sp4) +",
                         "cluster + species + (1 | genet_id)")),
       data = MEdata, REML = TRUE, na.action = na.fail,
       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000)))
}), modules)

# Singular fits are retained; stop on other convergence problems.
diagnostics <- bind_rows(lapply(modules, function(me) {
  fit <- models[[me]]
  msg <- fit@optinfo$conv$lme4$messages
  msg <- msg[!grepl("boundary \\(singular\\) fit", msg)]
  opt <- fit@optinfo$conv$opt
  gv <- as.numeric(VarCorr(fit)$genet_id[1, 1])
  data.frame(Module = me, singular = isSingular(fit),
             ICC = gv / (gv + sigma(fit)^2),
             convergence_issue = length(msg) > 0 || any(opt != 0))
}))
write.csv(diagnostics, file.path(out, "model_diagnostics.csv"), row.names = FALSE)
stopifnot(!any(diagnostics$convergence_issue))

# Test a joint linear hypothesis L %*% beta = 0.
# Keep independent rows only (e.g. a spline curve has just four temporal df).
F_test <- function(fit, L) {
  
  # Obtain an orthonormal basis for the contrast matrix
  s <- svd(L)
  
  keep <- s$d > max(s$d) * 1e-8
  
  L <- t(s$v[, keep, drop = FALSE])
  
  # Joint Satterthwaite F-test
  a <- lmerTest::contestMD(
    fit, L,
    ddf = "Satterthwaite"
  )
  
  data.frame(
    F = a[["F value"]],
    NumDF = a[["NumDF"]],
    DenDF = a[["DenDF"]],
    P = a[["Pr(>F)"]]
  )
}

#### module-trait associations ####
# Time: all spline coefficients, including depth interactions.
# Interaction: do centered trajectories differ between depths?
# Depth_mean: time-averaged depth differences conditional on cluster/morphotype.
# Depth_overall: any depth difference (mean and/or trajectory).
cn <- colnames(X)
I <- diag(ncol(X))
colnames(I) <- cn
time <- grepl("sp[1-4]", cn)
inter <- grepl(":", cn) & time
depth_mean <- grepl("^depth", cn) & !inter
contrasts <- list(Time = I[time, , drop = FALSE],
                  Interaction = I[inter, , drop = FALSE],
                  Depth_mean = I[depth_mean, , drop = FALSE],
                  Depth_overall = I[depth_mean | inter, , drop = FALSE],
                  Cluster = I[grepl("^cluster", cn), , drop = FALSE],
                  Morphotype = I[grepl("^species", cn), , drop = FALSE])

results <- bind_rows(lapply(modules, function(me) {
  fit <- models[[me]]
  stopifnot(identical(names(fixef(fit)), cn))
  bind_rows(lapply(names(contrasts), function(trait) {
    cbind(Module = me, Trait = trait, F_test(fit, contrasts[[trait]]))
  }))
})) %>%
  group_by(Trait) %>% mutate(FDR = p.adjust(P, "BH")) %>% ungroup()

module_tests <- results %>%
  pivot_wider(names_from = Trait, values_from = c(P, FDR, F, NumDF, DenDF),
              names_glue = "{.value}_{Trait}") %>%
  left_join(diagnostics, by = "Module") %>%
  mutate(Pattern = case_when(
    is.na(FDR_Time) | is.na(FDR_Interaction) ~ "Unresolved",
    FDR_Interaction < 0.05 ~ "Depth-specific trajectory",
    FDR_Time < 0.05 ~ "Temporal; no detected depth interaction",
    !is.na(FDR_Time) & !is.na(FDR_Interaction) ~ "No detected temporal variation",
    TRUE ~ "Unresolved")) %>%
  arrange(FDR_Interaction)
write.csv(module_tests, file.path(out, "module_tests.csv"), row.names = FALSE)
print(module_tests %>% select(Module, FDR_Time, FDR_Interaction, FDR_Depth_mean,
                              FDR_Cluster, FDR_Morphotype, ICC, singular, Pattern))

#### fitted trajectories ####
# Fixed-effect (population-level) predictions, not genet-specific predictions.
# For raw curves, average over each depth's observed cluster/morphotype mix,
# held constant over time. Raw offsets may therefore reflect that composition.
# Centered curves remove ALL additive offsets, retaining shape and amplitude.
depths <- levels(MEdata$depth)
Xpred <- setNames(lapply(depths, function(d) {
  z <- MEdata[MEdata$depth == d, c("depth", "cluster", "species")]
  pred <- z[rep(seq_len(nrow(z)), times = length(grid)), ]
  pred$month_num <- rep(grid, each = nrow(z))
  pred <- add_splines(pred)
  xx <- model.matrix(fixed, pred, contrasts.arg = attr(X, "contrasts"))
  stopifnot(identical(colnames(xx), cn))
  rowsum(xx, rep(seq_along(grid), each = nrow(z)), reorder = FALSE) / nrow(z)
}), depths)
Xcentered <- lapply(Xpred, function(x) sweep(x, 2, colMeans(x), "-"))

# Approximate pointwise 95% confidence intervals of the fitted mean.
curve <- function(fit, xx) {
  est <- drop(xx %*% fixef(fit))
  se <- sqrt(pmax(0, rowSums((xx %*% as.matrix(vcov(fit))) * xx)))
  data.frame(Fit = est, Lower = est - 1.96 * se, Upper = est + 1.96 * se)
}
pred_long <- bind_rows(lapply(modules, function(me) {
  bind_rows(lapply(depths, function(d) {
    raw <- curve(models[[me]], Xpred[[d]])
    centered <- curve(models[[me]], Xcentered[[d]])
    data.frame(Module = me, depth = d, month_num = grid, raw,
               Centered = centered$Fit, Centered_lo = centered$Lower,
               Centered_hi = centered$Upper)
  }))
}))
write.csv(pred_long, file.path(out, "fitted_trajectories.csv"), row.names = FALSE)

#### temporal variation within each depth ####
within_depth <- bind_rows(lapply(modules, function(me) {
  bind_rows(lapply(depths, function(d) {
    y <- drop(Xcentered[[d]] %*% fixef(models[[me]]))
    cbind(Module = me, depth = d, F_test(models[[me]], Xcentered[[d]]),
          Amplitude = diff(range(y)), Peak_month = grid[which.max(y)],
          Peak_at_edge = which.max(y) %in% c(1, length(grid)))
  }))
})) %>% mutate(FDR = p.adjust(P, "BH")) # all modules x depths
write.csv(within_depth, file.path(out, "within_depth_tests.csv"), row.names = FALSE)

#### compare trajectories between depths ####
# Positive lag: depth B follows depth A later in time. Compare the same
# central window for every lag; no circular shifts or extrapolation.
# Lag and peak estimates are descriptive, NOT statistical tests of delay.
cor_safe <- function(a, b) {
  if (any(!is.finite(a)) || any(!is.finite(b)) ||
      sd(a) < 1e-8 || sd(b) < 1e-8) return(NA_real_)
  cor(a, b)
}
lag_summary <- function(a, b) {
  t <- grid[grid >= lo + 2 & grid <= hi - 2]
  lags <- seq(-2, 2, by = 0.1)
  if (length(t) < 10 || diff(range(t)) < 3)
    return(data.frame(Lag_months = NA_real_, R_zero_window = NA_real_,
                      R_shifted = NA_real_, Lag_at_limit = NA))
  aa <- approx(grid, a, xout = t)$y
  r <- sapply(lags, function(l) cor_safe(aa, approx(grid, b, xout = t + l)$y))
  if (all(is.na(r))) j <- NA_integer_ else {
    best <- which(r >= max(r, na.rm = TRUE) - 1e-8)
    j <- best[which.min(abs(lags[best]))]
  }
  data.frame(Lag_months = lags[j], R_zero_window = r[which.min(abs(lags))],
             R_shifted = r[j], Lag_at_limit = abs(lags[j]) >= 1.95)
}

pairs <- combn(depths, 2, simplify = FALSE)
pairwise <- bind_rows(lapply(modules, function(me) {
  fit <- models[[me]]
  bind_rows(lapply(pairs, function(p) {
    xa <- Xcentered[[p[1]]]; xb <- Xcentered[[p[2]]]
    a <- drop(xa %*% fixef(fit)); b <- drop(xb %*% fixef(fit))
    cbind(Module = me, Depth_A = p[1], Depth_B = p[2], F_test(fit, xb - xa),
          Correlation = cor_safe(a, b), RMSE = sqrt(mean((a - b)^2)),
          Amplitude_A = diff(range(a)), Amplitude_B = diff(range(b)),
          Peak_difference_B_A = grid[which.max(b)] - grid[which.max(a)],
          Peak_at_edge = any(c(which.max(a), which.max(b)) %in% c(1, length(grid))),
          lag_summary(a, b))
  }))
})) %>% mutate(FDR = p.adjust(P, "BH")) %>% # all modules x depth pairs
  arrange(Module, FDR)
write.csv(pairwise, file.path(out, "pairwise_trajectory_comparison.csv"), row.names = FALSE)

#### visualize results ####
results$Module <- factor(results$Module, levels = rev(modules))
p <- ggplot(results, aes(Trait, Module, fill = -log10(pmax(FDR, 1e-16)))) +
  geom_tile(color = "white") + geom_text(aes(label = ifelse(FDR < 0.05, "*", ""))) +
  scale_fill_gradient(low = "white", high = "#313695", name = "-log10(FDR)") +
  labs(x = NULL, y = NULL) + theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out, "module_tests_heatmap.pdf"), p, width = 8, height = 6)

depth_colors <- c("5" = "#D55E00", "10" = "#0072B2", "25" = "#009E73", "40" = "#8172B3")
pred_long$Module <- factor(pred_long$Module, levels = modules)
p <- ggplot(pred_long, aes(month_num, Centered, color = depth, fill = depth)) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_ribbon(aes(ymin = Centered_lo, ymax = Centered_hi), alpha = 0.10, color = NA) +
  geom_line(linewidth = 0.8) + facet_wrap(~ Module, ncol = 3, scales = "free_y") +
  scale_color_manual(values = depth_colors) + scale_fill_manual(values = depth_colors) +
  scale_x_continuous(breaks = 1:12, labels = months) +
  labs(x = "Month", y = "Centered module eigengene (SD)", color = "Depth (m)", fill = "Depth (m)") +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
                         legend.position = "bottom")
ggsave(file.path(out, "centered_trajectories.pdf"), p, width = 12, height = 14)

ME_long <- MEdata %>% select(depth, month_num, all_of(modules)) %>%
  pivot_longer(all_of(modules), names_to = "Module", values_to = "Eigengene") %>%
  mutate(Module = factor(Module, levels = modules))
p_raw <- ggplot(pred_long, aes(month_num, Fit, color = depth, fill = depth)) +
  geom_point(data = ME_long, aes(month_num, Eigengene, color = depth),
             inherit.aes = FALSE, alpha = 0.25, size = 0.8) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.10, color = NA) +
  geom_line(linewidth = 0.8) + facet_wrap(~ Module, ncol = 3, scales = "free_y") +
  scale_color_manual(values = depth_colors) + scale_fill_manual(values = depth_colors) +
  scale_x_continuous(breaks = 1:12, labels = months) +
  labs(x = "Month", y = "Module eigengene (SD)", color = "Depth (m)", fill = "Depth (m)",
       subtitle = "Fitted at each depth's observed covariate mix; points are unadjusted") +
  theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
                         legend.position = "bottom")
ggsave(file.path(out, "uncentered_trajectories.pdf"), p_raw, width = 12, height = 14)

saveRDS(list(models = models, basis = B, basis_center = Bmean, samples = MEdata$id,
             prediction_grid = grid), file.path(out, "spline_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))

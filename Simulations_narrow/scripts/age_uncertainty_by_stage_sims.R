#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# Mean age uncertainty (age_max - age_min, Myr) per stage: empirical Synapsida
# vs the simulated data sets (stage-level age ranges), to check that the
# simulated age uncertainties reproduce the empirical profile.
#
# Same definitions as age_uncertainty_by_stage.R: an occurrence is placed in the
# stage that contains its age_max (oldest bound; PBDB "early interval"); this
# reproduces the stage counts of the empirical figure exactly.
#
# Usage (from the Simulations_narrow/ folder):
#   Rscript scripts/age_uncertainty_by_stage_sims.R \
#       [empirical_csv] [simulated_input_dir] [output_dir]
# defaults: input_data/empirical/pt_synapsida_cleaned.csv  input_data/synapsida
#           results/age_uncertainty
#
# Outputs (output_dir):
#   age_uncer_by_stage_sims_summary.csv      per data set x stage: n / mean / sd / se
#   age_uncer_by_stage_sim_vs_emp.csv        per stage: empirical vs simulated
#   age_uncer_by_stage_per_dataset.pdf/.png  one panel per simulated data set
#   age_uncer_by_stage_combined.pdf/.png     empirical vs all simulated data sets
# ------------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

args     <- commandArgs(trailingOnly = TRUE)
emp_file <- if (length(args) >= 1) args[1] else "input_data/empirical/pt_synapsida_cleaned.csv"
sim_dir  <- if (length(args) >= 2) args[2] else "input_data/synapsida"
out_dir  <- if (length(args) >= 3) args[3] else "results/age_uncertainty"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

final_window <- c(first = "Wordian", last = "Ladinian")
final_label  <- "Used in final results to remove boundary effects"
col_emp <- "#d95f02"     # Synapsida colour of the empirical figure
col_sim <- "#7570b3"

# Stages (Ma), oldest -> youngest. ICS boundaries, except Kungurian (286.1-276.5) and
# Roadian (276.5-266.9): these reproduce how the stage column of the empirical file
# (Occurence_div_synapsida_genus_updated.csv) places ranges with age_max 286.1, 276.5
# and 274.4, so the per-stage counts match the empirical figure exactly.
ics <- data.frame(
  stage = c("Asselian", "Sakmarian", "Artinskian", "Kungurian", "Roadian", "Wordian",
            "Capitanian", "Wuchiapingian", "Changhsingian", "Induan", "Olenekian",
            "Anisian", "Ladinian", "Carnian", "Norian", "Rhaetian"),
  base  = c(298.9, 293.52, 290.1, 286.1, 276.5, 266.9, 264.28, 259.51, 254.14,
            251.902, 251.2, 247.2, 242.0, 237.0, 227.0, 208.5),
  top   = c(293.52, 290.1, 286.1, 276.5, 266.9, 264.28, 259.51, 254.14, 251.902,
            251.2, 247.2, 242.0, 237.0, 227.0, 208.5, 201.4),
  stringsAsFactors = FALSE)

# Stage of an occurrence = stage containing its age_max (oldest bound), i.e.
# top < age_max <= base, with 0.005 Myr tolerance for the two-decimal ages of the
# simulations (e.g. 251.90 vs 251.902). If the empirical CSV has a 'stage' column,
# the age_max -> stage lookup is built from it instead.
stage_of <- function(age_max, lookup = NULL) {
  tol <- 0.005
  vapply(age_max, function(a) {
    if (!is.null(lookup)) {
      k <- which(abs(as.numeric(names(lookup)) - a) < tol)
      if (length(k)) return(unname(lookup[k[1]]))
    }
    i <- which(a <= ics$base + tol & a > ics$top + tol)
    if (length(i) == 1) ics$stage[i] else NA_character_
  }, character(1))
}

# ---- Read --------------------------------------------------------------------
emp <- read.csv(emp_file, stringsAsFactors = FALSE, check.names = FALSE)
stage_col <- grep("^stage$", names(emp), ignore.case = TRUE, value = TRUE)[1]
lookup <- NULL
if (!is.na(stage_col)) {          # age_max -> most frequent stage in the empirical file
  tb <- table(round(emp$age_max, 3), trimws(emp[[stage_col]]))
  lookup <- setNames(colnames(tb)[apply(tb, 1, which.max)], rownames(tb))
  message("stage assignment: lookup built from column '", stage_col, "'")
}
emp <- data.frame(dataset = "Empirical",
                  stage = if (is.na(stage_col)) stage_of(emp$age_max) else trimws(emp[[stage_col]]),
                  uncer = emp$age_max - emp$age_min)

sim_files <- sort(list.files(sim_dir, pattern = "_occurrences\\.txt$",
                             recursive = TRUE, full.names = TRUE))
if (!length(sim_files)) stop("no *_occurrences.txt files under ", sim_dir)
sims <- do.call(rbind, lapply(sim_files, function(f) {
  d <- read.delim(f, stringsAsFactors = FALSE)
  data.frame(dataset = sub("_occurrences\\.txt$", "", basename(f)),
             stage = stage_of(d$max_age, lookup), uncer = d$max_age - d$min_age)
}))
sim_ids <- unique(sims$dataset)

occ <- rbind(emp, sims)
if (anyNA(occ$stage)) stop(sum(is.na(occ$stage)), " occurrences could not be assigned to a stage")
message(sprintf("empirical: %d occurrences; simulated: %d data sets, %d occurrences",
                nrow(emp), length(sim_ids), nrow(sims)))

# ---- Summaries ---------------------------------------------------------------
summarise <- function(d, by) {
  do.call(rbind, lapply(split(d, d[by], drop = TRUE), function(x) {
    out <- x[1, by, drop = FALSE]
    out$n          <- nrow(x)
    out$mean_uncer <- mean(x$uncer)
    out$sd_uncer   <- if (nrow(x) > 1) sd(x$uncer) else NA_real_
    out$se_uncer   <- out$sd_uncer / sqrt(out$n)
    out
  }))
}
summ <- summarise(occ, c("dataset", "stage"))

# stages present in the simulations (their 280-230 Ma window), in ICS order
stage_levels <- ics$stage[ics$stage %in% unique(sims$stage)]
summ <- summ[summ$stage %in% stage_levels, ]
summ$stage   <- factor(summ$stage, levels = stage_levels)
summ$dataset <- factor(summ$dataset, levels = c("Empirical", sim_ids))
summ <- summ[order(summ$dataset, summ$stage), ]
write.csv(summ, file.path(out_dir, "age_uncer_by_stage_sims_summary.csv"), row.names = FALSE)

# empirical vs simulated, per stage
pool <- summarise(transform(sims, dataset = "Simulated"), c("dataset", "stage"))
pool <- pool[pool$stage %in% stage_levels, ]
per_ds <- summ[summ$dataset != "Empirical", ]
cmp <- do.call(rbind, lapply(stage_levels, function(s) {
  e <- summ[summ$dataset == "Empirical" & summ$stage == s, ]
  p <- pool[pool$stage == s, ]
  m <- per_ds$mean_uncer[per_ds$stage == s]
  k <- per_ds$n[per_ds$stage == s]
  data.frame(stage = s,
             emp_n = if (nrow(e)) e$n else 0, emp_mean = if (nrow(e)) e$mean_uncer else NA,
             sim_n_per_dataset = sum(k) / length(sim_ids), sim_mean_pooled = p$mean_uncer,
             sim_mean_min = min(m), sim_mean_max = max(m),
             sim_minus_emp = p$mean_uncer - (if (nrow(e)) e$mean_uncer else NA))
}))
write.csv(cmp, file.path(out_dir, "age_uncer_by_stage_sim_vs_emp.csv"), row.names = FALSE)
print(format(cmp, digits = 3), row.names = FALSE)

# ---- Shared plot elements ----------------------------------------------------
dodge   <- position_dodge(width = 0.85)
win_pos <- match(final_window, stage_levels)
bracket <- data.frame(x = c(win_pos[1] - 0.5, win_pos[2] + 0.5), window = final_label)
base_theme <- theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1),
        legend.position = "top", legend.key.width = unit(1.6, "lines"))
window_layers <- list(
  geom_vline(data = bracket, aes(xintercept = x, linetype = window),
             linewidth = 0.6, colour = "grey20"),
  scale_linetype_manual(values = setNames("dotted", final_label), name = NULL))

pad <- function(df, groups) {   # keep equal bar widths for missing group x stage
  g <- merge(expand.grid(dataset = groups, stage = stage_levels, stringsAsFactors = FALSE),
             df, all.x = TRUE)
  g$stage   <- factor(g$stage, levels = stage_levels)
  g$dataset <- factor(g$dataset, levels = groups)
  g$se_plot <- ifelse(is.na(g$se_uncer), 0, g$se_uncer)
  g
}

# ---- Plot 1: one panel per simulated data set (empirical repeated in each) ----
emp_rows <- summ[summ$dataset == "Empirical", ]
panels <- do.call(rbind, lapply(sim_ids, function(id) {
  d <- rbind(transform(emp_rows, dataset = "Empirical"),
             transform(summ[summ$dataset == id, ], dataset = "Simulated"))
  d <- pad(d, c("Empirical", "Simulated"))
  d$panel <- id
  d
}))
p1 <- ggplot(panels, aes(x = stage, y = mean_uncer, fill = dataset)) +
  geom_col(position = dodge, width = 0.8, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_uncer - se_plot, ymax = mean_uncer + se_plot),
                position = dodge, width = 0.3, linewidth = 0.3, na.rm = TRUE) +
  geom_text(aes(label = n, y = mean_uncer + se_plot), position = dodge,
            vjust = -0.4, size = 1.7, colour = "grey30", na.rm = TRUE) +
  window_layers +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_manual(values = c(Empirical = col_emp, Simulated = col_sim),
                    labels = c(Empirical = "Empirical Synapsida", Simulated = "Simulated data set")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Stage (oldest to youngest)",
       y = "Mean age uncertainty (Myr)\n(age_max - age_min)", fill = NULL,
       caption = "Bars: mean +/- 1 SE; numbers above bars = number of occurrences") +
  base_theme + theme(strip.background = element_blank(),
                     strip.text = element_text(face = "bold")) +
  guides(fill = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(linewidth = 0.8)))
ggsave(file.path(out_dir, "age_uncer_by_stage_per_dataset.pdf"), p1, width = 11, height = 14)
ggsave(file.path(out_dir, "age_uncer_by_stage_per_dataset.png"), p1, width = 11, height = 14, dpi = 200)

# ---- Plot 2: empirical vs all simulated data sets combined --------------------
comb <- rbind(transform(emp_rows, dataset = "Empirical"), pool)
comb <- pad(comb, c("Empirical", "Simulated"))
lab  <- merge(comb, data.frame(stage = cmp$stage, dataset = "Simulated",
                               n_lab = round(cmp$sim_n_per_dataset)), all.x = TRUE)
lab$n_lab <- ifelse(lab$dataset == "Empirical", lab$n, lab$n_lab)
lab$stage <- factor(lab$stage, levels = stage_levels)
top_pts <- tapply(per_ds$mean_uncer, as.character(per_ds$stage), max)   # keep labels above the points
lab$y_lab <- lab$mean_uncer + lab$se_plot
is_sim <- lab$dataset == "Simulated" & !is.na(lab$mean_uncer)
lab$y_lab[is_sim] <- pmax(lab$y_lab[is_sim], top_pts[as.character(lab$stage[is_sim])] + 0.15)
pts <- transform(per_ds, x = as.numeric(stage) + 0.2125)   # dodge offset of the "Simulated" bar

p2 <- ggplot(lab, aes(x = stage, y = mean_uncer, fill = dataset)) +
  geom_col(position = dodge, width = 0.8, na.rm = TRUE) +
  geom_errorbar(aes(ymin = mean_uncer - se_plot, ymax = mean_uncer + se_plot),
                position = dodge, width = 0.3, linewidth = 0.3, na.rm = TRUE) +
  geom_point(data = pts, aes(x = x, y = mean_uncer), inherit.aes = FALSE,
             shape = 21, size = 1.3, fill = "white", colour = "black", stroke = 0.3,
             position = position_jitter(width = 0.09, height = 0, seed = 1)) +
  geom_text(aes(label = n_lab, y = y_lab),
            position = dodge, vjust = -0.4, size = 2.3, colour = "grey30", na.rm = TRUE) +
  window_layers +
  scale_fill_manual(values = c(Empirical = col_emp, Simulated = col_sim),
                    labels = c(Empirical = "Empirical Synapsida",
                               Simulated = sprintf("Simulated (%d data sets pooled)", length(sim_ids)))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Stage (oldest to youngest)",
       y = "Mean age uncertainty (Myr)\n(age_max - age_min)", fill = NULL,
       caption = paste0("Bars: mean +/- 1 SE; points = mean of each simulated data set; numbers above bars = ",
                        "number of occurrences (simulated: mean per data set).\nSimulations span 280-230 Ma: ",
                        "stages outside the dotted lines are only partly sampled (e.g. Artinskian: only ",
                        "ranges reaching below 280 Ma).")) +
  base_theme +
  guides(fill = guide_legend(order = 1),
         linetype = guide_legend(order = 2, override.aes = list(linewidth = 0.8)))
ggsave(file.path(out_dir, "age_uncer_by_stage_combined.pdf"), p2, width = 11, height = 5.5)
ggsave(file.path(out_dir, "age_uncer_by_stage_combined.png"), p2, width = 11, height = 5.5, dpi = 300)

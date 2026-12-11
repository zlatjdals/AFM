# Summarize simulation outputs from simulations/simulation_covariance_recovery.R
# Usage:
#   Rscript simulations/summarize_simulation.R [case_directory | manuscript_common_by_case.csv] [output_csv]

rm(list = ls())
required <- c("dplyr", "tidyr")
for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
  library(pkg, character.only = TRUE)
}
source(file.path(getwd(), "R", "utils.R"))

args <- commandArgs(trailingOnly = TRUE)
base_dir <- ifelse(length(args) >= 1, args[1], file.path("outputs", "simulation", "case1"))
out_csv <- ifelse(length(args) >= 2, args[2], file.path("outputs", "simulation", "case1_summary.csv"))
dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)

# A directory summarizes new fits. A replication-level manuscript CSV
# independently regenerates the published common-component tables.
# manuscript_common_by_case.csv contains the archived symmetrized H fit and
# original baselines, including the verified PML refits at p=500, n=30.
write_common_tables <- function(rows, out_csv) {
  id <- c("p", "n", "seed", "method", "target")
  required <- c(id, "truth", "estimate", "subspace_loss", "lower", "upper")
  stopifnot(nrow(rows) > 0, all(required %in% names(rows)), !anyNA(rows[id]),
            !anyDuplicated(rows[id]))
  targets <- c("lambda1", "lambda2", "lambda3", "subspace")
  cells <- table(interaction(rows$p, rows$n, rows$seed, rows$method, drop = TRUE),
                 factor(rows$target, levels = targets))
  stopifnot(all(rows$target %in% targets), all(cells == 1L))
  eig <- subset(rows, target != "subspace")
  space <- subset(rows, target == "subspace")
  stopifnot(all(is.finite(eig$truth) & eig$truth > 0), all(is.finite(eig$estimate)),
            all(is.finite(space$subspace_loss) & space$subspace_loss >= 0))
  losses <- eig %>%
    mutate(loss = ((estimate - truth) / truth)^2) %>%
    group_by(p, n, method, target) %>% summarise(loss = mean(loss), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = target, values_from = loss, names_prefix = "loss_")
  point <- space %>% group_by(p, n, method) %>%
    summarise(replications = n(), subspace_mean = mean(subspace_loss),
              subspace_sd = sd(subspace_loss), .groups = "drop") %>%
    left_join(losses, by = c("p", "n", "method")) %>%
    select(p, n, method, replications, loss_lambda1, loss_lambda2, loss_lambda3,
           subspace_mean, subspace_sd) %>% arrange(p, n, method)
  afm <- subset(rows, method == "AFM")
  stopifnot(nrow(afm) > 0, all(is.finite(afm$lower)), all(is.finite(afm$upper)),
            all(afm$lower <= afm$upper))
  # The subspace ball uses Frobenius distance; the point loss is its square.
  sub <- afm$target == "subspace"
  afm$covered <- ifelse(sub, sqrt(pmax(0, afm$subspace_loss)) <= afm$upper,
                         afm$lower <= afm$truth & afm$truth <= afm$upper)
  afm$size <- ifelse(sub, afm$upper, (afm$upper - afm$lower) / afm$truth)
  pooled <- afm
  pooled$p <- pooled$n <- NA_integer_
  uq <- bind_rows(afm, pooled) %>% group_by(p, n, target) %>%
    summarise(replications = n(), coverage_pct = 100 * mean(covered),
              mean_size = mean(size), .groups = "drop") %>%
    mutate(size_measure = ifelse(target == "subspace", "Frobenius radius", "relative interval width"))
  stem <- tools::file_path_sans_ext(out_csv)
  write.csv(point, paste0(stem, "_eigenstructure.csv"), row.names = FALSE)
  write.csv(uq, paste0(stem, "_common_uq.csv"), row.names = FALSE, na = "")
  message("Saved common-component point and UQ tables under ", stem,
          " (blank p and n denote pooled UQ).")
}

if (file.exists(base_dir) && !dir.exists(base_dir)) {
  write_common_tables(read.csv(base_dir), out_csv)
  quit(status = 0)
}

files <- list.files(base_dir, pattern = "\\.Rdata$", full.names = TRUE)
if (length(files) == 0) stop("No .Rdata files found in: ", base_dir)

results <- list()
results_u <- list()
common <- list()

for (f in files) {
  case <- new.env(parent = emptyenv())
  load(f, envir = case)
  mat_list <- case$mat_list
  Sigma_u_list <- case$Sigma_u_list
  if (!is.null(case$common_results)) common[[length(common) + 1L]] <- case$common_results
  meta <- regmatches(basename(f), regexec("n([0-9]+)_p([0-9]+)_seed([0-9]+)\\.Rdata", basename(f)))[[1]]
  n_val <- if (length(meta) == 4) as.integer(meta[2]) else NA_integer_
  p_val <- if (length(meta) == 4) as.integer(meta[3]) else nrow(mat_list$True)
  seed_val <- if (length(meta) == 4) as.integer(meta[4]) else NA_integer_

  Sigtrue <- mat_list$True
  SigInvHalf <- inv_sqrt_from_cov(Sigtrue)
  for (mtd in setdiff(names(mat_list), "True")) {
    rn <- relative_norms(mat_list[[mtd]], Sigtrue, SigInvHalf)
    results[[length(results) + 1]] <- c(list(n = n_val, p = p_val, seed = seed_val, method = mtd), rn)
  }

  if (!is.null(Sigma_u_list$True)) {
    Sigtrue_u <- Sigma_u_list$True
    for (mtd in setdiff(names(Sigma_u_list), "True")) {
      Delta_u <- Sigma_u_list[[mtd]] - Sigtrue_u
      results_u[[length(results_u) + 1]] <- list(
        n = n_val, p = p_val, seed = seed_val, method = mtd,
        frob = fro_norm(Delta_u), spec = spec_norm(Delta_u), max = max_norm(Delta_u)
      )
    }
  }
}

df <- dplyr::bind_rows(results)
summary_df <- df %>%
  dplyr::group_by(n, p, method) %>%
  dplyr::summarise(
    rel_spec_mean = mean(rel_spec, na.rm = TRUE),
    rel_spec_sd = sd(rel_spec, na.rm = TRUE),
    rel_frob_mean = mean(rel_frob, na.rm = TRUE),
    rel_frob_sd = sd(rel_frob, na.rm = TRUE),
    spec_mean = mean(spec, na.rm = TRUE),
    spec_sd = sd(spec, na.rm = TRUE),
    frob_mean = mean(frob, na.rm = TRUE),
    frob_sd = sd(frob, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(summary_df, out_csv, row.names = FALSE)
print(summary_df, n = Inf)
message("Saved summary: ", out_csv)

if (length(results_u) > 0) {
  df_u <- dplyr::bind_rows(results_u)
  summary_df_u <- df_u %>%
    dplyr::group_by(n, p, method) %>%
    dplyr::summarise(
      frob_mean = mean(frob, na.rm = TRUE), frob_sd = sd(frob, na.rm = TRUE),
      spec_mean = mean(spec, na.rm = TRUE), spec_sd = sd(spec, na.rm = TRUE),
      max_mean = mean(max, na.rm = TRUE), max_sd = sd(max, na.rm = TRUE),
      .groups = "drop"
    )
  out_u <- sub("\\.csv$", "_idiosyncratic.csv", out_csv)
  write.csv(summary_df_u, out_u, row.names = FALSE)
  message("Saved idiosyncratic summary: ", out_u)
}

if (length(common)) write_common_tables(bind_rows(common), out_csv)
if (length(common) < length(files)) {
  message(length(files) - length(common), " older case file(s) contain only covariance summaries.")
}

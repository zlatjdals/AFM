# A saved panel fixes the constituent list, monthly returns and stock ordering.

get_sp500_structure <- function() {
  url <- "https://en.wikipedia.org/wiki/List_of_S%26P_500_companies"
  tbl <- rvest::html_table(rvest::html_element(rvest::read_html(url), "table#constituents"))
  stocks <- data.frame(symbol = gsub(".", "-", tbl$Symbol, fixed = TRUE),
                       sector = tbl[["GICS Sector"]], sub_industry = tbl[["GICS Sub-Industry"]])
  dplyr::arrange(stocks, sector, symbol)
}

download_panel <- function() {
  stocks <- get_sp500_structure()
  prices <- tidyquant::tq_get(stocks$symbol, get = "stock.prices",
                              from = "2015-01-01", to = "2023-12-31")
  monthly <- tidyquant::tq_transmute(dplyr::group_by(prices, symbol), select = adjusted,
                                     mutate_fun = periodReturn, period = "monthly", type = "log")
  wide <- tidyr::pivot_wider(dplyr::ungroup(monthly), names_from = symbol,
                             values_from = monthly.returns)
  wide <- dplyr::arrange(wide, date)
  symbols <- intersect(stocks$symbol, names(wide))
  X <- as.matrix(wide[, symbols, drop = FALSE])
  months <- colSums(is.finite(X))
  keep <- symbols[months == nrow(X)]
  coverage <- stocks
  coverage$months <- as.integer(months[match(stocks$symbol, symbols)])
  coverage$months[is.na(coverage$months)] <- 0L
  coverage$included <- stocks$symbol %in% keep
  rownames(X) <- as.character(wide$date)
  list(X = X[, keep, drop = FALSE], dates = as.Date(wide$date),
       sectors = stocks[match(keep, stocks$symbol), , drop = FALSE], coverage = coverage)
}

check_panel <- function(panel) {
  X <- panel$X
  months <- seq(as.Date("2015-01-01"), as.Date("2023-12-01"), by = "month")
  stopifnot(is.matrix(X), is.numeric(X), all(is.finite(X)), nrow(X) == length(months),
            identical(format(as.Date(panel$dates), "%Y-%m"), format(months, "%Y-%m")),
            ncol(X) > 1L, !is.null(colnames(X)), !anyDuplicated(colnames(X)),
            all(apply(X, 2, sd) > 0), !anyDuplicated(panel$sectors$symbol),
            all(colnames(X) %in% panel$sectors$symbol), !anyNA(panel$sectors$sector))
}

fit_sp500 <- function(X, S, eig, k, iter = 20000L, burnin = 10000L, thin = 10L) {
  # Initial state and seed of the single manuscript chain.
  n <- nrow(X)
  p <- ncol(X)
  j <- seq_len(k)
  s <- 0.5 * (sum(diag(S)) - sum(eig$values[j])) / (p * (1 - k/n))
  U <- eig$vectors[, j, drop = FALSE]
  set.seed(110821011L)
  fit <- gibbs_factor_full_sigma_timed(
    X, k, iter, burnin, thin, method = "H", kappa = 5, alpha_s = 2, beta_s = 2,
    a_vec = rep(2, k), q_hyper = 4, Gamma_init = U,
    Lambda_init = 0.6 * pmax(eig$values[j] - p*s/n, 0.5),
    Z_init = crossprod(U, t(X)), Sigma_init = diag(s, p), s_init = s, verbose = TRUE
  )
  stopifnot(fit$method == "H", identical(fit$saved_iteration, seq(burnin + 1L, iter, by = thin)))
  list(Gamma = fit$Gamma, Lambda = fit$Lambda,
       noise_trace = vapply(fit$Sigma, function(A) sum(diag(A)), numeric(1)))
}

summarize_sp500 <- function(draws, eig, stock_sd) {
  p <- length(stock_sd)
  k <- length(draws$Lambda[[1L]])
  N <- length(draws$Lambda)
  stopifnot(N > 0L, length(draws$Gamma) == N, length(draws$noise_trace) == N,
            all(is.finite(draws$noise_trace) & draws$noise_trace > 0))
  values <- matrix(unlist(draws$Lambda, use.names = FALSE), nrow = k, ncol = N)
  stopifnot(all(lengths(draws$Lambda) == k), all(is.finite(values) & values > 0))
  ord <- matrix(apply(values, 2, order, decreasing = TRUE), k, N)
  ordered <- matrix(values[cbind(as.vector(ord), rep(seq_len(N), each = k))], k, N)
  lambda <- rowMeans(ordered)

  # Eq. (19). Keep the weights for each ordered component to label the loading
  # columns. Average over axes within a repeated sample eigenspace.
  tol <- max(1, max(abs(eig$values))) * p * .Machine$double.eps
  block <- cumsum(c(TRUE, abs(diff(eig$values)) > tol))
  weights <- vapply(seq_len(k), function(j) {
    Uj <- vapply(seq_len(N), function(m) draws$Gamma[[m]][, ord[j, m]], numeric(p))
    ave(rowMeans(crossprod(eig$vectors, Uj)^2), block, FUN = mean)
  }, numeric(p))
  stopifnot(max(abs(colSums(weights) - 1)) < 1e-7)
  axes <- order(rowSums(weights), decreasing = TRUE)[seq_len(k)]
  match_rank <- clue::solve_LSAP(t(weights[axes, , drop = FALSE]), maximum = TRUE)
  basis <- eig$vectors[, axes[as.integer(match_rank)], drop = FALSE]
  B <- sweep(sweep(basis, 2, sqrt(lambda), "*"), 1, stock_sd, "*")
  B <- sweep(B, 2, ifelse(colMeans(B) < 0, -1, 1), "*")
  colnames(B) <- paste0("V", seq_len(k))
  rownames(B) <- names(stock_sd)

  # All UQ uses the standardized-return scale. The plotted loadings use monthly return units.
  common <- colSums(ordered)
  scalars <- c(setNames(lapply(seq_len(k), function(j) ordered[j, ]), paste0("lambda", seq_len(k))),
               list(mean_idiosyncratic_variance = draws$noise_trace/p,
                    common_share_total = common/(common + draws$noise_trace),
                    first_share_common = ordered[1, ]/common))
  interval <- function(x) unname(quantile(x, c(0.025, 0.975)))
  ci <- t(vapply(scalars, interval, numeric(2)))
  uq <- data.frame(quantity = names(scalars), retained = N,
                   mean = unname(vapply(scalars, mean, numeric(1))),
                   lower_2.5 = ci[, 1], upper_97.5 = ci[, 2], radius_95 = NA_real_,
                   row.names = NULL)
  # ||UU' - VV'||_F^2 = 2k - 2||V'U||_F^2 for orthonormal U and V.
  distance <- vapply(draws$Gamma, function(U) {
    sqrt(max(0, 2*k - 2*sum(crossprod(basis, U)^2)))
  }, numeric(1))
  uq[nrow(uq) + 1L, ] <- list("factor_subspace", N, NA, NA, NA,
                               unname(quantile(distance, 0.95, type = 1)))
  list(loadings = B, uq = uq)
}

write_sp500_outputs <- function(result, panel, output_dir) {
  B <- result$loadings
  stocks <- data.frame(B, symbol = rownames(B), row.names = NULL)
  sector_map <- if (is.null(panel$coverage)) panel$sectors else panel$coverage
  sector_map <- sector_map[, c("symbol", "sector"), drop = FALSE]
  sector <- panel$sectors$sector[match(stocks$symbol, panel$sectors$symbol)]
  symbol_order <- stocks$symbol[order(sector, -B[, 1])]
  plot_data <- data.frame(symbol = factor(rep(stocks$symbol, ncol(B)), levels = symbol_order),
                          sector = rep(sector, ncol(B)),
                          Factor = factor(rep(colnames(B), each = nrow(B)), levels = colnames(B)),
                          Loading = as.vector(B))
  # Fixed return-unit color scale from Figure 1, also used when fitting a refreshed panel.
  knots <- c(-0.0865185962, 0, 0.1515537634, 0.1733699322)
  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(x = Factor, y = symbol, fill = Loading)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradientn(colours = c("#D73027", "white", "#4575B4", "#08306B"),
                                  values = scales::rescale(knots), limits = range(knots),
                                  oob = scales::squish, name = "Loading") +
    ggplot2::facet_grid(sector ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(title = "", x = "Factors", y = "Stocks") + ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   strip.text.y = ggplot2::element_text(angle = 0, hjust = 0, size = 10))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(output_dir, "SNP_AFM.pdf"), plot, width = 13, height = 5.8,
                  device = grDevices::cairo_pdf)
  ggplot2::ggsave(file.path(output_dir, "sp500_afm_loading_heatmap.png"), plot,
                  width = 13, height = 5.8, dpi = 300)
  write.csv(stocks, file.path(output_dir, "sp500_afm_loadings.csv"), row.names = FALSE)
  write.csv(sector_map, file.path(output_dir, "sp500_selected_sector_map.csv"), row.names = FALSE)
  write.csv(result$uq, file.path(output_dir, "sp500_afm_posterior_summary.csv"),
            row.names = FALSE, na = "")
}

main <- function(args) {
  if (length(args) > 2L) stop("Usage: sp500_sector_loading_analysis.R [panel.rds] [output_dir]")
  output_dir <- if (length(args) == 2L) args[2L] else file.path("outputs", "sp500")
  panel_file <- if (length(args)) args[1L] else file.path(output_dir, "panel.rds")
  if (file.exists(panel_file)) {
    panel <- readRDS(panel_file)
    check_panel(panel)
  } else {
    if (length(args)) stop("Panel file not found: ", panel_file)
    panel <- download_panel()
    check_panel(panel)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(panel, panel_file)
  }
  k <- as.integer(dfms::ICr(scale(panel$X, scale = FALSE), max.r = 20L)$r[2L])
  X <- scale(panel$X)
  stopifnot(k >= 1L, k < min(dim(X)))
  message(nrow(X), " months, ", ncol(X), " stocks, ", k, " factors selected by IC2")
  S <- crossprod(X)/nrow(X)
  eig <- eigen(S, symmetric = TRUE)
  Rcpp::sourceCpp(file.path("src", "static_afm_sampler.cpp"))
  draws <- fit_sp500(X, S, eig, k)
  result <- summarize_sp500(draws, eig, attr(X, "scaled:scale"))
  write_sp500_outputs(result, panel, output_dir)
  print(result$uq, row.names = FALSE)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))


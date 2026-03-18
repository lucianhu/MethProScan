#' Correct Type I/II Probe Bias
#'
#' Applies BMIQ or RCP correction to a filtered beta matrix.
#'
#' @param beta Numeric matrix of beta values (probes x samples) after QC filtering
#' @param MSet_filtered Filtered RatioSet (from quality_control); used to get probe annotation
#' @param method Normalization method name (e.g. "noob"); used in plot titles/filenames
#' @param correction Character: "BMIQ" or "RCP"
#' @param output_dir Directory for diagnostic plots and saved RDS files
#' @return List with \code{beta}, \code{m_values}, and \code{MSet} (RatioSet with corrected assays)
#' @export
correct_probe_bias <- function(beta, MSet_filtered, method, correction, output_dir) {

  anno <- minfi::getAnnotation(MSet_filtered)
  probe_type <- ifelse(anno[rownames(beta), "Type"] == "I", 1, 2)

  message(sprintf("  Type I probes : %d\n  Type II probes: %d\n",
                  sum(probe_type == 1), sum(probe_type == 2)))

  p_before <- plot_probe_type_distribution(
    beta, probe_type,
    title = sprintf("%s - before %s", tools::toTitleCase(method), correction)
  )
  save_plot(p_before,
            filename = sprintf("%s_probe_type_dist_before_%s", tools::toTitleCase(method), correction),
            output_dir = output_dir,
            width = 180, height = 130, formats = "png")

  if (correction == "BMIQ") {
    for (pkg in c("wateRmelon", "RPMM")) {
      if (!requireNamespace(pkg, quietly = TRUE)) {
        stop("Package '", pkg, "' required for BMIQ. ",
             "Install: BiocManager::install('", pkg, "')", call. = FALSE)
      }
    }

    beta_corrected <- do.call(cbind, lapply(seq_len(ncol(beta)), function(i) {
      tryCatch(
        wateRmelon::BMIQ(beta[, i], probe_type, plots = FALSE)$nbeta,
        error = function(e) {
          message("  BMIQ failed for sample ", colnames(beta)[i],
                  ": ", e$message, " - keeping original values.")
          beta[, i]
        }
      )
    }))
    rownames(beta_corrected) <- rownames(beta)
    colnames(beta_corrected) <- colnames(beta)

  } else if (correction == "RCP") {
    # Beta-matrix RCP (adapted from EpiQC betaRCP by Lent et al.)
    # Works on any beta matrix — no MethylSet required
    beta_corrected <- beta_rcp(beta, anno[rownames(beta), ])

  } else {
    stop("correction must be 'BMIQ' or 'RCP'")
  }

  # Recalculate M-values
  beta_clipped <- pmin(pmax(beta_corrected, 1e-6), 1 - 1e-6)
  m_corrected <- log2(beta_clipped / (1 - beta_clipped))

  message(sprintf("  %s complete. Beta range: [%.3f, %.3f]\n",
                  correction,
                  min(beta_corrected, na.rm = TRUE),
                  max(beta_corrected, na.rm = TRUE)))

  message(sprintf("  %s complete. M-value range: [%.3f, %.3f]\n",
                  correction,
                  min(m_corrected, na.rm = TRUE),
                  max(m_corrected, na.rm = TRUE)))

  p_after <- plot_probe_type_distribution(
    beta_corrected, probe_type,
    title = sprintf("%s - after %s", tools::toTitleCase(method), correction)
  )
  save_plot(p_after,
            filename = sprintf("%s_probe_type_dist_after_%s", tools::toTitleCase(method), correction),
            output_dir = output_dir,
            width = 180, height = 130, formats = "png")

  # Build corrected RatioSet — replace Beta and M assays, keep CN unchanged
  mset_corrected <- MSet_filtered
  SummarizedExperiment::assay(mset_corrected, "Beta") <- beta_corrected
  SummarizedExperiment::assay(mset_corrected, "M") <- m_corrected

  # Save
  prefix_corr <- paste0(tools::toTitleCase(method), "_", correction)
  saveRDS(mset_corrected, file.path(output_dir, sprintf("%s_mset.RDS", prefix_corr)))
  saveRDS(beta_corrected, file.path(output_dir, sprintf("%s_beta.RDS", prefix_corr)))
  saveRDS(m_corrected, file.path(output_dir, sprintf("%s_mvals.RDS", prefix_corr)))
  message(sprintf("  Saved: %s_mset.RDS | %s_beta.RDS | %s_mvals.RDS\n",
                  prefix_corr, prefix_corr, prefix_corr))

  invisible(list(beta = beta_corrected, m_values = m_corrected, MSet = mset_corrected))
}


# Internal beta-matrix RCP implementation
# Adapted from betaRCP() in EpiQC (Lent et al.), which demonstrated that
# RCP can be applied to any beta matrix without requiring a MethylSet.
# Algorithm: find neighboring Type I/II probe pairs (<25bp), compute quantiles
# of M-values for those pairs, fit OLS regression M_I ~ M_II per sample,
# apply linear correction to ALL Type II probes.
beta_rcp <- function(beta, anno,
                      dist = 25,
                      quantile.grid = seq(0.001, 0.999, by = 0.001)) {

  # Type II probe names (all, for final correction)
  probe_II_names <- rownames(anno)[anno$Type == "II"]

  # Sort annotation by chromosome + position to find neighbors
  anno_sorted <- anno[order(anno$chr, anno$pos), ]
  anno1 <- anno_sorted[seq_len(nrow(anno_sorted) - 1), ]
  anno2 <- anno_sorted[seq(2, nrow(anno_sorted)), ]

  flag <- (abs(anno1$pos - anno2$pos) < dist &
             anno1$chr == anno2$chr &
             anno1$Relation_to_Island == anno2$Relation_to_Island &
             anno1$Type != anno2$Type)

  anno1 <- anno1[flag, ]
  anno2 <- anno2[flag, ]

  # Assign which of the pair is Type I vs Type II
  probe_I <- rownames(anno1)
  probe_II <- rownames(anno2)
  probe_I[anno2$Type == "I"] <- rownames(anno2)[anno2$Type == "I"]
  probe_II[anno1$Type == "II"] <- rownames(anno1)[anno1$Type == "II"]

  message(sprintf("  RCP: %d neighboring Type I/II pairs found (dist < %d bp)\n",
                  length(probe_I), dist))

  # Convert beta to M-values
  b2m <- function(b) log2(pmax(pmin(b, 1 - 1e-6), 1e-6) /
                            (1 - pmax(pmin(b, 1 - 1e-6), 1e-6)))
  m2b <- function(m) 2^m / (1 + 2^m)

  raw_M <- b2m(beta)

  # Compute quantiles for neighboring pairs
  qtl <- function(x) quantile(x, quantile.grid, na.rm = TRUE)
  M_I_qtl <- apply(raw_M[probe_I, , drop = FALSE], 2, qtl)
  M_II_qtl <- apply(raw_M[probe_II, , drop = FALSE], 2, qtl)

  # Fit OLS per sample: M_I = b0 + b1 * M_II  (on quantile pairs)
  beta_est <- matrix(0, nrow = 2, ncol = ncol(beta))
  for (i in seq_len(ncol(beta))) {
    idx <- is.finite(M_II_qtl[, i]) & is.finite(M_I_qtl[, i])
    X <- cbind(1, M_II_qtl[idx, i])
    Y <- M_I_qtl[idx, i]
    beta_est[, i] <- solve(crossprod(X), crossprod(X, Y))
  }

  # Apply correction to ALL Type II probes
  M_II_all <- raw_M[probe_II_names, , drop = FALSE]
  M_II_new <- M_II_all
  for (i in seq_len(ncol(beta))) {
    M_II_new[, i] <- beta_est[1, i] + beta_est[2, i] * M_II_all[, i]
  }
  # Preserve ±Inf
  M_II_new[M_II_all == Inf] <- Inf
  M_II_new[M_II_all == -Inf] <- -Inf

  beta_corrected <- beta
  beta_corrected[probe_II_names, ] <- m2b(M_II_new)
  beta_corrected
}


#' Plot Beta Distribution by Probe Type (Type I vs Type II)
#'
#' Draws per-sample density curves coloured by probe type. Use this plot to
#' decide whether BMIQ normalisation is needed: a visible separation between
#' the two curves indicates Type I/II bias that BMIQ will correct.
#'
#' @param beta Numeric matrix of beta values (probes x samples)
#' @param probe_type Integer vector (length = nrow(beta)): 1 = Type I, 2 = Type II
#' @param title Plot title
#' @return A ggplot2 object
#' @export
plot_probe_type_distribution <- function(beta,
                                         probe_type,
                                         title = "Beta distribution by probe type") {
  type_labels <- ifelse(probe_type == 1, "Type I", "Type II")
  type_colors <- c("Type I" = "#3C5488FF", "Type II" = "#E64B35FF")

  df <- do.call(rbind, lapply(seq_len(ncol(beta)), function(i) {
    data.frame(
      beta = beta[, i],
      type = type_labels,
      sample = colnames(beta)[i],
      stringsAsFactors = FALSE
    )
  }))

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = beta,
      colour = type,
      fill = type,
      group = interaction(sample, type)
    )
  ) +
    ggplot2::geom_density(alpha = 0.05, linewidth = 0.35) +
    ggplot2::scale_colour_manual(values = type_colors, name = "Probe type") +
    ggplot2::scale_fill_manual(values = type_colors, name = "Probe type") +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Beta value", y = "Density", title = title) +
    theme_custom(base_size = 14)
}

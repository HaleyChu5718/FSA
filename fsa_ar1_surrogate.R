library(tidyverse)
library(plotly)
library(htmltools)

# AR(1) surrogate analysis for FSA data
# Compatible with both simulated (simulate_fsa) and real preprocessed data.
# Data format: one preproc.csv per subject folder inside preproc_root,
# with columns: intended_SOA, BRV_accuracy, is_correct, responded
#
# Two analysis methods (switch via `method` argument):
#
#   "participant" — Harris & Beale (2025) eLife:
#     Fit AR(1) per subject to their accuracy time course.
#     Generate surrogate spectra from the fitted model.
#     Subtract mean surrogate spectrum from each subject's real spectrum
#     → periodic residual per subject.
#     Group one-sided t-test on residuals at each frequency.
#     Bonferroni-Holm correction across frequencies (as per Harris & Beale 2025).
#
#   "group" — Brookshire (2022) Nature Human Behaviour:
#     Average accuracy time course across all subjects → group time course.
#     Fit AR(1) to the group time course.
#     Generate surrogate group time courses from the fitted model.
#     P-value per frequency = proportion of surrogates with greater amplitude.
#     Bonferroni-Holm correction across frequencies.
#
# SOA bins: 61 values from 1.0 to 2.0 s in steps of 1/60 s (matches simulation)
# Effective sampling rate: 60 Hz → frequency resolution ~0.98 Hz, max ~30 Hz

# The 61 SOA values used in the experiment (1.0 to 2.0 s in steps of 1/60 s).
# Each trial is assigned one of these intended delays between cue and target.
SOA_BINS <- seq(1.0, 2.0, by = 1 / 60)

# Because the SOA bins are spaced 1/60 s apart, the time course has an effective
# sampling rate of 60 Hz — one accuracy estimate per 1/60 s step.
FS <- 60

# Total number of SOA bins = number of time points in each subject's time course.
N_BINS <- length(SOA_BINS)   # 61

# The frequencies that the DFT will return for a 61-point, 60 Hz time series.
# Formula: freq[k] = k * FS / N_BINS for k = 1, 2, ..., floor(N/2).
# This gives frequencies from ~0.98 Hz up to ~30 Hz (Nyquist).
# DC (k=0, the mean) is excluded because we detrend before computing the DFT.
DFT_FREQS <- (1:floor(N_BINS / 2)) * FS / N_BINS

# ── Step 1: aggregate trials to accuracy time course ─────────────────────────

# For one subject's data frame: average accuracy at each of the 61 SOA bins.
# Bins with no trials (NA) are filled with that subject's overall mean accuracy
# to avoid NAs propagating into the DFT.
make_time_course <- function(df) {
  # Compute this subject's overall mean accuracy across all responded trials.
  # Used as a fallback for any SOA bins that happen to have no trials.
  overall_mean <- mean(df$is_correct[df$responded], na.rm = TRUE)

  df %>%
    filter(responded) %>%                          # drop no-response trials
    group_by(intended_SOA) %>%                     # group by SOA bin
    summarise(accuracy = mean(is_correct,          # average accuracy within each bin
                              na.rm = TRUE),
              .groups = "drop") %>%
    right_join(tibble(intended_SOA = SOA_BINS),    # ensure all 61 bins are present,
               by = "intended_SOA") %>%            # even those with no trials (→ NA)
    arrange(intended_SOA) %>%                      # sort bins in ascending SOA order
    mutate(accuracy = ifelse(is.na(accuracy),      # fill empty bins with overall mean
                             overall_mean,          # so the DFT doesn't see NAs
                             accuracy)) %>%
    pull(accuracy)                                 # return a plain numeric vector of length 61
}

# ── Step 2: linear detrend and DFT amplitude spectrum ────────────────────────

# Remove any slow linear drift from the time course before computing the DFT.
# This prevents a large DC/slope component from dominating the spectrum.
linear_detrend <- function(x) {
  t   <- seq_along(x)       # time indices 1, 2, ..., 61
  fit <- lm(x ~ t)          # fit a straight line through the time course
  x - predict(fit)          # subtract the fitted line, leaving only fluctuations around it
}

amplitude_spectrum <- function(x) {
  x_dt <- linear_detrend(x)                        # remove linear trend first
  sp   <- fft(x_dt)                                # compute the full complex DFT
  # fft() returns N complex values; index 1 is DC (mean), indices 2 onward are frequencies.
  # We keep only the positive-frequency half (indices 2 to floor(N/2)+1).
  # Multiply by 2/N: the factor of 2 accounts for the energy in the negative frequencies
  # we dropped; dividing by N normalises so amplitude is in the same units as the input.
  Mod(sp[2:(floor(N_BINS / 2) + 1)]) * 2 / N_BINS
}

# ── Step 3: fit AR(1) and generate surrogate time courses ────────────────────

# Fit an AR(1) model — X_t = c + phi * X_{t-1} + epsilon_t — to the time course.
# This captures the aperiodic (autocorrelated) structure without assuming any rhythm.
# Generate n_surr surrogate time courses from the fitted model.
# Returns a matrix of size N_BINS x n_surr.
ar1_surrogates <- function(x, n_surr = 1000) {
  # Fit an AR(1) model to the time course x.
  # order = c(1, 0, 0) means: 1 autoregressive term, 0 differencing, 0 moving average.
  # method = "ML" uses maximum likelihood estimation (most accurate).
  # tryCatch falls back to "CSS" (conditional sum of squares) if ML fails to converge.
  fit <- tryCatch(
    arima(x, order = c(1, 0, 0), method = "ML"),
    error = function(e) arima(x, order = c(1, 0, 0), method = "CSS")
  )

  phi  <- coef(fit)["ar1"]       # phi: how strongly each time point depends on the previous one
  mu   <- coef(fit)["intercept"] # mu: the overall mean level of the time course
  sd_e <- sqrt(fit$sigma2)       # sd_e: the SD of the random noise added at each step

  # Generate n_surr new time courses, each with the same AR(1) structure as x
  # but no rhythm. arima.sim() simulates from the fitted model; adding mu shifts
  # the mean back to the original level. Each column of the output is one surrogate.
  replicate(n_surr, {
    as.numeric(arima.sim(list(ar = phi), n = N_BINS, sd = sd_e)) + mu
  })
}

# ── Analysis method: participant-level (Harris & Beale 2025) ─────────────────

ar1_participant_level <- function(subject_dfs, n_surr = 1000, fdr_alpha = 0.05) {

  message(sprintf("  Fitting AR(1) per subject and generating %d surrogates each...", n_surr))

  # Loop over every subject and compute their real and surrogate spectra
  subject_results <- lapply(seq_along(subject_dfs), function(i) {
    message(sprintf("    Subject %d / %d", i, length(subject_dfs)))
    df <- subject_dfs[[i]]

    # Build this subject's 61-point accuracy time course (accuracy at each SOA bin)
    tc <- make_time_course(df)

    # Compute this subject's real amplitude spectrum (detrend → DFT)
    real_sp <- amplitude_spectrum(tc)

    # Fit AR(1) to this subject's time course and generate n_surr surrogate time courses.
    # Apply the same processing (detrend → DFT) to each surrogate to get surrogate spectra.
    # surr_sps is a matrix: n_freq rows × n_surr columns
    surr_mat <- ar1_surrogates(tc, n_surr)
    surr_sps <- apply(surr_mat, 2, function(s) amplitude_spectrum(s))

    # Average across all n_surr surrogate spectra → the expected amplitude at each
    # frequency if the data had only AR(1) structure and no real rhythm
    mean_surr_sp <- rowMeans(surr_sps)

    # Average surrogate time courses in the time domain (before DFT).
    # This is the AR(1) model's expected accuracy trajectory across SOA bins —
    # it captures aperiodic structure but no rhythm.
    mean_surr_tc <- rowMeans(surr_mat)

    # Keep a sample of 20 individual surrogate time courses for plotting.
    # These show the variability that the AR(1) model generates — unlike the
    # mean, individual traces preserve the aperiodic fluctuation structure.
    n_sample     <- min(20, n_surr)
    sample_surr_tcs <- surr_mat[, 1:n_sample, drop = FALSE]

    # Periodic residual: real spectrum minus the AR(1) baseline.
    # A positive residual at a frequency means the real data has more amplitude
    # there than AR(1) noise alone would predict — evidence of a rhythm.
    list(
      real_sp         = real_sp,
      mean_surr       = mean_surr_sp,
      residual        = real_sp - mean_surr_sp,
      tc              = tc,              # real accuracy time course (61 SOA bins)
      mean_surr_tc    = mean_surr_tc,   # mean AR(1) surrogate time course (time domain)
      sample_surr_tcs = sample_surr_tcs # 20 individual surrogate time courses (N_BINS x 20)
    )
  })

  # Collect each subject's residual into one matrix: n_freq rows × n_subjects columns
  residual_mat <- do.call(cbind, lapply(subject_results, `[[`, "residual"))

  # For each frequency, run a one-sided t-test across subjects on the residuals.
  # H0: the residual is zero (no rhythm above AR(1) baseline).
  # H1: the residual is positive (real spectrum exceeds AR(1) baseline — there's a rhythm).
  t_results <- apply(residual_mat, 1, function(r) {
    tt <- t.test(r, mu = 0, alternative = "greater")
    c(t_stat = as.numeric(tt$statistic), p_val = as.numeric(tt$p.value))
  })
  t_stats <- t_results["t_stat", ]   # t-statistic per frequency
  p_vals  <- t_results["p_val",  ]   # uncorrected p-value per frequency

  # Bonferroni-Holm correction across all tested frequencies (Harris & Beale 2025).
  # More conservative than FDR; controls the familywise error rate.
  p_fdr <- p.adjust(p_vals, method = "holm")

  # Compute group mean and variability of the real spectrum across subjects, for plotting
  mean_real <- rowMeans(do.call(cbind, lapply(subject_results, `[[`, "real_sp")))
  mean_surr <- rowMeans(do.call(cbind, lapply(subject_results, `[[`, "mean_surr")))
  sd_real   <- apply(do.call(cbind, lapply(subject_results, `[[`, "real_sp")), 1, sd)
  sem_real  <- sd_real / sqrt(length(subject_dfs))   # SEM = SD / sqrt(N subjects)

  # Return all results as a named list
  list(
    results = data.frame(
      freq        = DFT_FREQS,    # frequency in Hz for each row
      t_statistic = t_stats,      # group t-statistic at each frequency
      p_value     = p_vals,       # uncorrected p-value
      p_corrected = p_fdr,        # FDR-corrected p-value
      significant = p_fdr < fdr_alpha  # TRUE if significant after correction
    ),
    mean_real_spectrum = mean_real,   # group mean real spectrum (for plotting)
    mean_surr_spectrum = mean_surr,   # group mean surrogate spectrum (for plotting)
    sd_real            = sd_real,     # SD of real spectrum across subjects
    sem_real           = sem_real,    # SEM of real spectrum across subjects
    subject_results    = subject_results  # per-subject results list
  )
}

# ── Analysis method: group-level (Brookshire 2022) ───────────────────────────

ar1_group_level <- function(subject_dfs, n_surr = 1000, fdr_alpha = 0.05) {

  message("  Building group-averaged accuracy time course...")

  # Build each subject's 61-point accuracy time course, then average across subjects
  # to get a single group-level time course. This is what Brookshire fits AR(1) to.
  tc_mat   <- do.call(cbind, lapply(subject_dfs, make_time_course))  # 61 × N_subjects
  group_tc <- rowMeans(tc_mat, na.rm = TRUE)                          # 61-point group mean

  # Compute the amplitude spectrum of the group time course
  real_sp <- amplitude_spectrum(group_tc)

  message(sprintf("  Fitting AR(1) to group time course and generating %d surrogates...", n_surr))

  # Fit AR(1) to the group time course and simulate n_surr surrogate group time courses.
  # Apply the same processing (detrend → DFT) to each surrogate.
  # surr_sps is n_freq × n_surr.
  surr_mat <- ar1_surrogates(group_tc, n_surr)
  surr_sps <- apply(surr_mat, 2, function(s) amplitude_spectrum(s))

  # P-value at each frequency: what proportion of surrogates had amplitude >= the real value?
  # If the real spectrum is unusually large compared to AR(1) surrogates, p is small.
  p_vals <- sapply(seq_along(real_sp), function(i) {
    mean(surr_sps[i, ] >= real_sp[i])
  })

  # Bonferroni-Holm correction across frequencies
  p_fdr <- p.adjust(p_vals, method = "holm")

  # Summarise the surrogate distribution for plotting:
  # mean = typical AR(1) amplitude; 95th percentile = where 5% of surrogates exceed
  surr_mean <- rowMeans(surr_sps)
  surr_95   <- apply(surr_sps, 1, quantile, probs = 0.95)

  list(
    results = data.frame(
      freq        = DFT_FREQS,    # frequency in Hz for each row
      amplitude   = real_sp,      # empirical amplitude at each frequency
      p_value     = p_vals,       # proportion of surrogates exceeding empirical amplitude
      p_corrected = p_fdr,        # FDR-corrected p-value
      significant = p_fdr < fdr_alpha
    ),
    real_spectrum     = real_sp,    # empirical group spectrum
    surrogate_mean    = surr_mean,  # mean of surrogate spectra (for plotting)
    surrogate_95      = surr_95,    # 95th percentile of surrogate spectra (for plotting)
    surrogate_spectra = surr_sps    # full surrogate matrix (n_freq × n_surr)
  )
}

# ── Interactive HTML dashboard: per-participant time courses ──────────────────

# Generates one HTML section per participant showing:
#   Left panel  — overlay: empirical time course + AR(1) mean surrogate on the same axes
#   Right panel — side by side: empirical and AR(1) mean in separate subplots
# Requires the 'plotly' and 'htmltools' packages.
generate_participant_dashboard <- function(subject_results, sub_ids_loaded,
                                           n_surr, out) {

  for (pkg in c("plotly", "htmltools")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      warning(sprintf(
        "Package '%s' is needed for the HTML dashboard. Install with install.packages('%s'). Skipping.",
        pkg, pkg))
      return(invisible(NULL))
    }
  }

  message("  Building interactive HTML dashboard...")

  sections <- lapply(seq_along(subject_results), function(i) {
    sr     <- subject_results[[i]]
    sub_id <- sub_ids_loaded[i]

    # ── Overlay: both lines on the same panel ──────────────────────────────
    p_overlay <- plot_ly() %>%
      add_lines(x = SOA_BINS, y = sr$tc,
                name = "Empirical",
                line = list(color = "#CC79A7", width = 2)) %>%
      add_lines(x = SOA_BINS, y = sr$mean_surr_tc,
                name = "AR(1) mean",
                line = list(color = "#88CCEE", width = 2, dash = "dash")) %>%
      layout(
        title  = list(text = "Overlay", font = list(size = 13), y = 0.97, x = 0.5, xanchor = "center"),
        xaxis  = list(title = "SOA (s)"),
        yaxis  = list(title = "Accuracy"),
        legend = list(orientation = "h", y = -0.2, x = 0.5, xanchor = "center"),
        margin = list(t = 40, b = 70)
      )

    # ── Side by side: empirical and AR(1) mean in separate subplots ───────
    p_emp <- plot_ly() %>%
      add_lines(x = SOA_BINS, y = sr$tc,
                name = "Empirical", showlegend = FALSE,
                line = list(color = "#CC79A7", width = 2)) %>%
      layout(xaxis = list(title = "SOA (s)"),
             yaxis = list(title = "Accuracy"),
             annotations = list(list(
               text = "Empirical", x = 0.5, y = 1.12,
               xref = "paper", yref = "paper",
               showarrow = FALSE, font = list(size = 12))))

    p_ar1 <- plot_ly() %>%
      add_lines(x = SOA_BINS, y = sr$mean_surr_tc,
                name = "AR(1) mean", showlegend = FALSE,
                line = list(color = "#88CCEE", width = 2, dash = "dash")) %>%
      layout(xaxis = list(title = "SOA (s)"),
             yaxis = list(title = "Accuracy"),
             annotations = list(list(
               text = "AR(1) Mean Surrogate", x = 0.5, y = 1.12,
               xref = "paper", yref = "paper",
               showarrow = FALSE, font = list(size = 12))))

    p_side <- subplot(p_emp, p_ar1, shareY = TRUE, titleX = TRUE,
                      widths = c(0.5, 0.5)) %>%
      layout(
        title  = list(text = "Side by Side", font = list(size = 13), y = 0.97, x = 0.5, xanchor = "center"),
        margin = list(t = 55, b = 50)
      )

    # ── Individual surrogate traces: empirical + 20 AR(1) samples ─────────
    p_traces <- plot_ly()

    # Add each surrogate trace in translucent blue; only the first gets a
    # legend entry so the legend doesn't repeat 20 times.
    for (j in seq_len(ncol(sr$sample_surr_tcs))) {
      p_traces <- p_traces %>%
        add_lines(
          x            = SOA_BINS,
          y            = sr$sample_surr_tcs[, j],
          line         = list(color = "rgba(136,204,238,0.35)", width = 1),
          name         = "AR(1) samples",
          showlegend   = (j == 1),
          legendgroup  = "surr"
        )
    }

    # Empirical on top so it's not hidden by the surrogate traces
    p_traces <- p_traces %>%
      add_lines(
        x           = SOA_BINS,
        y           = sr$tc,
        name        = "Empirical",
        line        = list(color = "#CC79A7", width = 2.5),
        legendgroup = "emp"
      ) %>%
      layout(
        title  = list(text = sprintf("Empirical + %d AR(1) traces",
                                     ncol(sr$sample_surr_tcs)),
                      font = list(size = 13), y = 0.97, x = 0.5, xanchor = "center"),
        xaxis  = list(title = "SOA (s)"),
        yaxis  = list(title = "Accuracy"),
        legend = list(orientation = "h", y = -0.2, x = 0.5, xanchor = "center"),
        margin = list(t = 40, b = 70)
      )

    # ── Wrap all three plots in an HTML section for this participant ───────
    div(
      style = "border-bottom: 2px solid #ddd; padding: 20px 0 4px;",
      h2(sprintf("Participant: %s", sub_id),
         style = "margin: 0 0 10px; font-size: 1.15em; color: #333;"),
      div(
        style = "display: flex; gap: 12px;",
        div(style = "flex: 1; min-width: 0;", p_overlay),
        div(style = "flex: 1; min-width: 0;", p_side),
        div(style = "flex: 1; min-width: 0;", p_traces)
      )
    )
  })

  # Assemble the full HTML page
  page <- tagList(
    tags$head(
      tags$title("AR(1) Participant Dashboard"),
      tags$style(HTML(
        "body { font-family: sans-serif; max-width: 1500px; margin: 0 auto;
                padding: 24px; background: #f9f9f9; }
         h1 { color: #222; margin-bottom: 4px; }
         h2 { color: #444; }"
      ))
    ),
    h1("AR(1) Surrogate Analysis — Participant Time Courses"),
    p(sprintf(
      "%d participants | %d AR(1) surrogates each | Pink = empirical | Blue dashed = AR(1) mean",
      length(subject_results), n_surr)),
    tagList(sections)
  )

  out_path <- file.path(out, "ar1_participant_dashboard.html")
  save_html(page, out_path, libdir = "ar1_dashboard_libs")
  message(sprintf("  Dashboard saved to: %s", out_path))
  invisible(out_path)
}

# ── MAIN WRAPPER ─────────────────────────────────────────────────────────────

run_ar1_analysis <- function(
    preproc_root = "~/Desktop/FSA/preprocessed",
    results_root = "~/Desktop/FSA/results_ar1",
    method       = "participant",   # "participant" (Harris & Beale) or "group" (Brookshire)
    n_surr       = 1000,            # number of AR(1) surrogate time courses per subject/group
    fdr_alpha    = 0.05,
    freq_min     = 1,               # minimum frequency to retain in output (Hz)
    freq_max     = 30,              # maximum frequency to retain in output (Hz)
    sub_ids      = NULL,            # optional: restrict to these subject folder names
    seed         = 42
) {

  # Fix random seed so results are reproducible across runs
  set.seed(seed)

  # Validate the method argument up front so errors are clear
  if (!method %in% c("participant", "group")) {
    stop("method must be 'participant' or 'group'")
  }

  message(sprintf(
    "AR(1) surrogate analysis | method=%s | n_surr=%d | alpha=%.2f",
    method, n_surr, fdr_alpha
  ))

  # ── Load data ───────────────────────────────────────────────────────────────

  message("Loading preprocessed data...")

  # Find all subject subfolders inside preproc_root (one folder per subject)
  sub_folders <- list.dirs(path.expand(preproc_root), full.names = TRUE, recursive = FALSE)

  # If sub_ids is provided, keep only the specified subjects
  if (!is.null(sub_ids)) sub_folders <- sub_folders[basename(sub_folders) %in% sub_ids]

  # Read each subject's preproc.csv; skip folders that don't have one
  subject_dfs <- lapply(sub_folders, function(folder) {
    f <- file.path(folder, "preproc.csv")
    if (!file.exists(f)) return(NULL)
    df       <- read.csv(f)
    df$subID <- basename(folder)   # tag each row with its subject ID
    df
  })

  # Drop any NULLs (folders where no preproc.csv was found)
  subject_dfs    <- Filter(Negate(is.null), subject_dfs)
  sub_ids_loaded <- sapply(subject_dfs, function(df) df$subID[1])

  if (length(subject_dfs) == 0) stop("No preproc.csv files found in ", preproc_root)
  message(sprintf("Loaded %d subjects", length(subject_dfs)))

  # ── Run analysis ────────────────────────────────────────────────────────────

  # Dispatch to the appropriate analysis function based on the method argument
  result <- if (method == "participant") {
    ar1_participant_level(subject_dfs, n_surr = n_surr, fdr_alpha = fdr_alpha)
  } else {
    ar1_group_level(subject_dfs, n_surr = n_surr, fdr_alpha = fdr_alpha)
  }

  # Keep only frequencies within the requested range (default: all, 1–30 Hz)
  keep           <- result$results$freq >= freq_min & result$results$freq <= freq_max
  result$results <- result$results[keep, ]

  # ── Print summary ───────────────────────────────────────────────────────────

  sig <- result$results[result$results$significant, ]
  cat("\n=== AR(1) ANALYSIS RESULTS ===\n")
  cat(sprintf("Method:   %s\n", ifelse(method == "participant",
              "Participant-level (Harris & Beale 2025)", "Group-level (Brookshire 2022)")))
  cat(sprintf("Subjects: %d | Surrogates: %d\n", length(subject_dfs), n_surr))
  if (nrow(sig) > 0) {
    cat("Significant frequencies (FDR-corrected):\n")
    print(sig)
  } else {
    cat("No significant frequencies detected.\n")
  }

  # ── Save results ─────────────────────────────────────────────────────────────

  out <- path.expand(results_root)
  if (!dir.exists(out)) dir.create(out, recursive = TRUE)   # create output folder if needed
  write.csv(result$results, file.path(out, "ar1_significance_results.csv"), row.names = FALSE)
  message(sprintf("Results saved to %s", out))

  # ── Plots ────────────────────────────────────────────────────────────────────

  # Frequencies and significant rows, used by both plot branches below
  freq_keep <- result$results$freq
  sig_freqs <- result$results %>% filter(significant)

  if (method == "participant") {

    # ── Intermediate plot: per-participant time courses + AR(1) fit ─────────────
    # Build a long data frame: each subject contributes two rows per SOA bin —
    # one for their real accuracy time course, one for the mean AR(1) surrogate.
    tc_plot_df <- do.call(rbind, lapply(seq_along(result$subject_results), function(i) {
      sr <- result$subject_results[[i]]
      rbind(
        data.frame(SOA   = SOA_BINS,
                   value = sr$tc,
                   type  = "Empirical",
                   subID = sub_ids_loaded[i]),
        data.frame(SOA   = SOA_BINS,
                   value = sr$mean_surr_tc,
                   type  = "AR(1) mean surrogate",
                   subID = sub_ids_loaded[i])
      )
    }))

    n_subs   <- length(result$subject_results)
    n_cols   <- min(4, n_subs)                          # up to 4 panels per row
    n_rows   <- ceiling(n_subs / n_cols)
    fig_h    <- max(3, n_rows * 2.5)                    # scale plot height with number of rows

    p_tc <- ggplot(tc_plot_df, aes(x = SOA, y = value, color = type)) +
      geom_line(linewidth = 0.6) +
      facet_wrap(~ subID, ncol = n_cols) +
      scale_color_manual(values = c("Empirical"            = "#CC79A7",
                                    "AR(1) mean surrogate" = "#88CCEE")) +
      labs(
        title    = "Participant Time Courses with AR(1) Model Fit",
        subtitle = sprintf(
          "Pink = observed accuracy per SOA bin | Blue = mean of %d AR(1) surrogate time courses",
          n_surr),
        x = "SOA (s)", y = "Accuracy", color = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(legend.position = "top",
            strip.text      = element_text(size = 8))

    ggsave(file.path(out, "ar1_participant_timecourses_overlay.png"),
           p_tc, width = n_cols * 3, height = fig_h)
    print(p_tc)

    # Static side-by-side PNG: each participant gets two panels (Empirical | AR(1) Mean).
    # Achieved by faceting on both subID and type, laid out as a grid.
    tc_side_df <- tc_plot_df %>%
      mutate(type = factor(type,
                           levels = c("Empirical", "AR(1) mean surrogate")))

    p_tc_side <- ggplot(tc_side_df, aes(x = SOA, y = value, color = type)) +
      geom_line(linewidth = 0.6) +
      facet_grid(subID ~ type) +
      scale_color_manual(values = c("Empirical"            = "#CC79A7",
                                    "AR(1) mean surrogate" = "#88CCEE")) +
      labs(
        title    = "Participant Time Courses — Side by Side",
        subtitle = sprintf(
          "Pink = observed accuracy | Blue = mean of %d AR(1) surrogate time courses", n_surr),
        x = "SOA (s)", y = "Accuracy", color = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(legend.position = "none",
            strip.text.y    = element_text(size = 7, angle = 0))

    side_h <- max(3, n_subs * 1.6)
    ggsave(file.path(out, "ar1_participant_timecourses_sidebyside.png"),
           p_tc_side, width = 7, height = side_h)
    print(p_tc_side)

    # Interactive HTML dashboard (overlay + side-by-side per participant, scrollable)
    generate_participant_dashboard(result$subject_results, sub_ids_loaded, n_surr, out)

    # ── Spectrum plots ──────────────────────────────────────────────────────────

    # Assemble a tidy data frame for ggplot with both empirical and surrogate spectra.
    # Each frequency appears twice: once for the real spectrum, once for the surrogate mean.
    plot_df <- tibble(
      freq      = rep(freq_keep, 2),
      type      = rep(c("Empirical", "AR(1) surrogate mean"), each = length(freq_keep)),
      amplitude = c(result$mean_real_spectrum[keep],
                    result$mean_surr_spectrum[keep]),
      sem       = c(result$sem_real[keep], rep(NA, sum(keep)))   # SEM only for empirical
    ) %>%
      mutate(
        lower = amplitude - sem,   # lower edge of ±1 SEM ribbon
        upper = amplitude + sem    # upper edge of ±1 SEM ribbon
      )

    # Position significance markers just above the tallest point in the plot
    y_star <- max(result$mean_real_spectrum[keep]) * 1.08

    # Plot 1: group mean empirical spectrum vs mean AR(1) surrogate spectrum.
    # The shaded ribbon shows ±1 SEM across subjects for the empirical spectrum.
    # Stars mark frequencies that survived FDR correction.
    p1 <- ggplot(plot_df, aes(x = freq, y = amplitude, color = type, fill = type)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
      geom_line(linewidth = 0.9) +
      geom_point(size = 1.5) +
      { if (nrow(sig_freqs) > 0)
          geom_point(data = sig_freqs, aes(x = freq, y = y_star),
                     inherit.aes = FALSE, shape = 8, size = 3, color = "black")
      } +
      scale_color_manual(values = c("Empirical" = "#CC79A7",
                                    "AR(1) surrogate mean" = "#88CCEE")) +
      scale_fill_manual(values  = c("Empirical" = "#CC79A7",
                                    "AR(1) surrogate mean" = "#88CCEE")) +
      labs(
        title    = "Mean Empirical vs. AR(1) Surrogate Spectrum (Participant-level)",
        subtitle = sprintf(
          "N = %d subjects | %d surrogates per subject | shaded = ±1 SEM | * = FDR p<%.2f",
          length(subject_dfs), n_surr, fdr_alpha),
        x = "Frequency (Hz)", y = "Amplitude", color = NULL, fill = NULL
      ) +
      theme_minimal() +
      theme(legend.position = "top")

    ggsave(file.path(out, "ar1_mean_spectra.png"), p1, width = 9, height = 5.5)
    print(p1)

    # Plot 2: t-statistic at each frequency.
    # Positive values mean the real spectrum exceeds the AR(1) baseline for that subject group.
    # Dashed line at zero is the null (no rhythm above AR(1) noise).
    # Stars again mark FDR-significant frequencies.
    t_df <- result$results %>% filter(freq >= freq_min, freq <= freq_max)
    p2 <- ggplot(t_df, aes(x = freq, y = t_statistic)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
      geom_line(color = "#CC79A7", linewidth = 0.9) +
      geom_point(aes(color = significant), size = 2) +
      scale_color_manual(values = c("TRUE" = "black", "FALSE" = "#CC79A7")) +
      { if (nrow(sig_freqs) > 0)
          geom_point(data = sig_freqs, aes(x = freq, y = t_statistic),
                     shape = 8, size = 3, color = "black", inherit.aes = FALSE)
      } +
      labs(
        title    = "t-statistic Across Frequencies (Participant-level AR(1))",
        subtitle = sprintf("One-sided t-test on periodic residuals | FDR alpha=%.2f", fdr_alpha),
        x = "Frequency (Hz)", y = "t-statistic", color = "FDR significant"
      ) +
      theme_minimal()

    ggsave(file.path(out, "ar1_t_statistic.png"), p2, width = 9, height = 5)
    print(p2)

  } else {

    # Assemble plot data for the group-level method.
    # Shows the real group spectrum against the surrogate distribution.
    plot_df <- tibble(
      freq      = freq_keep,
      empirical = result$real_spectrum[keep],     # real group amplitude at each frequency
      surr_mean = result$surrogate_mean[keep],    # mean of n_surr AR(1) surrogate spectra
      surr_95   = result$surrogate_95[keep]       # 95th percentile of surrogate spectra
    )

    y_star <- max(plot_df$empirical) * 1.08

    # Plot: real group spectrum (pink) overlaid on the AR(1) surrogate distribution (blue).
    # Shaded ribbon spans from the surrogate mean up to the 95th percentile —
    # the real spectrum must exceed the top of this band to be significant.
    p1 <- ggplot(plot_df, aes(x = freq)) +
      geom_ribbon(aes(ymin = surr_mean, ymax = surr_95),
                  fill = "#88CCEE", alpha = 0.3) +
      geom_line(aes(y = surr_mean), color = "#88CCEE", linewidth = 0.9,
                linetype = "dashed") +
      geom_line(aes(y = empirical), color = "#CC79A7", linewidth = 0.9) +
      geom_point(aes(y = empirical), color = "#CC79A7", size = 1.5) +
      { if (nrow(sig_freqs) > 0)
          geom_point(data = sig_freqs, aes(x = freq, y = y_star),
                     inherit.aes = FALSE, shape = 8, size = 3, color = "black")
      } +
      labs(
        title    = "Group Empirical Spectrum vs. AR(1) Surrogate Distribution (Group-level)",
        subtitle = sprintf(
          "N = %d subjects | %d surrogates | shaded = surrogate mean to 95th pct | * = FDR p<%.2f",
          length(subject_dfs), n_surr, fdr_alpha),
        x = "Frequency (Hz)", y = "Amplitude"
      ) +
      theme_minimal()

    ggsave(file.path(out, "ar1_group_spectrum.png"), p1, width = 9, height = 5.5)
    print(p1)
  }

  invisible(result)
}

# --- Example calls ---

# Participant-level method (Harris & Beale 2025) on simulated data
# run_ar1_analysis(preproc_root = "~/Desktop/FSA/simulated",
#                  results_root = "~/Desktop/FSA/results_ar1_participant",
#                  method       = "participant")

# Group-level method (Brookshire 2022) on simulated data
# run_ar1_analysis(preproc_root = "~/Desktop/FSA/simulated",
#                  results_root = "~/Desktop/FSA/results_ar1_group",
#                  method       = "group")

# On real preprocessed data
# run_ar1_analysis(preproc_root = "~/Desktop/FSA/preprocessed",
#                  results_root = "~/Desktop/FSA/results_ar1_participant",
#                  method       = "participant")

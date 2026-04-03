# ══════════════════════════════════════════════════════════════════════════════
# DOGCATCHER DETECTION ALGORITHMS — SINGLE SOURCE OF TRUTH
#
# All detection algorithms live here. Sourced by:
#   - dogcatcher.R (main pipeline)
#   - dogcatcher_benchmark.R (benchmarking)
#
# ALL detectors operate on exon-normalized signal (mean_cov_norm):
#   mean_cov_norm = downstream window mean coverage / gene body exon reference
#   1.0 = same signal as gene body, 0 = background
#
# Each detector takes a coverage profile (data.table from extract_coverage_profile)
# and returns: list(length = bp, confidence = 0-1 or NA, method = "name")
#
# Profile columns: window_idx, start_pos, end_pos, cov_frac, mean_cov,
#                  max_cov, median_cov, mean_cov_norm
#
# To add a new detector:
#   1. Write detect_mymethod(profile, window_size, threshold) → list(length, confidence, method)
#   2. Add it to DETECTOR_REGISTRY at the bottom
#   3. Use --detector mymethod on the command line
# ══════════════════════════════════════════════════════════════════════════════

#' Sliding window detector — the default Dogcatcher algorithm.
#' Walks exon-normalized signal and extends while downstream coverage
#' is >= threshold fraction of gene body exon reference.
#' threshold = fraction of gene body signal (e.g., 0.05 = 5%)
#' Fast, simple, no dependencies.
detect_sliding_window <- function(profile, window_size, threshold) {
  if (nrow(profile) == 0) return(list(length = 0, confidence = NA_real_, method = "sliding_window"))

  signal <- profile$mean_cov_norm

  last_passing <- 0
  for (i in seq_len(nrow(profile))) {
    if (!is.na(signal[i]) && signal[i] >= threshold) {
      last_passing <- i
    } else {
      break
    }
  }

  rt_length <- last_passing * window_size
  conf <- if (last_passing > 0 && !is.na(signal[last_passing])) signal[last_passing] else NA_real_

  list(length = rt_length, confidence = conf, method = "sliding_window")
}

#' Changepoint detector — finds where exon-normalized coverage shifts.
#' Uses PELT algorithm (Pruned Exact Linear Time) for mean change detection
#' on the normalized signal. No hardcoded threshold — learns the breakpoint
#' from the data itself.
#' Requires: changepoint package
detect_changepoint <- function(profile, window_size, threshold) {
  if (nrow(profile) == 0) return(list(length = 0, confidence = NA_real_, method = "changepoint"))

  signal <- profile$mean_cov_norm
  signal[is.na(signal)] <- 0

  if (length(signal) < 4 || all(signal == 0)) {
    return(list(length = 0, confidence = NA_real_, method = "changepoint"))
  }

  if (!requireNamespace("changepoint", quietly = TRUE)) {
    warning("changepoint package not installed - falling back to sliding_window")
    return(detect_sliding_window(profile, window_size, threshold))
  }

  result <- tryCatch({
    cp <- changepoint::cpt.mean(signal, method = "PELT", penalty = "BIC",
                                 minseglen = 2)
    cps <- changepoint::cpts(cp)

    if (length(cps) == 0) {
      # No changepoint found — either all readthrough or all background
      if (mean(signal) >= threshold) nrow(profile) else 0L
    } else {
      # Find first changepoint where signal DROPS
      found <- 0L
      for (j in seq_along(cps)) {
        pre_start <- if (j == 1) 1 else cps[j - 1] + 1
        pre_mean <- mean(signal[pre_start:cps[j]])
        post_end <- if (j < length(cps)) cps[j + 1] else length(signal)
        post_mean <- mean(signal[(cps[j] + 1):post_end])

        if (pre_mean > post_mean) {
          found <- cps[j]
          break
        }
      }
      if (found == 0L) nrow(profile) else found
    }
  }, error = function(e) 0L)

  rt_length <- as.integer(result) * window_size

  # Confidence: Cohen's d effect size between pre/post segments
  conf <- tryCatch({
    if (result > 0 && result < nrow(profile)) {
      pre_vals <- signal[1:result]
      post_vals <- signal[(result + 1):length(signal)]
      pooled_sd <- sqrt((var(pre_vals) + var(post_vals)) / 2)
      if (pooled_sd > 0) {
        d <- abs(mean(pre_vals) - mean(post_vals)) / pooled_sd
        min(d / 3, 1)
      } else NA_real_
    } else NA_real_
  }, error = function(e) NA_real_)

  list(length = rt_length, confidence = conf, method = "changepoint")
}

#' HMM detector — 2-state Hidden Markov Model (readthrough vs background).
#' Emission: exon-normalized coverage per window.
#' Handles noisy/gapped coverage naturally via state transitions.
#' Returns posterior probability per window for confidence scoring.
#' Best suited for single-cell (sparse, noisy) data.
#' Requires: depmixS4 package
detect_hmm <- function(profile, window_size, threshold) {
  if (nrow(profile) == 0) return(list(length = 0, confidence = NA_real_, method = "hmm"))

  signal <- profile$mean_cov_norm
  signal[is.na(signal)] <- 0

  # Need sufficient data and variance
  if (length(signal) < 6 || all(signal == 0)) {
    return(list(length = 0, confidence = NA_real_, method = "hmm"))
  }

  if (sd(signal) < 0.01) {
    if (mean(signal) > 0) {
      return(list(length = nrow(profile) * window_size, confidence = 0.5, method = "hmm"))
    } else {
      return(list(length = 0, confidence = 0.5, method = "hmm"))
    }
  }

  if (!requireNamespace("depmixS4", quietly = TRUE)) {
    warning("depmixS4 package not installed - falling back to sliding_window")
    return(detect_sliding_window(profile, window_size, threshold))
  }

  result <- tryCatch({
    df <- data.frame(cov = signal)

    # 2-state HMM with informative initial state prior
    mod <- depmixS4::depmix(
      cov ~ 1, data = df, nstates = 2,
      family = gaussian(),
      instart = c(0.95, 0.05)  # start in readthrough state
    )

    fit <- suppressWarnings(depmixS4::fit(mod, verbose = FALSE,
                                           emcontrol = depmixS4::em.control(maxit = 100)))
    posteriors <- depmixS4::posterior(fit)

    states <- posteriors$state
    state_means <- tapply(signal, states, mean)
    rt_state <- which.max(state_means)

    # Find last consecutive readthrough window from start
    last_rt <- 0
    for (i in seq_along(states)) {
      if (states[i] == rt_state) {
        last_rt <- i
      } else {
        break
      }
    }

    # Confidence from posterior at boundary
    conf <- if (last_rt > 0 && last_rt < length(states)) {
      posteriors[last_rt, rt_state + 1]
    } else {
      NA_real_
    }

    list(windows = last_rt, confidence = conf)
  }, error = function(e) {
    list(windows = 0, confidence = NA_real_)
  })

  rt_length <- result$windows * window_size
  list(length = rt_length, confidence = result$confidence, method = "hmm")
}

#' Segmented regression detector — fits a piecewise linear model to find
#' the breakpoint where signal transitions from decay to background.
#' Models the biology: readthrough signal decays with distance, then drops
#' to near-zero. The breakpoint is the DoG end.
#'
#' Fits: signal[1:k] ~ a + b*x (decay), signal[k+1:n] ~ c (flat background)
#' Finds k that minimizes total residual sum of squares.
#' Pure base R — no external packages needed.
detect_segmented <- function(profile, window_size, threshold) {
  if (nrow(profile) == 0) return(list(length = 0, confidence = NA_real_, method = "segmented"))

  signal <- profile$mean_cov_norm
  signal[is.na(signal)] <- 0
  n <- length(signal)

  if (n < 4 || all(signal == 0)) {
    return(list(length = 0, confidence = NA_real_, method = "segmented"))
  }

  # Try every possible breakpoint k (from 2 to n-2)
  # For each k: fit linear model to 1:k, flat mean to (k+1):n
  # Pick k that minimizes total RSS
  best_k <- 0L
  best_rss <- Inf
  x <- seq_len(n)

  for (k in 2:(n - 2)) {
    # Left segment: linear fit
    x_left <- x[1:k]
    y_left <- signal[1:k]
    fit_left <- .lm.fit(cbind(1, x_left), y_left)
    rss_left <- sum(fit_left$residuals^2)

    # Right segment: flat (just mean)
    y_right <- signal[(k + 1):n]
    rss_right <- sum((y_right - mean(y_right))^2)

    total_rss <- rss_left + rss_right
    if (total_rss < best_rss) {
      best_rss <- total_rss
      best_k <- k
    }
  }

  # Validate: the right segment should be low (near background)
  if (best_k > 0) {
    right_mean <- mean(signal[(best_k + 1):n])
    left_mean <- mean(signal[1:best_k])
    # If right segment isn't clearly lower, no convincing breakpoint
    if (right_mean >= left_mean * 0.8) {
      # Signal doesn't really drop — either all readthrough or all background
      if (mean(signal) > 0) {
        best_k <- n
      } else {
        best_k <- 0L
      }
    }
  }

  rt_length <- best_k * window_size

  # Confidence: R² improvement from adding the breakpoint vs single linear fit
  conf <- tryCatch({
    if (best_k > 0 && best_k < n) {
      fit_full <- .lm.fit(cbind(1, x), signal)
      rss_full <- sum(fit_full$residuals^2)
      if (rss_full > 0) {
        1 - best_rss / rss_full  # fraction of variance explained by breakpoint
      } else NA_real_
    } else NA_real_
  }, error = function(e) NA_real_)

  list(length = rt_length, confidence = conf, method = "segmented")
}

#' Bayesian changepoint detector — computes posterior probability of a
#' changepoint at each window position. Reports the most probable boundary
#' and gives a full posterior for confidence scoring.
#'
#' At each candidate breakpoint k, computes:
#'   P(cp at k) ∝ P(data[1:k] | N(μ1,σ1)) × P(data[k+1:n] | N(μ2,σ2))
#' with conjugate normal-inverse-gamma priors.
#' Pure base R — no external packages needed.
detect_bayesian_changepoint <- function(profile, window_size, threshold) {
  if (nrow(profile) == 0) return(list(length = 0, confidence = NA_real_, method = "bayesian_changepoint"))

  signal <- profile$mean_cov_norm
  signal[is.na(signal)] <- 0
  n <- length(signal)

  if (n < 4 || all(signal == 0)) {
    return(list(length = 0, confidence = NA_real_, method = "bayesian_changepoint"))
  }

  # Log marginal likelihood of data[i:j] under normal model
  # Using conjugate prior: N-IG with weak priors
  log_marginal <- function(y) {
    m <- length(y)
    if (m < 2) return(-Inf)
    ybar <- mean(y)
    ss <- sum((y - ybar)^2)
    # Log marginal likelihood under conjugate normal model
    # -m/2 * log(2*pi) - (m-1)/2 * log(ss/m) + lgamma((m-1)/2) - lgamma(1/2) - log(m)/2
    # Simplified: proportional to -(m-1)/2 * log(ss + 0.01) for numerical stability
    -(m - 1) / 2 * log(ss / m + 0.001)
  }

  # Compute log posterior for changepoint at each position
  # P(no changepoint) is also a candidate
  log_probs <- numeric(n + 1)  # positions 1..n = changepoint at k, n+1 = no changepoint

  # No changepoint model
  log_probs[n + 1] <- log_marginal(signal)

  # Changepoint at k (need at least 2 points on each side)
  for (k in 2:(n - 2)) {
    log_probs[k] <- log_marginal(signal[1:k]) + log_marginal(signal[(k + 1):n])
  }
  log_probs[1] <- -Inf
  log_probs[n - 1] <- -Inf
  log_probs[n] <- -Inf

  # Normalize to posterior probabilities
  max_lp <- max(log_probs)
  probs <- exp(log_probs - max_lp)
  probs <- probs / sum(probs)

  # Find the best changepoint (excluding no-changepoint)
  cp_probs <- probs[1:n]
  best_k <- which.max(cp_probs)
  best_prob <- cp_probs[best_k]
  no_cp_prob <- probs[n + 1]

  # Only call a DoG if changepoint model is more probable than no-changepoint
  # AND the left segment has meaningful signal
  if (best_prob > no_cp_prob && mean(signal[1:best_k]) > 0) {
    # Verify the signal actually drops at the breakpoint
    left_mean <- mean(signal[1:best_k])
    right_mean <- mean(signal[(best_k + 1):n])
    if (left_mean > right_mean) {
      rt_length <- best_k * window_size
      conf <- best_prob / (best_prob + no_cp_prob)  # relative confidence vs no-changepoint
    } else {
      # Signal doesn't drop — no DoG
      rt_length <- 0
      conf <- NA_real_
    }
  } else if (no_cp_prob > max(cp_probs) && mean(signal) > 0) {
    # No changepoint but signal is high — entire region is readthrough
    rt_length <- n * window_size
    conf <- no_cp_prob
  } else {
    rt_length <- 0
    conf <- NA_real_
  }

  list(length = rt_length, confidence = conf, method = "bayesian_changepoint")
}

# ══════════════════════════════════════════════════════════════════════════════
# DETECTOR REGISTRY
# ══════════════════════════════════════════════════════════════════════════════
DETECTOR_REGISTRY <- list(
  sliding_window        = detect_sliding_window,
  changepoint           = detect_changepoint,
  hmm                   = detect_hmm,
  segmented             = detect_segmented,
  bayesian_changepoint  = detect_bayesian_changepoint
)

get_detector <- function(name) {
  if (!name %in% names(DETECTOR_REGISTRY)) {
    stop("Unknown detector '", name, "'. Available: ",
         paste(names(DETECTOR_REGISTRY), collapse = ", "))
  }
  DETECTOR_REGISTRY[[name]]
}

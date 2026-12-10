###############################################################################
##                                                                           ##
##   S C A R S   O F   E V A S I O N                                         ##
##   A Nemesis Engine for measuring what it costs to be unpredictable        ##
##                                                                           ##
##   One self-contained research program for RStudio. Base R only           ##
##   (stats, graphics, grDevices, utils): there is nothing to install.       ##
##                                                                           ##
##   HOW TO RUN : open this file in RStudio and press "Source"               ##
##                (Ctrl+Shift+S on Windows/Linux, Cmd+Shift+S on macOS).     ##
##   OUTPUT     : a research-style report in the Console, six figures in     ##
##                the Plots pane, and files in ./scars_of_evasion_output/    ##
##   RUNTIME    : under 1 min ("quick"), about 2-5 min ("standard"),         ##
##                roughly 10-20 min ("thorough") on a typical laptop.        ##
##                                                                           ##
###############################################################################
##
## PAPER MAP - where each part of the "miniature research paper" lives
##   S1  Research question, motivation, hypotheses ....... print_preamble()
##   S2  Mathematical framework ........................... comment block below
##   S3  Data generation (all data are generated here) ... run_engine()
##   S4  Core algorithm: the Nemesis Engine .............. run_engine()
##   S5  Measurement: the independent observer panel ..... scar_stats(), calibrate_null()
##   S6  Baselines and controls ........................... fair coin, shuffle, block
##                                                          shuffle, Markov surrogate, mirror
##   S7  Experiments E0-E6 ................................ experiment_*()
##   S8  Perturbation, ablation, robustness ............... E3 (dilution), E6, seeds everywhere
##   S9  Visualization .................................... fig_*()
##   S10 Results, interpretation, limitations ............. build_findings(), print_closing()
##
## ---------------------------------------------------------------------------
## S2. MATHEMATICAL FRAMEWORK
##
## A predictor maps a binary history x_1..x_{t-1} to p_t = P(x_t = 1).
## Following Ville (1939) we turn every predictor into a gambler that bets its
## belief on each bit at even odds (Kelly betting). Its log-wealth
##       log2 W_n = sum_t log2( 2 * p_t(x_t) )
## counts the bits of structure it has extracted. On a genuinely random
## sequence E[log2 W_n] <= 0 for every predictor; a predictor "exploits" a
## sequence when its wealth grows.
##
## A ZOO is a population of predictors with different inductive biases.
## Its Bayesian crowd forecast is the wealth-weighted average
##       p_mix(t) = sum_i pi_i(t) p_i(t),   pi_i(t) proportional to prior_i * W_i(t).
##
## THE NEMESIS ENGINE emits each next bit AGAINST a target forecaster p_t:
##       q_t = P(x_t = 1) = logistic( -beta * logit(p_t) )          ("tempering")
## beta = 0 is a fair coin; beta = Inf always emits the bit the target thinks
## less likely (the "hard nemesis"). Against the Bayesian crowd the hard
## nemesis makes the crowd's wealth non-increasing, so from the moment it starts
## no member can gain more than log2(1 / its current posterior weight) bits:
## the sequence is unpredictable TO THE ZOO by construction. The question is
## what that costs, and who else can tell.
##
## Quantities (bits unless stated):
##   evasion gain   Gamma_n = E_fair[log2 W_n] - E_beta[log2 W_n]   (target's extra loss)
##   detectability  KL_n = KL(law of the beta-process || fair coin)  (nats)
##                  d'_n = sqrt(2 KL_n): separation of the optimal detector
##   confidence     S_n  = sum_t logit(p_t)^2                        (target's squared log-odds)
##
## Exact decomposition used throughout (elementary algebra, applied per bit):
##   E_q[log2 2p(x)] = -0.5*log2(1/(4p(1-p)))  -  (1/2 - q) * logit(p)/ln 2
##                     \___ confidence tax ___/     \__ contradiction loss __/
##   so  Gamma_n = Contradiction_n - HumilityDividend_n, where the humility
##   dividend is the confidence tax a learning target stops paying because the
##   evader has made it less sure of itself.
## Small-tilt theory (tested in E5):  at fixed optimal-detector separation d',
##   Contradiction* ~= (d'/2) * sqrt(S_n) / ln 2,
##   i.e. stealthy evasion scales like sqrt(n) against a forecaster whose
##   confidence never decays, but only like sqrt(log n) against a calibrated
##   learner whose log-odds shrink like 1/sqrt(t).
## Cauchy-Schwarz corollary (tested in E3): at equal d', "tempering" (tilting in
##   proportion to the target's confidence) imposes more contradiction than
##   "dilution" (hard nemesis diluted with coin flips) by the factor
##   A = sqrt(n*sum l_t^2)/sum|l_t| >= 1  (l_t = logit of the target forecast).
## Regret scale (used in E5): a Bayesian crowd that contains the frequency
##   counter KT0 loses at most about 0.5*log2(n) + 1 + log2(9) bits on ANY
##   sequence (KT regret plus the price of a uniform prior over 9 members),
##   while its expected log-wealth on fair coins is <= 0. So no evader, however
##   hostile, can drain it by much more than that (warm-up effects aside).
###############################################################################


## ============================================================================
## S0. CONFIGURATION AND REPRODUCIBILITY CONTROLS
## ============================================================================
CONFIG <- list(
  mode        = "thorough",   # "quick" | "standard" | "thorough"
  master_seed = 20260927L,    # change to re-run the entire study on independent randomness
  out_dir     = file.path(getwd(), "scars_of_evasion_output"),
  show_plots  = interactive(),  # draw figures in the RStudio Plots pane
  save_files  = TRUE            # write PNG/PDF figures, CSV tables and a text report
)
## Optional overrides without editing the file (useful for Rscript batch runs):
if (nzchar(Sys.getenv("SOE_MODE"))) CONFIG$mode <- Sys.getenv("SOE_MODE")
if (nzchar(Sys.getenv("SOE_SEED"))) CONFIG$master_seed <- as.integer(Sys.getenv("SOE_SEED"))
if (nzchar(Sys.getenv("SOE_OUT")))  CONFIG$out_dir <- Sys.getenv("SOE_OUT")

if (getRversion() < "3.6.0") stop("Scars of Evasion needs R >= 3.6.0.")

study_sizes <- function(mode) {
  switch(mode,
    quick    = list(n_main = 1024L, law_n = c(256L, 512L, 1024L, 2048L),
                    reps_main = 6L, reps_law = 3L, reps_tour = 4L, reps_mig = 4L,
                    reps_abl = 3L, null_sizes = c(250L, 200L, 200L),
                    n_boot = 500L, n_hodge_null = 1000L, n_llr_check = 80L),
    standard = list(n_main = 2048L, law_n = c(256L, 512L, 1024L, 2048L, 4096L),
                    reps_main = 12L, reps_law = 6L, reps_tour = 8L, reps_mig = 6L,
                    reps_abl = 6L, null_sizes = c(500L, 400L, 400L),
                    n_boot = 2000L, n_hodge_null = 2000L, n_llr_check = 200L),
    thorough = list(n_main = 4096L, law_n = c(256L, 512L, 1024L, 2048L, 4096L, 8192L),
                    reps_main = 30L, reps_law = 16L, reps_tour = 20L, reps_mig = 15L,
                    reps_abl = 15L, null_sizes = c(1200L, 1000L, 1000L),
                    n_boot = 4000L, n_hodge_null = 5000L, n_llr_check = 500L),
    stop("CONFIG$mode must be 'quick', 'standard' or 'thorough'."))
}

## Fixed design constants (documented in the report)
PREFIX_LEN     <- 32L                              # fair-coin warm-up bits (differ by seed)
BETA_GRID      <- c(0, 2^seq(-6, 4), Inf)          # evasion temperatures
DILUTION_GRID  <- c(0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.35)  # fixed contrarian tilts
MAIN_ZOO       <- c("KT0", "KT1", "KT2", "KT3", "EMA", "ALT", "STREAK", "MATCH", "PERIOD")
LEARNERS       <- c("KT0", "KT1", "KT2", "KT3", "MATCH", "PERIOD")
DPRIME_STEALTH <- 1      # "stealthy" = the optimal detector's separation is d' = 1
Z_SIG          <- 3      # |z| threshold used to call an individual scar statistic significant


## ============================================================================
## UTILITIES: logging, formatting, seeds
## ============================================================================
.SOE <- new.env(parent = emptyenv())
.SOE$lines <- character(0)

say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  .SOE$lines <- c(.SOE$lines, txt)
  invisible(txt)
}
rule      <- function(ch = "-") say(strrep(ch, 78))
header    <- function(title) { say(""); rule("="); say(title); rule("=") }
subheader <- function(title) { say(""); say(title); rule("-") }
wrap_say  <- function(txt, indent = "  ") {
  for (l in strwrap(txt, width = 78 - nchar(indent), prefix = indent)) say(l)
}
fmt <- function(x, d = 3) {
  out <- formatC(x, digits = d, format = "f")
  out[is.na(x)] <- "NA"
  out
}
fmt_p <- function(p) ifelse(is.na(p), "NA",
                            ifelse(p < 0.001, "<0.001", formatC(p, digits = 3, format = "f")))
fmt_ci <- function(est, lo, hi, d = 3) paste0(fmt(est, d), " [", fmt(lo, d), ", ", fmt(hi, d), "]")
beta_label <- function(b) vapply(b, function(v) {
  if (is.na(v)) "NA" else if (is.infinite(v)) "Inf" else if (v == 0) "0" else
    if (v < 1) paste0("1/", round(1 / v)) else sprintf("%g", v)
}, "")
elapsed_since <- function(t0) proc.time()[["elapsed"]] - t0

## Deterministic sub-seeds: every experiment/replicate gets its own stream that
## depends only on CONFIG$master_seed and a text label (djb2-style string hash).
seed_for <- function(...) {
  key <- paste(CONFIG$master_seed, ..., sep = "|")
  h <- 5381
  for (b in utf8ToInt(key)) h <- (h * 33 + b) %% 2147483647
  as.integer(h)
}

## Wilson score interval for a binomial proportion
wilson <- function(k, n, z = 1.96) {
  if (n == 0) return(c(NA, NA))
  ph <- k / n
  den <- 1 + z^2 / n
  ctr <- (ph + z^2 / (2 * n)) / den
  hw <- z * sqrt(ph * (1 - ph) / n + z^2 / (4 * n^2)) / den
  c(max(0, ctr - hw), min(1, ctr + hw))
}


## ============================================================================
## S3/S4. THE PREDICTOR ZOO (custom data structure)
## ============================================================================
## Each member is an online probabilistic forecaster of the next bit.
##  KTk    : Krichevsky-Trofimov estimator with memory k (a calibrated Markov
##           learner; KT0 is a plain frequency counter).
##  EMA    : recency heuristic (exponentially weighted frequency, lambda = 0.9),
##           uncalibrated: p = 0.15 + 0.7 * EMA.
##  ALT    : gambler's-fallacy heuristic, expects a switch with fixed prob 0.65.
##  STREAK : hot-hand heuristic, expects a repeat with fixed prob 0.60.
##  MATCH  : longest-match predictor (the rule behind the Ehrenfeucht-Mycielski
##           sequence), with a learned reliability, so it can also bet AGAINST
##           the match when matches keep failing.
##  PERIOD : periodicity detector (periods 1-8) with learned reliability.
## "complexity" is a rough parameter count used only by the complexity prior.
MEMBER_CATALOG <- local({
  kt <- c(0:6, 8)
  data.frame(
    name = c(paste0("KT", kt), "EMA", "ALT", "STREAK", "MATCH", "PERIOD"),
    type = c(rep("KT", length(kt)), "EMA", "ALT", "STREAK", "MATCH", "PERIOD"),
    order = c(kt, NA, 1, 1, NA, NA),
    calibrated = c(rep(TRUE, length(kt)), FALSE, FALSE, FALSE, TRUE, TRUE),
    complexity = c(2^kt, 2, 1, 1, 12, 8),
    description = c(paste0("Krichevsky-Trofimov Markov learner, memory ", kt),
                    "recency heuristic (EMA, uncalibrated)",
                    "gambler's-fallacy heuristic (fixed 0.65 switch belief)",
                    "hot-hand heuristic (fixed 0.60 repeat belief)",
                    "longest-match (Ehrenfeucht-Mycielski style) with learned reliability",
                    "periodicity detector (periods 1-8) with learned reliability"),
    stringsAsFactors = FALSE)
})

make_zoo <- function(member_names, prior = c("uniform", "complexity")) {
  prior <- match.arg(prior)
  bad <- setdiff(member_names, MEMBER_CATALOG$name)
  if (length(bad)) stop("Unknown zoo member(s): ", paste(bad, collapse = ", "))
  if (anyDuplicated(member_names)) stop("Zoo members must be unique.")
  spec <- MEMBER_CATALOG[match(member_names, MEMBER_CATALOG$name), , drop = FALSE]
  lp <- if (prior == "uniform") rep(0, nrow(spec)) else -log1p(spec$complexity)
  lp <- lp - log(sum(exp(lp)))
  structure(list(spec = spec, names = member_names, M = nrow(spec),
                 prior_logw = lp, prior = prior), class = "zoo")
}

member_colors <- function(member_names) {
  pal <- c(KT0 = "#1B9E77", KT1 = "#66A61E", KT2 = "#E6AB02", KT3 = "#A6761D",
           KT4 = "#7570B3", KT5 = "#E7298A", KT6 = "#D95F02", KT8 = "#666666",
           EMA = "#80B1D3", ALT = "#E41A1C", STREAK = "#FB8072",
           MATCH = "#377EB8", PERIOD = "#984EA3")
  unname(pal[member_names])
}


## ============================================================================
## S4. THE NEMESIS ENGINE
## ============================================================================
## run_engine() is the single sequential loop that (a) updates every zoo
## member, (b) aggregates the target forecast, and (c) either GENERATES the next
## bit against the target or READS a given sequence (evaluation mode).
##
## target    : list(type = "bayes" | "average" | "single" | "none", idx = members)
## generator : list(kind = "beta", value = beta)       tempering (beta may be Inf)
##             list(kind = "dilution", value = delta)  q = 1/2 -/+ delta against target
## u         : uniform random stream; x_t = 1{u_t < q_t}. Passing the SAME u to
##             different generators couples them (common random numbers), which
##             makes differences between conditions very precise.
## The loop keeps all member state in plain local vectors (no closures or
## environments) so that R updates them in place and the per-bit loop stays fast.
run_engine <- function(zoo, n = NULL, target = list(type = "none", idx = integer(0)),
                       generator = list(kind = "beta", value = 0), u = NULL,
                       x_given = NULL, prefix_len = PREFIX_LEN,
                       tie_rule = c("random", "zero"), record_full = FALSE) {
  tie_rule <- match.arg(tie_rule)
  spec <- zoo$spec; M <- zoo$M
  evaluate_only <- !is.null(x_given)
  if (evaluate_only) {
    x_given <- as.integer(x_given)
    if (anyNA(x_given) || any(x_given != 0L & x_given != 1L)) stop("x_given must be a 0/1 vector")
    N <- length(x_given)
  } else {
    if (is.null(n) || n < 1) stop("n must be a positive integer")
    N <- as.integer(prefix_len + n)
    if (is.null(u)) u <- runif(N)
    if (length(u) < N) stop("random stream u is shorter than prefix_len + n")
  }
  if (prefix_len < 0 || prefix_len >= N) stop("prefix_len must be in [0, sequence length)")
  n <- N - prefix_len
  ttype <- if (is.null(target$type)) "none" else target$type
  if (!ttype %in% c("bayes", "average", "single", "none")) stop("unknown target type: ", ttype)
  tidx <- if (is.null(target$idx)) integer(0) else as.integer(target$idx)
  if (ttype != "none" && (length(tidx) == 0L || any(tidx < 1L | tidx > M))) stop("invalid target indices")
  if (ttype == "single" && length(tidx) != 1L) stop("a 'single' target needs exactly one index")
  gkind <- generator$kind; gval <- generator$value
  if (!gkind %in% c("beta", "dilution")) stop("generator$kind must be 'beta' or 'dilution'")
  if (gkind == "beta" && (is.na(gval) || gval < 0)) stop("beta must be >= 0 (Inf allowed)")
  if (gkind == "dilution" && (is.na(gval) || gval < 0 || gval > 0.5)) stop("dilution tilt must be in [0, 0.5]")
  hard <- gkind == "beta" && is.infinite(gval)

  ## --- member state -------------------------------------------------------
  kt_pos <- which(spec$type == "KT"); n_kt <- length(kt_pos)
  kt_ord <- as.integer(spec$order[kt_pos])
  kt_mask <- as.integer(2^kt_ord - 1)
  kt_off <- if (n_kt) as.integer(c(0, cumsum(2^kt_ord))[seq_len(n_kt)]) else integer(0)
  kt_n0 <- kt_n1 <- numeric(if (n_kt) sum(2^kt_ord) else 0)
  kidx <- integer(0); kval <- logical(0)
  pos_EMA <- match("EMA", spec$type);    has_EMA <- !is.na(pos_EMA); ema <- 0.5
  pos_ALT <- match("ALT", spec$type);    has_ALT <- !is.na(pos_ALT)
  pos_STR <- match("STREAK", spec$type); has_STR <- !is.na(pos_STR)
  pos_MAT <- match("MATCH", spec$type);  has_MAT <- !is.na(pos_MAT)
  pos_PER <- match("PERIOD", spec$type); has_PER <- !is.na(pos_PER)
  Lmax <- 12L                                          # longest suffix MATCH looks for
  m_mask <- as.integer(2^(1:Lmax) - 1)
  m_off <- as.integer(c(0, cumsum(2^(1:Lmax)))[1:Lmax])
  last_end <- if (has_MAT) integer(sum(2^(1:Lmax))) else integer(0)  # last end position of each suffix
  m_hits <- 0; m_tries <- 0; mbit <- -1L
  per_P <- 1:8; per_agree <- numeric(8); per_tries <- numeric(8); per_av <- logical(8)

  x <- integer(N); ctx <- 0L; lastbit <- -1L        # ctx holds the last 16 bits (LSB = newest)
  lw <- numeric(M); lw_prefix <- numeric(M); p <- numeric(M)
  prior_lw <- zoo$prior_logw
  rec_pT <- rec_q <- rec_expW <- rec_kl <- rec_realW <- rec_tax <- rec_contra <- numeric(n)
  if (record_full) { P_full <- matrix(NA_real_, N, M); LW_full <- matrix(NA_real_, N, M) }
  ties <- 0L; q1 <- NA_real_

  for (t in seq_len(N)) {
    h <- t - 1L                                       # bits observed so far
    ## (1) every member forecasts P(x_t = 1)
    if (n_kt) {
      kidx <- kt_off + bitwAnd(ctx, kt_mask) + 1L
      kval <- h >= kt_ord
      c1 <- kt_n1[kidx]; c0 <- kt_n0[kidx]
      pk <- (c1 + 0.5) / (c0 + c1 + 1)
      pk[!kval] <- 0.5
      p[kt_pos] <- pk
    }
    if (has_EMA) p[pos_EMA] <- 0.15 + 0.7 * ema
    if (has_ALT) p[pos_ALT] <- if (lastbit < 0L) 0.5 else if (lastbit == 1L) 0.35 else 0.65
    if (has_STR) p[pos_STR] <- if (lastbit < 0L) 0.5 else if (lastbit == 1L) 0.60 else 0.40
    if (has_MAT) {
      mbit <- -1L
      Lm <- if (h < Lmax) h else Lmax
      if (Lm >= 1L) {
        midx <- m_off[1:Lm] + bitwAnd(ctx, m_mask[1:Lm]) + 1L
        ends <- last_end[midx]
        f <- which(ends > 0L)
        if (length(f)) mbit <- x[ends[f[length(f)]] + 1L]   # bit that followed the longest earlier match
        last_end[midx] <- h
      }
      if (mbit >= 0L) {
        r <- (m_hits + 0.5) / (m_tries + 1)
        p[pos_MAT] <- if (mbit == 1L) r else 1 - r
      } else p[pos_MAT] <- 0.5
    }
    if (has_PER) {
      per_av <- per_P <= h
      if (any(per_av)) {
        rr <- (per_agree + 0.5) / (per_tries + 1)
        dv <- abs(rr - 0.5); dv[!per_av] <- -1
        ps <- which.max(dv)
        p[pos_PER] <- if (x[t - per_P[ps]] == 1L) rr[ps] else 1 - rr[ps]
      } else p[pos_PER] <- 0.5
    }
    p <- pmin(pmax(p, 1e-6), 1 - 1e-6)

    ## (2) aggregate the target forecast
    if (ttype == "bayes") {
      a <- lw[tidx] + prior_lw[tidx]; w <- exp(a - max(a))
      pT <- sum(w * p[tidx]) / sum(w)
    } else if (ttype == "average") {
      pT <- mean(p[tidx])
    } else if (ttype == "single") {
      pT <- p[tidx]
    } else pT <- 0.5

    ## (3) generate (or read) the next bit
    if (evaluate_only) {
      xt <- x_given[t]
    } else {
      if (t <= prefix_len) {
        q1 <- 0.5
      } else {
        d <- pT - 0.5
        if (abs(d) < 1e-12) {
          ties <- ties + 1L
          q1 <- if (hard && tie_rule == "zero") 0 else 0.5
        } else if (gkind == "beta") {
          q1 <- if (hard) (if (d > 0) 0 else 1) else plogis(-gval * qlogis(pT))
        } else {
          q1 <- 0.5 - gval * sign(d)
        }
      }
      xt <- if (u[t] < q1) 1L else 0L
    }

    ## (4) Kelly wealth of every member, and target bookkeeping
    lw <- lw + log(2 * (if (xt == 1L) p else 1 - p))
    if (t == prefix_len) lw_prefix <- lw
    if (t > prefix_len) {
      k <- t - prefix_len
      rec_pT[k] <- pT
      rec_realW[k] <- log2(2 * (if (xt == 1L) pT else 1 - pT))
      if (!evaluate_only) {
        rec_q[k] <- q1
        rec_tax[k] <- -0.5 * log2(4 * pT * (1 - pT))
        rec_contra[k] <- (0.5 - q1) * qlogis(pT) / log(2)
        rec_expW[k] <- q1 * log2(2 * pT) + (1 - q1) * log2(2 * (1 - pT))
        rec_kl[k] <- (if (q1 > 0) q1 * log(2 * q1) else 0) +
                     (if (q1 < 1) (1 - q1) * log(2 * (1 - q1)) else 0)
      }
    }
    if (record_full) { P_full[t, ] <- p; LW_full[t, ] <- lw }

    ## (5) members learn from x_t
    if (n_kt && any(kval)) {
      vi <- kidx[kval]
      if (xt == 1L) kt_n1[vi] <- kt_n1[vi] + 1 else kt_n0[vi] <- kt_n0[vi] + 1
    }
    if (has_EMA) ema <- 0.9 * ema + 0.1 * xt
    if (has_MAT && mbit >= 0L) {
      m_tries <- 0.99 * m_tries + 1
      m_hits <- 0.99 * m_hits + (xt == mbit)
    }
    if (has_PER && any(per_av)) {
      ag <- as.numeric(x[pmax(t - per_P, 1L)] == xt)
      per_agree[per_av] <- 0.98 * per_agree[per_av] + ag[per_av]
      per_tries[per_av] <- 0.98 * per_tries[per_av] + 1
    }
    x[t] <- xt; lastbit <- xt
    ctx <- bitwAnd(ctx * 2L + xt, 65535L)
  }
  if (evaluate_only) rec_q[] <- rec_expW[] <- rec_kl[] <- rec_tax[] <- rec_contra[] <- NA_real_
  post <- (prefix_len + 1L):N
  lw_bits <- (lw - lw_prefix) / log(2)
  out <- list(x = x[post], x_all = x, n = n, prefix_len = prefix_len, members = zoo$names,
              logwealth_bits = setNames(lw_bits, zoo$names),
              exploit_rate = setNames(lw_bits / n, zoo$names),
              pT = rec_pT, q = rec_q, expW = rec_expW, kl = rec_kl, realW = rec_realW,
              tax = rec_tax, contra = rec_contra, ties = ties,
              final_logw = setNames(lw, zoo$names))
  if (record_full) { out$P_full <- P_full; out$LW_full <- LW_full }
  out
}


## ============================================================================
## S5. MEASUREMENT: THE INDEPENDENT OBSERVER PANEL ("scar battery")
## ============================================================================
## None of these observers is used to BUILD any nemesis; they are outsiders.
## Each returns a raw statistic that is standardized against an EMPIRICAL
## fair-coin null of the same length (no asymptotic formula is trusted), so the
## sign of every z-score has a fixed meaning:
##   balK      overlapping K-gram chi-square       z<0 too even      z>0 over-structured
##   fluL      mean square of length-L window sums z<0 hyperuniform (sums too stable)
##   acfG      autocorrelation at lag G            z<0 over-alternation
##   run_mean  mean run length                     z<0 runs too short
##   run_max   longest run                         z<0 no long streaks
##   gzip      compressed size of the bit text     z<0 compressible
##   extKT5/8  Kelly gain of OUTSIDE Markov learners (memory 5 and 8)
##                                                 z>0 exploitable by an outsider
SCAR_KMAX <- 10L
SCAR_LAGS <- 1:12

scar_window_set <- function(n) { L <- 2^(1:8); L[L <= n / 8] }

scar_names <- function(n) {
  c(paste0("bal", seq_len(SCAR_KMAX)), paste0("flu", scar_window_set(n)),
    paste0("acf", SCAR_LAGS), "run_mean", "run_max", "gzip", "extKT5", "extKT8")
}

scar_family <- function(nm) {
  ifelse(grepl("^bal", nm), "k-gram balance",
  ifelse(grepl("^flu", nm), "window fluctuation",
  ifelse(grepl("^acf", nm), "autocorrelation",
  ifelse(grepl("^run", nm), "runs",
  ifelse(nm == "gzip", "compression", "outside learners")))))
}

## Offline (vectorized) Kelly gain, in bits per bit, of a KT Markov learner of memory k
kt_offline_rate <- function(x, k) {
  n <- length(x)
  if (n <= k + 1L) return(0)
  tt <- (k + 1L):n
  y <- x[tt]
  ctx <- integer(length(tt))
  if (k > 0L) for (j in 1:k) ctx <- ctx * 2L + x[tt - j]
  n1b <- ave(y, ctx, FUN = function(v) cumsum(v) - v)
  nb  <- ave(y, ctx, FUN = function(v) seq_along(v) - 1L)
  p1 <- (n1b + 0.5) / (nb + 1)
  sum(log2(2 * ifelse(y == 1L, p1, 1 - p1))) / n
}

scar_stats <- function(x) {
  x <- as.integer(x); n <- length(x)
  if (n < 64L) stop("scar_stats needs sequences of at least 64 bits")
  Ls <- scar_window_set(n)
  out <- numeric(SCAR_KMAX + length(Ls) + length(SCAR_LAGS) + 5L)
  i <- 0L
  for (k in seq_len(SCAR_KMAX)) {                       # (A) k-gram balance
    m <- n - k + 1L
    code <- x[1:m]
    if (k > 1L) for (j in 2:k) code <- code * 2L + x[j:(j + m - 1L)]
    cnt <- tabulate(code + 1L, nbins = 2L^k)
    E <- m / 2^k
    i <- i + 1L; out[i] <- sum((cnt - E)^2) / E
  }
  cs <- c(0, cumsum(x - 0.5))                           # (B) window-sum fluctuations
  for (L in Ls) {
    s <- cs[(L + 1L):(n + 1L)] - cs[1:(n - L + 1L)]
    i <- i + 1L; out[i] <- log(max(mean(s^2), 1e-4) / (L / 4))
  }
  xc <- x - 0.5                                         # (C) memory spectrum
  for (g in SCAR_LAGS) { i <- i + 1L; out[i] <- 4 * mean(xc[1:(n - g)] * xc[(1 + g):n]) }
  r <- rle(x)$lengths                                   # (D) runs
  i <- i + 1L; out[i] <- mean(r)
  i <- i + 1L; out[i] <- max(r)
  i <- i + 1L                                           # (E) universal compressor
  out[i] <- length(memCompress(charToRaw(paste(x, collapse = "")), type = "gzip"))
  i <- i + 1L; out[i] <- kt_offline_rate(x, 5L)         # (F) outside learners
  i <- i + 1L; out[i] <- kt_offline_rate(x, 8L)
  names(out) <- scar_names(n)
  out
}

## Hyperuniformity exponent: slope of log E[(window sum - L/2)^2] against log L.
## A fair coin gives ~1; bounded partial sums give ~0.
fluct_exponent <- function(x) {
  n <- length(x); Ls <- scar_window_set(n); cs <- c(0, cumsum(x - 0.5))
  v <- vapply(Ls, function(L) { s <- cs[(L + 1L):(n + 1L)] - cs[1:(n - L + 1L)]; mean(s^2) }, 0)
  unname(coef(lm(log(pmax(v, 1e-6)) ~ log(Ls)))[2])
}
alternation_rate <- function(x) mean(x[-1] != x[-length(x)])

## Empirical null: three INDEPENDENT fair-coin samples are used for
## (0) standardization, (1) calibrating the family-wise detection threshold on
## max|z| across the whole panel, and (2) checking the false-positive rate.
calibrate_null <- function(n, sizes, seed) {
  set.seed(seed)
  sim <- function(N) do.call(rbind, lapply(seq_len(N), function(i) scar_stats(rbinom(n, 1L, 0.5))))
  S0 <- sim(sizes[1])
  mu <- colMeans(S0); sdv <- apply(S0, 2, sd)
  degenerate <- names(sdv)[!is.finite(sdv) | sdv < 1e-9]
  sdv[!is.finite(sdv) | sdv < 1e-9] <- 1e-9
  std <- function(S) sweep(sweep(S, 2, mu, "-"), 2, sdv, "/")
  Z1 <- std(sim(sizes[2]))
  tau <- unname(quantile(apply(abs(Z1), 1, max), 0.95))
  Z2 <- std(sim(sizes[3]))
  fp <- sum(apply(abs(Z2), 1, max) > tau)
  list(n = n, mu = mu, sd = sdv, tau = tau, Z0 = std(S0), names = colnames(S0),
       fpr = fp / sizes[3], fpr_ci = wilson(fp, sizes[3]), n_check = sizes[3],
       degenerate = degenerate, sizes = sizes)
}

zscores <- function(xs, nul) {
  if (!is.list(xs)) xs <- list(xs)
  S <- do.call(rbind, lapply(xs, function(x) {
    if (length(x) != nul$n) stop("sequence length ", length(x), " does not match the null (n = ", nul$n, ")")
    scar_stats(x)
  }))
  sweep(sweep(S, 2, nul$mu, "-"), 2, nul$sd, "/")
}
panel_detects <- function(Z, nul) apply(abs(Z), 1, max) > nul$tau


## ============================================================================
## S6. CONTROLS: surrogates that keep some structure of a nemesis and destroy the rest
## ============================================================================
surrogate_shuffle <- function(x) x[sample.int(length(x))]          # keeps only the count of 1s

surrogate_block <- function(x, B = 16L) {                           # keeps structure inside 16-bit blocks
  n <- length(x); nb <- n %/% B
  if (nb < 2L) return(x)
  m <- matrix(x[seq_len(nb * B)], nrow = B)
  c(as.vector(m[, sample.int(nb)]), x[-seq_len(nb * B)])
}

surrogate_markov <- function(x, k = 3L) {                           # keeps statistics up to (k+1)-grams
  n <- length(x); tt <- (k + 1L):n
  ctx <- integer(length(tt)); for (j in 1:k) ctx <- ctx * 2L + x[tt - j]
  n1 <- tabulate(ctx[x[tt] == 1L] + 1L, 2L^k); nt <- tabulate(ctx + 1L, 2L^k)
  p1 <- (n1 + 0.5) / (nt + 1)
  y <- integer(n); y[1:k] <- x[1:k]; u <- runif(n)
  cc <- 0L; for (j in 1:k) cc <- cc * 2L + y[k + 1L - j]
  for (t in (k + 1L):n) {
    y[t] <- if (u[t] < p1[cc + 1L]) 1L else 0L
    cc <- (cc %/% 2L) + y[t] * 2L^(k - 1L)
  }
  y
}


## ============================================================================
## ANALYSIS HELPERS
## ============================================================================
## Hodge decomposition of a "blind-spot flow" on the complete graph of
## predictors. Xarr[j, i, r] = Kelly gain (bits/bit) of seeker j on the nemesis
## of i, replicate r. Flow Y[i, j] = X[i on N_j] - X[j on N_i] > 0 means
## "i reads j's hiding strategy better than j reads i's". On a complete graph
## Y = grad(s) + curl, with potential s_i = mean_j Y[i, j] (HodgeRank).
hodge_analysis <- function(Xarr, member_names, n_null, seed) {
  M <- dim(Xarr)[1]; R <- dim(Xarr)[3]
  Yr <- array(NA_real_, c(M, M, R))
  for (r in seq_len(R)) { Xr <- Xarr[, , r]; Yr[, , r] <- Xr - t(Xr) }
  Ybar <- apply(Yr, c(1, 2), mean)
  SE <- apply(Yr, c(1, 2), sd) / sqrt(R)
  SE[!is.finite(SE)] <- 0; SE <- pmax(SE, 1e-6)
  s <- rowMeans(Ybar)
  G <- outer(s, s, "-"); Rc <- Ybar - G
  ut <- upper.tri(Ybar)
  tot <- sum(Ybar[ut]^2)
  C_obs <- if (tot > 0) sum(Rc[ut]^2) / tot else NA_real_
  set.seed(seed)
  C_null <- replicate(n_null, {
    E <- matrix(0, M, M); E[ut] <- rnorm(sum(ut), 0, SE[ut]); E <- E - t(E)
    Y0 <- G + E; s0 <- rowMeans(Y0); R0 <- Y0 - outer(s0, s0, "-")
    sum(R0[ut]^2) / sum(Y0[ut]^2)
  })
  p_val <- if (is.na(C_obs)) NA_real_ else (1 + sum(C_null >= C_obs)) / (n_null + 1)
  tri <- list()
  if (M >= 3) for (a in 1:(M - 2)) for (b in (a + 1):(M - 1)) for (c in (b + 1):M) {
    circ_r <- Yr[a, b, ] + Yr[b, c, ] + Yr[c, a, ]
    circ <- mean(circ_r); se <- max(sd(circ_r) / sqrt(R), 1e-6)
    fwd <- Ybar[a, b] > 0 && Ybar[b, c] > 0 && Ybar[c, a] > 0
    bwd <- Ybar[a, b] < 0 && Ybar[b, c] < 0 && Ybar[c, a] < 0
    nm <- member_names
    label <- if (fwd) paste(nm[a], nm[b], nm[c], nm[a], sep = " > ") else
             if (bwd) paste(nm[a], nm[c], nm[b], nm[a], sep = " > ") else
             paste0("{", nm[a], ", ", nm[b], ", ", nm[c], "} (transitive)")
    tri[[length(tri) + 1L]] <- data.frame(triangle = label, members = paste(nm[c(a, b, c)], collapse = "-"),
                                          circulation = abs(circ),
                                          z = abs(circ) / se, ordinal_cycle = fwd || bwd,
                                          weakest_edge = min(abs(c(Ybar[a, b], Ybar[b, c], Ybar[c, a]))),
                                          stringsAsFactors = FALSE)
  }
  tri <- if (length(tri)) do.call(rbind, tri) else NULL
  if (!is.null(tri)) tri <- tri[order(-tri$z), , drop = FALSE]
  list(names = member_names, Y = Ybar, SE = SE, potential = setNames(s, member_names),
       grad = G, curl = Rc, C_obs = C_obs, C_null = C_null, p = p_val, triangles = tri,
       self_loss = setNames(rowMeans(apply(Xarr, 3, diag)), member_names))
}

## Interpolate a quantity at the "stealth point" (optimal-detector separation
## d' = target) along a tempering grid; returns NA if the grid does not bracket it.
interp_at_dprime <- function(dp, val, target = DPRIME_STEALTH, log_val = TRUE) {
  ok <- is.finite(dp) & dp > 0 & is.finite(val)
  if (log_val) ok <- ok & val > 0
  if (sum(ok) < 2L || min(dp[ok]) > target || max(dp[ok]) < target) return(NA_real_)
  yy <- if (log_val) log(val[ok]) else val[ok]
  v <- approx(log(dp[ok]), yy, xout = log(target), ties = mean)$y
  if (log_val) exp(v) else v
}

## Stealth capacity of one architecture at every horizon n, from a tempering
## batch (arrays [rep, beta, horizon]); `idx` resamples replicates (bootstrap).
stealth_capacity <- function(batch, idx = seq_len(batch$reps), dprime = DPRIME_STEALTH) {
  i0 <- which(batch$betas == 0)
  fin <- which(batch$betas > 0 & is.finite(batch$betas))
  nh <- length(batch$cut_n)
  res <- data.frame(n = batch$cut_n, Gamma = NA_real_, Contra = NA_real_, Humility = NA_real_,
                    S = NA_real_, theory = NA_real_)
  for (k in seq_len(nh)) {
    EW0 <- batch$EW[idx, i0, k]; TAX0 <- batch$TAX[idx, i0, k]
    Gam <- colMeans(EW0 - batch$EW[idx, fin, k, drop = FALSE])
    Con <- colMeans(batch$CON[idx, fin, k, drop = FALSE])
    Hum <- colMeans(TAX0 - batch$TAX[idx, fin, k, drop = FALSE])
    dp  <- sqrt(2 * colMeans(batch$KL[idx, fin, k, drop = FALSE]))
    Sm  <- colMeans(batch$S[idx, fin, k, drop = FALSE])
    res$Gamma[k]    <- interp_at_dprime(dp, Gam, dprime)
    res$Contra[k]   <- interp_at_dprime(dp, Con, dprime)
    res$Humility[k] <- interp_at_dprime(dp, Hum, dprime, log_val = FALSE)
    res$S[k]        <- interp_at_dprime(dp, Sm, dprime)
    res$theory[k]   <- (dprime / 2) * sqrt(res$S[k]) / log(2)
  }
  res
}

loglog_slope <- function(n, y) {
  ok <- is.finite(y) & y > 0
  if (sum(ok) < 3L) return(NA_real_)
  unname(coef(lm(log(y[ok]) ~ log(n[ok])))[2])
}

## ============================================================================
## S7. EXPERIMENTS
## ============================================================================

## ---- batch runners ---------------------------------------------------------
## Tempering batch: for every replicate r one random stream u_r is drawn and
## re-used for EVERY beta (common random numbers). Because the process is
## causal, one run of length n_max also yields exact results at every shorter
## horizon in cut_n.
run_temper_batch <- function(zoo, target, label, reps, n_max, cut_n, n_keep = NULL,
                             betas = BETA_GRID, verbose = TRUE) {
  nb <- length(betas); nc <- length(cut_n)
  mk <- function() array(NA_real_, c(reps, nb, nc))
  EW <- mk(); KL <- mk(); S <- mk(); A <- mk(); CON <- mk(); TAX <- mk()
  LWB <- POST <- array(NA_real_, c(reps, nb, zoo$M))
  ties <- maxgain <- matrix(NA_real_, reps, nb)
  X <- if (!is.null(n_keep)) vector("list", reps * nb) else NULL
  t0 <- proc.time()[["elapsed"]]
  for (r in seq_len(reps)) {
    set.seed(seed_for("stream", label, r))
    u <- runif(PREFIX_LEN + n_max)
    for (b in seq_len(nb)) {
      o <- run_engine(zoo, n_max, target, list(kind = "beta", value = betas[b]), u = u)
      ell <- qlogis(o$pT)
      EW[r, b, ]  <- cumsum(o$expW)[cut_n];   KL[r, b, ]  <- cumsum(o$kl)[cut_n]
      S[r, b, ]   <- cumsum(ell^2)[cut_n];    A[r, b, ]   <- cumsum(abs(ell))[cut_n]
      CON[r, b, ] <- cumsum(o$contra)[cut_n]; TAX[r, b, ] <- cumsum(o$tax)[cut_n]
      LWB[r, b, ] <- o$logwealth_bits
      a <- o$final_logw + zoo$prior_logw; w <- exp(a - max(a)); POST[r, b, ] <- w / sum(w)
      ties[r, b] <- o$ties / n_max
      maxgain[r, b] <- max(o$realW)
      if (!is.null(n_keep)) X[[(r - 1L) * nb + b]] <- o$x_all[seq_len(PREFIX_LEN + n_keep)]
    }
    if (verbose) cat(sprintf("\r    [%s] replicate %d/%d done (%.0f s)   ", label, r, reps, elapsed_since(t0)))
  }
  if (verbose) cat("\n")
  list(label = label, zoo = zoo, target = target, betas = betas, cut_n = cut_n, reps = reps,
       n_max = n_max, EW = EW, KL = KL, S = S, A = A, CON = CON, TAX = TAX, LWB = LWB,
       POST = POST, ties = ties, maxgain = maxgain, X = X, n_keep = n_keep)
}

## Sequences kept by a batch (first n_keep bits after the warm-up prefix, or with it)
batch_x <- function(batch, b, with_prefix = FALSE) {
  xs <- batch$X[(seq_len(batch$reps) - 1L) * length(batch$betas) + b]
  if (with_prefix) xs else lapply(xs, function(v) v[-seq_len(PREFIX_LEN)])
}

## Dilution batch: hard nemesis diluted with coin flips (fixed tilt delta),
## driven by the SAME streams as the tempering batch `stream_label` (paired design).
run_dilution_batch <- function(zoo, target, stream_label, reps, n, stream_len,
                               deltas = DILUTION_GRID) {
  nd <- length(deltas)
  mk <- function() matrix(NA_real_, reps, nd)
  EW <- mk(); KL <- mk(); S <- mk(); A <- mk(); CON <- mk(); TAX <- mk()
  X <- vector("list", reps * nd)
  for (r in seq_len(reps)) {
    set.seed(seed_for("stream", stream_label, r))
    u <- runif(PREFIX_LEN + stream_len)[seq_len(PREFIX_LEN + n)]
    for (d in seq_len(nd)) {
      o <- run_engine(zoo, n, target, list(kind = "dilution", value = deltas[d]), u = u)
      ell <- qlogis(o$pT)
      EW[r, d] <- sum(o$expW); KL[r, d] <- sum(o$kl); S[r, d] <- sum(ell^2)
      A[r, d] <- sum(abs(ell)); CON[r, d] <- sum(o$contra); TAX[r, d] <- sum(o$tax)
      X[[(r - 1L) * nd + d]] <- o$x
    }
  }
  list(deltas = deltas, reps = reps, n = n, EW = EW, KL = KL, S = S, A = A,
       CON = CON, TAX = TAX, X = X)
}


## ---- E0. Sanity checks of the machinery -------------------------------------
experiment_E0_checks <- function(core, sz) {
  i0 <- which(core$betas == 0); iI <- which(is.infinite(core$betas))
  ## (a) Martingale sanity: on fair-coin data no member may gain systematically.
  lw_fair <- matrix(core$LWB[, i0, ], nrow = core$reps)
  rate <- setNames(colMeans(lw_fair) / core$n_max, core$zoo$names)
  rate_se <- setNames(apply(lw_fair, 2, sd) / sqrt(core$reps) / core$n_max, core$zoo$names)
  martingale_ok <- all(rate - 3 * rate_se <= 0)
  ## (b) Invariant: against the hard nemesis the crowd's wealth never increases.
  max_step <- max(core$maxgain[, iI])
  ## (c) Determinism: same stream -> identical sequence.
  set.seed(seed_for("determinism")); u <- runif(PREFIX_LEN + 256L)
  o1 <- run_engine(core$zoo, 256L, core$target, list(kind = "beta", value = Inf), u = u)
  o2 <- run_engine(core$zoo, 256L, core$target, list(kind = "beta", value = Inf), u = u)
  ## (d) Optimal-detector check: is d' = sqrt(2 KL) an accurate description of
  ##     the exact likelihood-ratio test? (single gambler's-fallacy target)
  zooA <- make_zoo("ALT"); tgt <- list(type = "single", idx = 1L)
  n_chk <- min(1024L, sz$n_main)
  beta_chk <- 2 * 1.5 / (qlogis(0.65) * sqrt(n_chk))   # predicted d' of about 1.5
  llr <- function(o) {
    q <- plogis(-beta_chk * qlogis(o$pT))
    sum(ifelse(o$x == 1L, log(2 * q), log(2 * (1 - q))))
  }
  L1 <- L0 <- kl1 <- numeric(sz$n_llr_check)
  for (i in seq_len(sz$n_llr_check)) {
    set.seed(seed_for("E0-llr", i))
    o1b <- run_engine(zooA, n_chk, tgt, list(kind = "beta", value = beta_chk), u = runif(PREFIX_LEN + n_chk))
    o0b <- run_engine(zooA, n_chk, tgt, list(kind = "beta", value = 0), u = runif(PREFIX_LEN + n_chk))
    L1[i] <- llr(o1b); L0[i] <- llr(o0b); kl1[i] <- sum(o1b$kl)
  }
  d_pred <- sqrt(2 * mean(kl1))
  d_emp <- (mean(L1) - mean(L0)) / sqrt((var(L1) + var(L0)) / 2)
  thr <- mean(L0) + qnorm(0.95) * sd(L0)              # 5% threshold from the null sample
  list(fair_rate = rate, fair_rate_se = rate_se, martingale_ok = martingale_ok,
       max_step_gain = max_step, invariant_ok = max_step <= 1e-9,
       deterministic = identical(o1$x, o2$x),
       dprime_pred = d_pred, dprime_emp = d_emp,
       power_pred = pnorm(d_pred - qnorm(0.95)), power_emp = mean(L1 > thr),
       n_llr = sz$n_llr_check, n_chk = n_chk)
}


## ---- E1. Anatomy of a nemesis ------------------------------------------------
find_period <- function(x, maxP = 512L) {
  n <- length(x); h <- n %/% 2L
  for (P in seq_len(min(maxP, h - 1L))) if (all(x[(h + 1L):n] == x[(h + 1L - P):(n - P)])) return(P)
  NA_integer_
}
is_de_bruijn <- function(block, k) {
  P <- length(block)
  if (k < 1L || P != 2L^k) return(FALSE)
  ext <- c(block, block)[seq_len(P + k - 1L)]
  codes <- vapply(seq_len(P), function(i) sum(ext[i:(i + k - 1L)] * 2^((k - 1L):0)), 0)
  length(unique(codes)) == P
}

scar_census <- function(Z) {
  mz <- colMeans(Z)
  cons <- vapply(seq_len(ncol(Z)), function(j) mean(sign(Z[, j]) == sign(mz[j]) & abs(Z[, j]) > Z_SIG), 0)
  data.frame(stat = colnames(Z), family = scar_family(colnames(Z)), mean_z = mz,
             sd_z = apply(Z, 2, sd), seed_consistency = cons,
             significant = abs(mz) > Z_SIG, stringsAsFactors = FALSE)
}

## "Two-faced" scar: significantly TOO EVEN in window-sum fluctuations and,
## at the same time, significantly OVER-STRUCTURED in k-gram counts or for an
## outside learner.
two_faced <- function(mz) {
  flu <- mz[grepl("^flu", names(mz))]
  str <- mz[grepl("^bal|^ext", names(mz))]
  any(flu < -Z_SIG) && any(str > Z_SIG)
}

experiment_E1_anatomy <- function(core, nul, sz) {
  i0 <- which(core$betas == 0); iI <- which(is.infinite(core$betas))
  nem <- batch_x(core, iI); fair <- batch_x(core, i0)
  set.seed(seed_for("E1-controls"))
  seqs <- list(
    "fair coin"           = fair,
    "hard nemesis"        = nem,
    "shuffled nemesis"    = lapply(nem, surrogate_shuffle),
    "block-shuffled (16)" = lapply(nem, surrogate_block, B = 16L),
    "Markov-3 surrogate"  = lapply(nem, surrogate_markov, k = 3L))
  Z <- lapply(seqs, zscores, nul = nul)
  power <- vapply(Z, function(z) mean(panel_detects(z, nul)), 0)
  desc <- do.call(rbind, lapply(names(seqs), function(nm) {
    xs <- seqs[[nm]]; al <- vapply(xs, fluct_exponent, 0)
    data.frame(condition = nm,
               share_of_ones = mean(vapply(xs, mean, 0)),
               alternation = mean(vapply(xs, alternation_rate, 0)),
               mean_run = mean(vapply(xs, function(x) mean(rle(x)$lengths), 0)),
               alpha = mean(al), alpha_sd = sd(al),
               panel_power = power[[nm]], stringsAsFactors = FALSE)
  }))
  census <- scar_census(Z[["hard nemesis"]])
  bal <- census[census$family == "k-gram balance", ]
  kk <- as.integer(sub("bal", "", bal$stat))
  mz <- setNames(census$mean_z, census$stat)
  mirror_acc <- 1 - 0.5 * mean(core$ties[, iI])
  zoo_rate_nem <- setNames(colMeans(matrix(core$LWB[, iI, ], nrow = core$reps)) / core$n_max, core$zoo$names)
  zoo_rate_fair <- setNames(colMeans(matrix(core$LWB[, i0, ], nrow = core$reps)) / core$n_max, core$zoo$names)
  post_nem <- matrix(core$POST[, iI, ], nrow = core$reps, dimnames = list(NULL, core$zoo$names))
  post_fair <- matrix(core$POST[, i0, ], nrow = core$reps, dimnames = list(NULL, core$zoo$names))
  periods <- vapply(nem, find_period, 0L)
  ## full trajectories for Figure 1 (replicate 1; same stream as the batch)
  set.seed(seed_for("stream", core$label, 1L)); u <- runif(PREFIX_LEN + core$n_max)
  river_nem <- run_engine(core$zoo, sz$n_main, core$target, list(kind = "beta", value = Inf),
                          u = u, record_full = TRUE)
  river_fair <- run_engine(core$zoo, sz$n_main, core$target, list(kind = "beta", value = 0),
                           u = u, record_full = TRUE)
  list(Z = Z, power = power, desc = desc, census = census,
       neg_k = kk[bal$significant & bal$mean_z < 0], pos_k = kk[bal$significant & bal$mean_z > 0],
       two_faced = two_faced(mz), mz = mz, mirror_acc = mirror_acc,
       zoo_rate_nem = zoo_rate_nem, zoo_rate_fair = zoo_rate_fair,
       post_nem = post_nem, post_fair = post_fair, periods = periods,
       river = list(nem = river_nem, fair = river_fair, zoo = core$zoo))
}


## ---- E2. The blind-spot tournament ------------------------------------------
experiment_E2_tournament <- function(sz, nul) {
  zoo <- make_zoo(MAIN_ZOO); M <- zoo$M; R <- sz$reps_tour; n <- sz$n_main
  Xarr <- array(NA_real_, c(M, M, R), dimnames = list(MAIN_ZOO, MAIN_ZOO, NULL))
  ext <- array(NA_real_, c(2, M, R))
  det <- matrix(NA, M, R); tie_frac <- matrix(NA_real_, M, R)
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(M)) {
    zi <- make_zoo(MAIN_ZOO[i])
    for (r in seq_len(R)) {
      set.seed(seed_for("E2", MAIN_ZOO[i], r)); u <- runif(PREFIX_LEN + n)
      g <- run_engine(zi, n, list(type = "single", idx = 1L), list(kind = "beta", value = Inf), u = u)
      ev <- run_engine(zoo, x_given = g$x_all, prefix_len = PREFIX_LEN)
      Xarr[, i, r] <- ev$exploit_rate
      s <- scar_stats(g$x)
      ext[, i, r] <- s[c("extKT5", "extKT8")]
      det[i, r] <- panel_detects(zscores(g$x, nul), nul)
      tie_frac[i, r] <- g$ties / n
    }
    cat(sprintf("\r    [E2] nemesis of %-6s done (%.0f s)   ", MAIN_ZOO[i], elapsed_since(t0)))
  }
  cat("\n")
  li <- match(LEARNERS, MAIN_ZOO); h <- floor(R / 2)
  half <- if (h >= 2) c(
    hodge_analysis(Xarr[li, li, 1:h, drop = FALSE], LEARNERS, 1000, seed_for("half", 1))$p,
    hodge_analysis(Xarr[li, li, (h + 1):R, drop = FALSE], LEARNERS, 1000, seed_for("half", 2))$p) else NULL
  list(X = Xarr, Xmean = apply(Xarr, c(1, 2), mean), ext = apply(ext, c(1, 2), mean),
       power = rowMeans(det), tie_frac = rowMeans(tie_frac), half = half,
       hodge_all = hodge_analysis(Xarr, MAIN_ZOO, sz$n_hodge_null, seed_for("E2-null-all")),
       hodge_learn = hodge_analysis(Xarr[li, li, , drop = FALSE], LEARNERS, sz$n_hodge_null,
                                    seed_for("E2-null-learn")))
}


## ---- E3. The evasion-detectability frontier ---------------------------------
experiment_E3_frontier <- function(core, dil, nul, sz) {
  k <- match(sz$n_main, core$cut_n); i0 <- which(core$betas == 0); R <- core$reps
  EW0 <- core$EW[, i0, k]; TAX0 <- core$TAX[, i0, k]
  rows <- list(); zmeans <- list()
  add_row <- function(strategy, level, g, con, hum, kl, xs) {
    Z <- zscores(xs, nul); d <- panel_detects(Z, nul)
    ci <- wilson(sum(d), length(d))
    rows[[length(rows) + 1L]] <<- data.frame(
      strategy = strategy, level = level, Gamma = mean(g), Gamma_se = sd(g) / sqrt(R),
      Contra = mean(con), Contra_se = sd(con) / sqrt(R), Humility = mean(hum),
      dprime = sqrt(2 * mean(kl)), power = mean(d), power_lo = ci[1], power_hi = ci[2],
      stringsAsFactors = FALSE)
    zmeans[[length(zmeans) + 1L]] <<- colMeans(Z)
  }
  for (b in seq_along(core$betas)) {
    add_row("tempering", core$betas[b], EW0 - core$EW[, b, k], core$CON[, b, k],
            TAX0 - core$TAX[, b, k], core$KL[, b, k], batch_x(core, b))
  }
  nd <- length(dil$deltas)
  for (d in seq_len(nd)) {
    add_row("dilution", dil$deltas[d], EW0 - dil$EW[, d], dil$CON[, d], TAX0 - dil$TAX[, d],
            dil$KL[, d], dil$X[(seq_len(R) - 1L) * nd + d])
  }
  tab <- do.call(rbind, rows)
  Zm <- do.call(cbind, zmeans); rownames(Zm) <- nul$names
  tem <- which(tab$strategy == "tempering" & tab$level > 0 & is.finite(tab$level))
  ## stealth window: the most contradiction an evader can impose while the
  ## generic panel still flags at most 10% of replicates
  quiet <- tem[tab$power[tem] <= 0.10]
  stealth <- if (length(quiet)) tab[quiet[which.max(tab$Contra[quiet])], ] else NULL
  noticed <- tem[tab$power[tem] >= 0.5]
  first_notice <- if (length(noticed)) tab[noticed[1], ] else NULL
  ## betrayal order: at which temperature each observer first crosses |z| > Z_SIG
  ord_idx <- c(tem, which(tab$strategy == "tempering" & is.infinite(tab$level)))
  betray <- do.call(rbind, lapply(nul$names, function(s) {
    hit <- ord_idx[abs(Zm[s, ord_idx]) > Z_SIG]
    if (!length(hit)) return(data.frame(stat = s, beta = NA_real_, z = NA_real_))
    data.frame(stat = s, beta = tab$level[hit[1]], z = Zm[s, hit[1]])
  }))
  betray <- betray[order(betray$beta, -abs(betray$z), na.last = TRUE), ]
  ## tempering vs dilution at matched optimal-detector separation (paired bootstrap)
  compare_at <- function(idx, target) {
    f <- which(core$betas > 0 & is.finite(core$betas))
    gT <- colMeans(EW0[idx] - core$EW[idx, f, k, drop = FALSE])
    cT <- colMeans(core$CON[idx, f, k, drop = FALSE])
    dT <- sqrt(2 * colMeans(core$KL[idx, f, k, drop = FALSE]))
    gD <- colMeans(EW0[idx] - dil$EW[idx, , drop = FALSE])
    cD <- colMeans(dil$CON[idx, , drop = FALSE])
    dD <- sqrt(2 * colMeans(dil$KL[idx, , drop = FALSE]))
    c(net_T = interp_at_dprime(dT, gT, target, log_val = FALSE),
      net_D = interp_at_dprime(dD, gD, target, log_val = FALSE),
      contra = interp_at_dprime(dT, cT, target) / interp_at_dprime(dD, cD, target))
  }
  A_pred <- mean(sqrt(sz$n_main * core$S[, i0, k]) / core$A[, i0, k])
  cmp <- do.call(rbind, lapply(c(0.5, 1, 2), function(tg) {
    est <- compare_at(seq_len(R), tg)
    set.seed(seed_for("E3-boot", tg))
    bs <- replicate(sz$n_boot, compare_at(sample.int(R, R, replace = TRUE), tg))
    q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
    data.frame(dprime = tg,
               ratio_contra = est[["contra"]], contra_lo = q(bs["contra", ], 0.025), contra_hi = q(bs["contra", ], 0.975),
               net_diff = est[["net_T"]] - est[["net_D"]],
               net_diff_lo = q(bs["net_T", ] - bs["net_D", ], 0.025), net_diff_hi = q(bs["net_T", ] - bs["net_D", ], 0.975),
               A_pred = A_pred, row.names = NULL)
  }))
  list(table = tab, Zmean = Zm, stealth = stealth, first_notice = first_notice,
       betrayal = betray, compare = cmp, A_pred = A_pred,
       S_fair = mean(core$S[, i0, k]), Abs_fair = mean(core$A[, i0, k]), n = sz$n_main)
}


## ---- E4. Scar migration: what changes as the crowd's memory deepens ---------
experiment_E4_migration <- function(nul, sz) {
  Ks <- 0:6; R <- sz$reps_mig; n <- sz$n_main
  Zbal <- array(NA_real_, c(length(Ks), R, SCAR_KMAX))
  alpha <- det <- per <- dbj <- fluz <- matrix(NA_real_, length(Ks), R)
  t0 <- proc.time()[["elapsed"]]
  for (iK in seq_along(Ks)) {
    zoo <- make_zoo(paste0("KT", 0:Ks[iK]))
    for (r in seq_len(R)) {
      set.seed(seed_for("E4", Ks[iK], r)); u <- runif(PREFIX_LEN + n)
      o <- run_engine(zoo, n, list(type = "bayes", idx = seq_len(zoo$M)),
                      list(kind = "beta", value = Inf), u = u)
      z <- zscores(o$x, nul)
      Zbal[iK, r, ] <- z[1, paste0("bal", seq_len(SCAR_KMAX))]
      fluz[iK, r] <- min(z[1, grepl("^flu", colnames(z))])
      alpha[iK, r] <- fluct_exponent(o$x)
      det[iK, r] <- panel_detects(z, nul)
      P <- find_period(o$x); per[iK, r] <- P
      dbj[iK, r] <- if (!is.na(P)) is_de_bruijn(o$x[(n - P + 1L):n], Ks[iK] + 1L) else FALSE
    }
    cat(sprintf("\r    [E4] memory K = %d done (%.0f s)   ", Ks[iK], elapsed_since(t0)))
  }
  cat("\n")
  summarize <- function(idx) {
    zm <- apply(Zbal[, idx, , drop = FALSE], c(1, 3), mean)
    onset <- apply(zm, 1, function(v) { w <- which(v > Z_SIG); if (length(w)) min(w) else NA_integer_ })
    peak <- apply(zm, 1, function(v) if (any(v > Z_SIG)) max(v) else 0)
    list(zm = zm, onset = onset, peak = peak)
  }
  spearman <- function(on) {
    ok <- is.finite(on)
    if (sum(ok) >= 3 && sd(on[ok]) > 0) cor(Ks[ok], on[ok], method = "spearman") else 0
  }
  main <- summarize(seq_len(R))
  set.seed(seed_for("E4-boot"))
  boot_rho <- replicate(sz$n_boot, spearman(summarize(sample.int(R, R, replace = TRUE))$onset))
  list(Ks = Ks, zm = main$zm, onset = main$onset, peak = main$peak, flu_z = rowMeans(fluz),
       alpha = alpha, power = rowMeans(det), period = per, de_bruijn = dbj,
       rho = spearman(main$onset), rho_ci = quantile(boot_rho, c(0.025, 0.975)))
}


## ---- E5. Accountability, humility and the stealth-capacity law --------------
experiment_E5_law <- function(core, sz) {
  archs <- list(
    A2 = list(zoo = make_zoo(MAIN_ZOO), target = list(type = "average", idx = seq_along(MAIN_ZOO)),
              desc = "equal-weight committee of the same 9 members (no track record)"),
    A3 = list(zoo = make_zoo("KT2"), target = list(type = "single", idx = 1L),
              desc = "a single calibrated learner (KT2)"),
    A4 = list(zoo = make_zoo("ALT"), target = list(type = "single", idx = 1L),
              desc = "a single overconfident heuristic (gambler's fallacy, ALT)"))
  batches <- list(A1 = core)
  for (a in names(archs)) {
    batches[[a]] <- run_temper_batch(archs[[a]]$zoo, archs[[a]]$target, a, sz$reps_law,
                                     max(sz$law_n), sz$law_n)
  }
  desc <- c(A1 = "Bayesian crowd of the 9 members (track-record weighted)",
            vapply(archs, `[[`, "", "desc"))
  q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
  ## (1) Hard drain: how much the maximally hostile sequence takes, as n grows
  hard_drain <- function(b, idx = seq_len(b$reps)) {
    i0 <- which(b$betas == 0); iI <- which(is.infinite(b$betas))
    as.vector(colMeans(matrix(b$EW[idx, i0, ] - b$EW[idx, iI, ], nrow = length(idx))))
  }
  drain <- lapply(names(batches), function(a) {
    b <- batches[[a]]; i0 <- which(b$betas == 0); iI <- which(is.infinite(b$betas))
    g <- matrix(b$EW[, i0, ] - b$EW[, iI, ], nrow = b$reps)
    con <- colMeans(matrix(b$CON[, iI, ], nrow = b$reps))
    hum <- colMeans(matrix(b$TAX[, i0, ] - b$TAX[, iI, ], nrow = b$reps))
    ## a growth exponent is only meaningful when the drain is clearly above zero
    growing <- all(colMeans(g) > 1)
    set.seed(seed_for("E5-drain", a))
    bs_last <- replicate(sz$n_boot, hard_drain(b, sample.int(b$reps, b$reps, replace = TRUE))[length(b$cut_n)])
    bs <- if (growing) replicate(sz$n_boot, loglog_slope(b$cut_n, hard_drain(b, sample.int(b$reps, b$reps, replace = TRUE)))) else NA
    list(n = b$cut_n, mean = colMeans(g), se = apply(g, 2, sd) / sqrt(b$reps), contra = con, humility = hum,
         growing = growing, slope = if (growing) loglog_slope(b$cut_n, colMeans(g)) else NA_real_,
         slope_ci = if (growing) c(q(bs, 0.025), q(bs, 0.975)) else c(NA_real_, NA_real_),
         boot_last = bs_last)
  })
  names(drain) <- names(batches)
  regret_scale <- 0.5 * log2(core$cut_n) + log2(length(MAIN_ZOO)) + 1
  ## (2) Stealth capacity at the optimal detector's d' = 1
  cap <- lapply(batches, stealth_capacity)
  slopes <- lapply(names(batches), function(a) {
    b <- batches[[a]]
    est <- c(net = loglog_slope(b$cut_n, cap[[a]]$Gamma), contra = loglog_slope(b$cut_n, cap[[a]]$Contra))
    set.seed(seed_for("E5-boot", a))
    bs <- replicate(sz$n_boot, {
      cc <- stealth_capacity(b, sample.int(b$reps, b$reps, replace = TRUE))
      c(net = loglog_slope(b$cut_n, cc$Gamma), contra = loglog_slope(b$cut_n, cc$Contra),
        rho = mean(cc$Humility / cc$Contra, na.rm = TRUE))
    })
    list(est = est, ci_net = c(q(bs["net", ], 0.025), q(bs["net", ], 0.975)),
         ci_contra = c(q(bs["contra", ], 0.025), q(bs["contra", ], 0.975)),
         rho = mean(cap[[a]]$Humility / cap[[a]]$Contra, na.rm = TRUE),
         ci_rho = c(q(bs["rho", ], 0.025), q(bs["rho", ], 0.975)))
  })
  names(slopes) <- names(batches)
  pooled <- do.call(rbind, lapply(names(cap), function(a) cbind(arch = a, cap[[a]], stringsAsFactors = FALSE)))
  ok <- is.finite(pooled$Contra) & is.finite(pooled$theory) & pooled$Contra > 0
  fit <- lm(log(Contra) ~ log(theory), data = pooled[ok, ])
  law_fit <- list(slope = unname(coef(fit)[2]), r2 = summary(fit)$r.squared,
                  ratio = exp(mean(log(pooled$Contra[ok] / pooled$theory[ok]))),
                  ratio_range = range(pooled$Contra[ok] / pooled$theory[ok]))
  ## accountability test: same members, two ways of combining them (independent replicates)
  kmax <- length(core$cut_n)
  ddiff <- drain$A2$boot_last - drain$A1$boot_last
  a1_ok <- all(drain$A1$mean + 2 * drain$A1$se <= regret_scale)
  a2_beyond <- drain$A2$mean[kmax] > regret_scale[kmax]
  list(batches = batches, desc = desc, drain = drain, regret_scale = regret_scale,
       cap = cap, slopes = slopes, pooled = pooled, law_fit = law_fit,
       p_accountability = mean(ddiff > 0, na.rm = TRUE),
       drain_diff = drain$A2$mean[kmax] - drain$A1$mean[kmax], drain_diff_ci = c(q(ddiff, 0.025), q(ddiff, 0.975)),
       a1_within_regret = a1_ok, a2_beyond_regret = a2_beyond)
}


## ---- E6. Ablations and perturbations of the hard nemesis --------------------
experiment_E6_ablation <- function(core, e1, nul, sz) {
  R <- sz$reps_abl; n <- sz$n_main
  variants <- list(
    "tie-break -> always 0" = list(zoo = make_zoo(MAIN_ZOO), tie = "zero", prefix = PREFIX_LEN),
    "complexity prior"      = list(zoo = make_zoo(MAIN_ZOO, "complexity"), tie = "random", prefix = PREFIX_LEN),
    "no warm-up prefix"     = list(zoo = make_zoo(MAIN_ZOO), tie = "random", prefix = 0L),
    "long warm-up (256)"    = list(zoo = make_zoo(MAIN_ZOO), tie = "random", prefix = 256L),
    "learners only (6)"     = list(zoo = make_zoo(LEARNERS), tie = "random", prefix = PREFIX_LEN))
  base_mean <- colMeans(e1$Z[["hard nemesis"]])
  top <- names(sort(abs(base_mean), decreasing = TRUE))[1:5]
  rows <- list(); zlist <- list()
  for (v in names(variants)) {
    V <- variants[[v]]; xs <- vector("list", R)
    for (r in seq_len(R)) {
      set.seed(seed_for("E6", v, r)); u <- runif(V$prefix + n)
      o <- run_engine(V$zoo, n, list(type = "bayes", idx = seq_len(V$zoo$M)),
                      list(kind = "beta", value = Inf), u = u, prefix_len = V$prefix,
                      tie_rule = V$tie)
      xs[[r]] <- o$x
    }
    Z <- zscores(xs, nul); zm <- colMeans(Z)
    zlist[[v]] <- zm
    rows[[v]] <- data.frame(
      variant = v, panel_power = mean(panel_detects(Z, nul)),
      profile_cor = cor(zm, base_mean),
      top5_preserved = mean(sign(zm[top]) == sign(base_mean[top]) & abs(zm[top]) > Z_SIG),
      two_faced = two_faced(zm),
      alpha = mean(vapply(xs, fluct_exponent, 0)), stringsAsFactors = FALSE)
  }
  ## perturbation: flip a random fraction eps of the hard nemesis' bits
  eps_grid <- c(0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3)
  iI <- which(is.infinite(core$betas)); base_full <- batch_x(core, iI, with_prefix = TRUE)
  pert <- do.call(rbind, lapply(eps_grid, function(e) {
    set.seed(seed_for("E6-flip", e))
    full <- lapply(base_full, function(v) {          # flip bits after the (unchanged) warm-up prefix
      f <- c(rep(FALSE, PREFIX_LEN), runif(length(v) - PREFIX_LEN) < e)
      v[f] <- 1L - v[f]; v
    })
    xs <- lapply(full, function(v) v[-seq_len(PREFIX_LEN)])
    Z <- zscores(xs, nul)
    gain <- vapply(full, function(v) {               # the crowd's realized Kelly gain on the perturbed bits
      o <- run_engine(core$zoo, x_given = v, prefix_len = PREFIX_LEN, target = core$target)
      sum(o$realW)
    }, 0)
    data.frame(flip_rate = e, panel_power = mean(panel_detects(Z, nul)),
               max_abs_z = mean(apply(abs(Z), 1, max)), crowd_gain_bits = mean(gain),
               crowd_gain_max = max(gain))
  }))
  list(table = do.call(rbind, rows), zprofiles = zlist, top = top, perturb = pert)
}

## ============================================================================
## S9. VISUALIZATION
## ============================================================================
## Every figure is a function so it can be drawn to the screen, a PNG and the
## combined PDF. Base graphics only.
DIVERGING <- colorRampPalette(c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F7F7F7",
                                "#F4A582", "#D6604D", "#B2182B", "#67001F"))(201)
signed_log <- function(z, cap = 100) sign(z) * log10(1 + pmin(abs(z), cap))
ARCH_COLS <- c(A1 = "#1B9E77", A2 = "#D95F02", A3 = "#7570B3", A4 = "#E7298A")
ARCH_LABS <- c(A1 = "A1 Bayesian crowd (track record)", A2 = "A2 equal-weight committee",
               A3 = "A3 single calibrated learner (KT2)", A4 = "A4 single overconfident heuristic (ALT)")
power_col <- function(pw) rgb(colorRamp(c("#FFFFFF", "#FDAE61", "#D7191C"))(pmin(pmax(pw, 0), 1)) / 255)

pretty_stat <- function(nm) {
  out <- nm
  out <- ifelse(grepl("^bal", nm), paste0(sub("bal", "", nm), "-gram balance"), out)
  out <- ifelse(grepl("^flu", nm), paste0("window sum L=", sub("flu", "", nm)), out)
  out <- ifelse(grepl("^acf", nm), paste0("autocorr. lag ", sub("acf", "", nm)), out)
  out[nm == "run_mean"] <- "mean run length"
  out[nm == "run_max"] <- "longest run"
  out[nm == "gzip"] <- "gzip size"
  out[nm == "extKT5"] <- "outsider KT5 gain"
  out[nm == "extKT8"] <- "outsider KT8 gain"
  out
}

draw_z_colorbar <- function(cap = 100, title = "z vs. fair coin", mar = c(7.5, 0.5, 5.5, 4.5)) {
  par(mar = mar)
  lim <- log10(1 + cap); v <- seq(-lim, lim, length.out = 201)
  image(1, v, matrix(v, nrow = 1), col = DIVERGING, axes = FALSE, xlab = "", ylab = "")
  ticks <- c(-100, -30, -10, -3, 0, 3, 10, 30, 100)
  axis(4, at = signed_log(ticks), labels = ticks, las = 1, cex.axis = 0.75)
  mtext(title, side = 3, line = 0.6, cex = 0.7)
  box()
}

## Figure 1 - how a Bayesian crowd lives with its nemesis
fig_river <- function(e1) {
  rv <- e1$river; zoo <- rv$zoo; M <- zoo$M; cols <- member_colors(zoo$names)
  LW <- rv$nem$LW_full; N <- nrow(LW); pre <- rv$nem$prefix_len; tt <- seq_len(N)
  A <- sweep(LW, 2, zoo$prior_logw, "+")
  W <- exp(A - apply(A, 1, max)); W <- W / rowSums(W)
  crowd_log2 <- function(LWm) {
    A <- sweep(LWm, 2, zoo$prior_logw, "+"); mx <- apply(A, 1, max)
    (mx + log(rowSums(exp(A - mx)))) / log(2)
  }
  mix_nem <- crowd_log2(LW); mix_fair <- crowd_log2(rv$fair$LW_full)
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(c(1, 1, 2, 2, 3, 4), 3, 2, byrow = TRUE), heights = c(2.3, 1.45, 1.6))
  par(mar = c(2.2, 4.6, 4.2, 7.2), mgp = c(2.5, 0.7, 0), las = 1)
  plot(NA, xlim = c(1, N), ylim = c(0, 1), xaxs = "i", yaxs = "i", xlab = "",
       ylab = "posterior weight of member")
  title(main = "Figure 1 - Living with a nemesis: where the crowd puts its trust", line = 2.4, cex.main = 1.25)
  mtext("Every bit is chosen to contradict the crowd's current forecast (hard nemesis, replicate 1). Watch whom the crowd ends up trusting.",
        side = 3, line = 0.9, cex = 0.76)
  lower <- rep(0, N)
  for (i in seq_len(M)) {
    upper <- lower + W[, i]
    polygon(c(tt, rev(tt)), c(lower, rev(upper)), col = cols[i], border = NA)
    lower <- upper
  }
  if (pre > 0) {
    rect(0, 0, pre, 1, col = adjustcolor("white", 0.6), border = NA)
    text(pre / 2, 0.5, "warm-up", srt = 90, cex = 0.7)
  }
  legend(par("usr")[2] + 0.01 * N, 1, legend = zoo$names, fill = cols, border = NA,
         bty = "n", xpd = NA, cex = 0.85, title = "zoo member")
  par(mar = c(3.6, 4.6, 2.2, 7.2))
  yl <- range(c(mix_nem, mix_fair))
  plot(tt, mix_fair, type = "l", col = "grey55", lwd = 1.3, ylim = yl, xaxs = "i",
       xlab = "bit index t", ylab = "crowd log2 wealth")
  lines(tt, mix_nem, lwd = 2.2)
  abline(h = 0, lty = 3)
  mtext("Crowd's Kelly wealth: never rises on the nemesis (black) - yet ends close to where a fair coin leaves it (grey)",
        side = 3, line = 0.5, cex = 0.76)
  barcode <- function(x, ttl) {
    nr <- min(16L, length(x) %/% 64L); m <- matrix(x[seq_len(nr * 64L)], nrow = nr, byrow = TRUE)
    par(mar = c(1, 1.5, 2.6, 1.5))
    image(t(m[nr:1, , drop = FALSE]), col = c("white", "black"), axes = FALSE)
    box(); title(main = ttl, cex.main = 0.95, line = 0.9)
  }
  nb <- min(16L, length(rv$fair$x) %/% 64L) * 64L
  barcode(rv$fair$x, sprintf("Fair coin: first %d bits", nb))
  barcode(rv$nem$x, sprintf("Hard nemesis of the crowd: first %d bits", nb))
}

## Figure 2 - the scar spectrogram (the central picture)
fig_spectrogram <- function(e1, e3) {
  tab <- e3$table
  tem <- which(tab$strategy == "tempering" & tab$level > 0)
  ctrl <- c("fair coin", "shuffled nemesis", "block-shuffled (16)", "Markov-3 surrogate")
  Zc <- cbind(vapply(ctrl, function(nm) colMeans(e1$Z[[nm]]), numeric(ncol(e1$Z[[1]]))),
              e3$Zmean[, tem, drop = FALSE])
  pw <- c(e1$power[ctrl], tab$power[tem])
  clab <- c("fair coin", "shuffled", "block-shuffled", "Markov-3 surr.",
            ifelse(is.infinite(tab$level[tem]), "HARD NEMESIS", paste0("beta = ", beta_label(tab$level[tem]))))
  ns <- nrow(Zc); nc <- ncol(Zc); lim <- log10(101)
  V <- signed_log(Zc)
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(1:2, 1), widths = c(7.2, 1))
  par(mar = c(7.5, 9.5, 5.5, 1), mgp = c(2.5, 0.6, 0))
  image(x = seq_len(nc), y = seq_len(ns), z = t(V[ns:1, , drop = FALSE]), col = DIVERGING,
        zlim = c(-lim, lim), axes = FALSE, xlab = "", ylab = "")
  axis(1, at = seq_len(nc), labels = clab, las = 2, cex.axis = 0.72, tick = FALSE)
  axis(2, at = ns:1, labels = pretty_stat(rownames(Zc)), las = 1, cex.axis = 0.6, tick = FALSE)
  fam <- scar_family(rownames(Zc)); br <- which(fam[-1] != fam[-ns])
  abline(h = ns - br + 0.5, col = "grey35", lwd = 1)
  abline(v = 4.5, lwd = 3, col = "white"); abline(v = 4.5, lwd = 1, col = "grey20")
  sig <- which(abs(Zc) >= Z_SIG, arr.ind = TRUE)
  if (nrow(sig)) text(sig[, 2], ns - sig[, 1] + 1, labels = round(Zc[sig]), cex = 0.42,
                      col = ifelse(abs(V[sig]) > 1.2, "white", "black"))
  mtext(sprintf("%d%%", round(100 * pw)), side = 3, at = seq_len(nc), line = 0.25, cex = 0.55)
  mtext("panel flags:", side = 3, at = 0.4, line = 0.25, cex = 0.55, adj = 1)
  mtext(sprintf("Figure 2 - Scar spectrogram: what %d untargeted observers see", ns), side = 3, line = 3.6,
        cex = 1.1, font = 2, adj = 0)
  mtext(paste0("Cells: mean z of each observer vs. an empirical fair-coin null (numbers where |z| >= ", Z_SIG,
               "). Left of the bar: controls; right: evasion temperature rises toward the hard nemesis."),
        side = 3, line = 2.3, cex = 0.66, adj = 0)
  mtext("Blue = too even / too regular.  Red = over-structured / exploitable.  Top row: share of replicates the whole panel flags (family-wise 5%).",
        side = 3, line = 1.3, cex = 0.66, adj = 0)
  draw_z_colorbar()
}

## Figure 3 - the blind-spot tournament
fig_tournament <- function(e2) {
  h <- e2$hodge_all; hl <- e2$hodge_learn
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(c(1, 1, 2, 3), 2, 2), widths = c(1.5, 1))
  par(mar = c(3.5, 1, 4.5, 1))
  M <- length(h$names); ang <- pi / 2 - 2 * pi * (seq_len(M) - 1) / M
  xy <- cbind(cos(ang), sin(ang)); rad <- 0.15
  plot(NA, xlim = c(-1.35, 1.35), ylim = c(-1.35, 1.3), asp = 1, axes = FALSE, xlab = "", ylab = "")
  title(main = "Figure 3 - Blind-spot tournament", line = 2.6, cex.main = 1.2)
  mtext("Arrow A -> B: A reads B's nemesis better than B reads A's (|z| > 2). Width = size of the flow.",
        side = 3, line = 1.3, cex = 0.72)
  mtext("Orange: mostly cyclic (curl) flow. Node colour and #rank: Hodge potential ('predictive depth').",
        side = 3, line = 0.4, cex = 0.72)
  Y <- h$Y; SE <- h$SE; mx <- max(abs(Y))
  for (i in 1:(M - 1)) for (j in (i + 1):M) {
    y <- Y[i, j]
    if (abs(y) / SE[i, j] < 2) next
    from <- if (y > 0) i else j; to <- if (y > 0) j else i
    d <- xy[to, ] - xy[from, ]; d <- d / sqrt(sum(d^2))
    p0 <- xy[from, ] + d * rad; p1 <- xy[to, ] - d * (rad + 0.02)
    curl_share <- abs(h$curl[i, j]) / max(abs(y), 1e-12)
    arrows(p0[1], p0[2], p1[1], p1[2], lwd = 0.6 + 5 * abs(y) / mx, length = 0.09, angle = 22,
           col = if (curl_share > 0.5) "#D95F02" else adjustcolor("grey25", 0.55))
  }
  pot <- h$potential
  pc <- hcl.colors(100, "Viridis")[pmax(1, pmin(100, round(99 * (pot - min(pot)) / max(diff(range(pot)), 1e-12)) + 1))]
  symbols(xy[, 1], xy[, 2], circles = rep(rad, M), inches = FALSE, add = TRUE, bg = pc, fg = "white", lwd = 2)
  text(xy[, 1], xy[, 2], labels = h$names, cex = 0.7, font = 2,
       col = ifelse(pot > stats::median(pot), "black", "white"))
  text(xy[, 1] * 1.24, xy[, 2] * 1.24, labels = paste0("#", rank(-pot, ties.method = "first")),
       cex = 0.75, col = "grey25")
  hist_null <- function(hh, ttl) {
    par(mar = c(4.3, 4.3, 3.2, 1))
    xmax <- max(c(hh$C_null, hh$C_obs), na.rm = TRUE) * 1.12
    hist(hh$C_null, breaks = seq(0, xmax, length.out = 60), col = "grey70", border = "grey70",
         xlim = c(0, xmax), main = ttl, xlab = "cyclic share of the flow (curl energy / total)",
         ylab = "null draws", cex.main = 0.95)
    abline(v = hh$C_obs, col = "#D95F02", lwd = 3)
    legend("topright", bty = "n", cex = 0.8, text.col = c("#D95F02", "black", "grey30"),
           legend = c(sprintf("observed: %.3f", hh$C_obs), paste0("p = ", fmt_p(hh$p)),
                      "grey: pure hierarchy + noise"))
  }
  hist_null(h, "Cyclicity, all 9 members")
  hist_null(hl, "Cyclicity, self-calibrating learners only")
}

## Figure 4 - the price of hiding
fig_frontier <- function(e3) {
  tab <- e3$table
  tem <- tab[tab$strategy == "tempering" & tab$level > 0 & is.finite(tab$level), ]
  hardr <- tab[tab$strategy == "tempering" & is.infinite(tab$level), ]
  dil <- tab[tab$strategy == "dilution", ]
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(1:3, 1), widths = c(1.15, 1, 0.9))
  par(mar = c(4.6, 4.8, 5.2, 1), mgp = c(2.6, 0.7, 0))
  D_all <- c(tem$dprime, dil$dprime, hardr$dprime); C_all <- c(tem$Contra, dil$Contra, hardr$Contra)
  xl <- range(D_all[D_all > 0]); yl <- range(C_all[C_all > 0]) * c(0.7, 1.5)
  plot(NA, log = "xy", xlim = xl, ylim = yl, xlab = "optimal-detector separation d' (log)",
       ylab = "contradiction loss imposed on the crowd (bits, log)")
  title(main = "Figure 4 - The price of hiding", line = 3.3, cex.main = 1.2)
  mtext("(a) What evasion inflicts vs. how visible it is", side = 3, line = 2, cex = 0.75)
  mtext("fill = share of replicates the generic panel flags", side = 3, line = 0.9, cex = 0.72)
  if (!is.null(e3$first_notice)) {
    rect(xl[1] / 10, yl[1] / 10, e3$first_notice$dprime, yl[2] * 10, col = adjustcolor("#A6D96A", 0.2), border = NA)
    text(sqrt(xl[1] * e3$first_notice$dprime), yl[2] / 1.5, "generic panel\nmostly blind", cex = 0.75, col = "#1A9641")
  }
  dg <- exp(seq(log(xl[1]), log(xl[2]), length.out = 200))
  lines(dg, (dg / 2) * sqrt(e3$S_fair) / log(2), col = "#2166AC", lwd = 1.3)
  lines(dg, dg * e3$Abs_fair / (2 * sqrt(e3$n)) / log(2), col = "#2166AC", lwd = 1.3, lty = 2)
  lines(tem$dprime, tem$Contra, col = "grey30", lwd = 1.3)
  lines(dil$dprime, dil$Contra, col = "grey30", lwd = 1.3, lty = 2)
  points(tem$dprime, tem$Contra, pch = 21, bg = power_col(tem$power), cex = 1.7)
  points(dil$dprime, dil$Contra, pch = 24, bg = power_col(dil$power), cex = 1.4)
  points(hardr$dprime, hardr$Contra, pch = 23, bg = power_col(hardr$power), cex = 2.2)
  text(hardr$dprime, hardr$Contra, "hard", pos = 1, cex = 0.72)
  abline(v = DPRIME_STEALTH, lty = 3)
  legend("topleft", bty = "n", cex = 0.72, inset = c(0, 0.1),
         legend = c("tempering (beta grid)", "dilution (fixed tilt)", "theory: tempering", "theory: dilution"),
         pch = c(21, 24, NA, NA), pt.bg = "grey85", lty = c(1, 2, 1, 2),
         col = c("grey30", "grey30", "#2166AC", "#2166AC"))
  par(mar = c(4.6, 4.6, 5.2, 1))
  yl2 <- range(c(tem$Gamma - 2 * tem$Gamma_se, tem$Gamma + 2 * tem$Gamma_se,
                 dil$Gamma - 2 * dil$Gamma_se, dil$Gamma + 2 * dil$Gamma_se, hardr$Gamma, tem$Contra, 0))
  plot(NA, log = "x", xlim = xl, ylim = yl2, xlab = "optimal-detector separation d' (log)",
       ylab = "bits")
  mtext("(b) What the crowd actually loses", side = 3, line = 2, cex = 0.75)
  mtext("net = contradiction - humility dividend (+-2 SE)", side = 3, line = 0.9, cex = 0.72)
  abline(h = 0, col = "grey50")
  polygon(c(tem$dprime, rev(tem$dprime)), c(tem$Contra, rev(tem$Gamma)), col = adjustcolor("#1B9E77", 0.18), border = NA)
  lines(tem$dprime, tem$Contra, col = "grey35", lty = 3)
  segments(tem$dprime, tem$Gamma - 2 * tem$Gamma_se, tem$dprime, tem$Gamma + 2 * tem$Gamma_se, col = "grey40")
  points(tem$dprime, tem$Gamma, pch = 21, bg = power_col(tem$power), cex = 1.5)
  segments(dil$dprime, dil$Gamma - 2 * dil$Gamma_se, dil$dprime, dil$Gamma + 2 * dil$Gamma_se, col = "grey60")
  points(dil$dprime, dil$Gamma, pch = 24, bg = power_col(dil$power), cex = 1.2)
  points(hardr$dprime, hardr$Gamma, pch = 23, bg = power_col(hardr$power), cex = 2)
  legend("topleft", bty = "n", cex = 0.72, legend = c("net loss, tempering", "net loss, dilution",
         "contradiction (tempering)", "humility dividend"), pch = c(21, 24, NA, 15), lty = c(NA, NA, 3, NA),
         pt.bg = "grey85", col = c("black", "black", "grey35", adjustcolor("#1B9E77", 0.4)), pt.cex = c(1.2, 1, 1, 2))
  par(mar = c(4.6, 4.5, 5.2, 1))
  b <- tem$level
  plot(b, tem$power, log = "x", ylim = c(0, 1), type = "b", pch = 21, bg = "#D7191C",
       xlab = "evasion temperature beta (log)", ylab = "detection power at alpha = 0.05")
  mtext("(c) Who notices first?", side = 3, line = 2, cex = 0.75)
  segments(b, tem$power_lo, b, tem$power_hi, col = "#D7191C")
  lines(b, pnorm(tem$dprime - qnorm(0.95)), type = "b", pch = 22, bg = "#2166AC", col = "#2166AC")
  abline(h = 0.05, lty = 3)
  legend("topleft", bty = "n", cex = 0.72,
         legend = c("generic panel (95% CI)", "optimal detector (knows crowd)"),
         pch = c(21, 22), pt.bg = c("#D7191C", "#2166AC"), col = c("#D7191C", "#2166AC"), lty = 1)
}

## Figure 5 - accountability and the stealth-capacity law
fig_law <- function(e5) {
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(1:2, 1))
  par(mar = c(4.6, 4.8, 5.2, 1), mgp = c(2.6, 0.7, 0))
  dr <- e5$drain; nn <- dr$A1$n
  tr <- function(v) log10(1 + pmax(v, 0))                      # log(1 + bits) keeps values near 0 visible
  allv <- unlist(lapply(dr, function(d) d$mean + 2 * d$se))
  plot(NA, log = "x", xlim = range(nn), ylim = c(0, tr(max(c(allv, e5$regret_scale))) * 1.08),
       xlab = "sequence length n (log)", ylab = "hard-nemesis drain: bits beyond a fair coin", yaxt = "n", xaxt = "n")
  axis(1, at = nn, labels = nn)
  ticks <- c(0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000)
  ticks <- ticks[tr(ticks) <= par("usr")[4]]
  axis(2, at = tr(ticks), labels = ticks, las = 1)
  title(main = "Figure 5 - Accountability is a shield", line = 3.3, cex.main = 1.2)
  mtext("(a) The most hostile sequence possible vs. four ways of combining predictors", side = 3, line = 2, cex = 0.75)
  mtext("dashed: Bayesian regret scale 0.5 log2 n + log2 9 + 1;  y axis on a log(1 + bits) scale", side = 3, line = 0.9, cex = 0.72)
  lines(nn, tr(e5$regret_scale), lty = 2, lwd = 1.5, col = ARCH_COLS["A1"])
  for (a in names(dr)) {
    d <- dr[[a]]
    segments(d$n, tr(d$mean - 2 * d$se), d$n, tr(d$mean + 2 * d$se), col = ARCH_COLS[a])
    lines(d$n, tr(d$mean), type = "b", pch = 19, col = ARCH_COLS[a], lwd = 2.2)
  }
  leg <- vapply(names(dr), function(a) {
    d <- dr[[a]]
    if (isTRUE(d$growing) && is.finite(d$slope_ci[2]) && d$slope_ci[2] >= 0.25)
      sprintf("%s: grows as n^%.2f [%.2f, %.2f]", ARCH_LABS[a], d$slope, d$slope_ci[1], d$slope_ci[2])
    else sprintf("%s: flat, below %.1f bits", ARCH_LABS[a], max(d$mean + 2 * d$se))
  }, "")
  legend("topleft", legend = leg, col = ARCH_COLS[names(dr)], lwd = 2.2, pch = 19, bty = "n", cex = 0.7)
  par(mar = c(4.6, 4.8, 5.2, 1))
  cap <- e5$cap
  allc <- unlist(lapply(cap, function(cc) c(cc$Gamma, cc$Contra))); allc <- allc[is.finite(allc) & allc > 0]
  plot(NA, log = "xy", xlim = range(nn), ylim = range(allc) * c(0.6, 1.6), xaxt = "n",
       xlab = "sequence length n (log)", ylab = "stealth capacity at d' = 1 (bits, log)")
  axis(1, at = nn, labels = nn)
  mtext("(b) Evasion an optimal detector barely notices (d' = 1)", side = 3, line = 2, cex = 0.75)
  mtext(sprintf("solid: contradiction = (d'/2) sqrt(S)/ln2 (R^2 = %.3f); open: net after humility dividend",
                e5$law_fit$r2), side = 3, line = 0.9, cex = 0.72)
  for (a in names(cap)) {
    cc <- cap[[a]]
    lines(cc$n, cc$Contra, type = "b", pch = 19, col = ARCH_COLS[a], lwd = 2)
    okg <- is.finite(cc$Gamma) & cc$Gamma > 0
    points(cc$n[okg], cc$Gamma[okg], pch = 1, col = ARCH_COLS[a], cex = 1.3, lwd = 1.5)
    lines(cc$n[okg], cc$Gamma[okg], col = ARCH_COLS[a], lty = 3)
  }
  leg2 <- vapply(names(cap), function(a) {
    s <- e5$slopes[[a]]
    sprintf("%s: contradiction n^%.2f, humility %.0f%%", a, s$est[["contra"]], 100 * s$rho)
  }, "")
  legend("topleft", legend = leg2, col = ARCH_COLS[names(cap)], lwd = 2, pch = 19, bty = "n", cex = 0.7)
}

## Figure 6 - scar migration with the crowd's memory depth
fig_migration <- function(e4) {
  zm <- e4$zm; Ks <- e4$Ks; nk <- ncol(zm)
  op <- par(no.readonly = TRUE); on.exit(par(op))
  layout(matrix(1:3, 1), widths = c(1.25, 0.2, 1))
  par(mar = c(4.8, 4.8, 5.2, 0.8), mgp = c(2.6, 0.7, 0))
  lim <- log10(101)
  image(x = Ks, y = seq_len(nk), z = signed_log(zm), col = DIVERGING, zlim = c(-lim, lim),
        xlab = "memory depth K of the crowd {KT0 ... KTK}", ylab = "k (k-gram order)", axes = FALSE)
  axis(1, at = Ks); axis(2, at = seq_len(nk), las = 1); box()
  sig <- which(abs(zm) >= Z_SIG, arr.ind = TRUE)
  if (nrow(sig)) text(Ks[sig[, 1]], sig[, 2], round(zm[sig]), cex = 0.62,
                      col = ifelse(abs(signed_log(zm[sig])) > 1.2, "white", "black"))
  lines(Ks, Ks + 2, lty = 2, lwd = 1.5)
  ok <- is.finite(e4$onset)
  points(Ks[ok], e4$onset[ok], pch = 24, bg = "gold", cex = 1.6)
  title(main = "Figure 6 - Scar migration", line = 3.3, cex.main = 1.2)
  mtext("k-gram balance z for the hard nemesis of Markov crowds of growing memory", side = 3, line = 2, cex = 0.7)
  mtext("dashed: k = K+2, the shortest pattern the deepest member cannot see; gold: observed onset", side = 3, line = 0.9, cex = 0.7)
  par(mar = c(4.8, 0.2, 5.2, 3.5))
  v <- seq(-lim, lim, length.out = 201)
  image(1, v, matrix(v, nrow = 1), col = DIVERGING, axes = FALSE, xlab = "", ylab = "")
  axis(4, at = signed_log(c(-100, -10, -3, 0, 3, 10, 100)), labels = c(-100, -10, -3, 0, 3, 10, 100),
       las = 1, cex.axis = 0.7); box()
  par(mar = c(4.8, 4.8, 5.2, 1))
  am <- rowMeans(e4$alpha); asd <- apply(e4$alpha, 1, sd)
  plot(Ks, am, ylim = range(c(am - asd, am + asd, 1, 0)), type = "b", pch = 19, lwd = 2,
       xlab = "memory depth K", ylab = "fluctuation exponent alpha")
  segments(Ks, am - asd, Ks, am + asd)
  abline(h = 1, lty = 2, col = "grey40"); text(max(Ks), 1, "fair coin", pos = 1, cex = 0.75, col = "grey40")
  if (any(e4$de_bruijn == 1, na.rm = TRUE)) {
    kd <- Ks[apply(e4$de_bruijn == 1, 1, any)]
    text(kd, am[match(kd, Ks)], "de Bruijn\ncycle", pos = 4, cex = 0.7, col = "#B2182B")
  }
  title(main = "Hyperuniformity", line = 3.3, cex.main = 1.05)
  mtext("slope of log E[(window sum - L/2)^2] vs log L", side = 3, line = 2, cex = 0.7)
  mtext("1 = fair coin; 0 = partial sums never drift", side = 3, line = 0.9, cex = 0.7)
}

## Draw one figure to PNG (and optionally to the RStudio Plots pane)
show_figure <- function(draw_fun, name, width = 12, height = 8.5) {
  if (CONFIG$save_files) {
    f <- file.path(CONFIG$out_dir, paste0(name, ".png"))
    ok <- tryCatch({ png(f, width = width, height = height, units = "in", res = 110); TRUE },
                   error = function(e) FALSE)
    if (!ok && capabilities("cairo"))       # e.g. Linux without X11: fall back to the cairo backend
      ok <- tryCatch({ png(f, width = width, height = height, units = "in", res = 110, type = "cairo"); TRUE },
                     error = function(e) FALSE)
    if (!ok) message("  (could not open a PNG device; figure '", name, "' not saved as PNG)")
    if (ok) {
      tryCatch(draw_fun(), error = function(e) message("  Figure '", name, "' failed: ", conditionMessage(e)),
               finally = dev.off())
    }
  }
  if (CONFIG$show_plots) {
    tryCatch(draw_fun(), error = function(e)
      message("  Could not draw '", name, "' in the Plots pane (", conditionMessage(e),
              "). Enlarge the pane, or open the PNG in the output folder."))
  }
  invisible(NULL)
}

## ============================================================================
## S1. RESEARCH QUESTION, MOTIVATION AND HYPOTHESES (printed at start)
## ============================================================================
print_preamble <- function(sz) {
  rule("#")
  say("SCARS OF EVASION - a Nemesis Engine for measuring what it costs to be unpredictable")
  rule("#")
  say("mode: ", CONFIG$mode, "   master seed: ", CONFIG$master_seed, "   ", R.version.string,
      "   started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  subheader("RESEARCH QUESTION")
  wrap_say(paste(
    "When a bit sequence is constructed to be unpredictable to a specific population of",
    "learning machines, what structure does the act of evasion impose on it, who can",
    "detect that structure, and how much can an evader actually take from its targets?"))
  subheader("CENTRAL IDEA")
  wrap_say(paste(
    "Instead of treating randomness as a property a sequence either has or lacks and",
    "checking it with a fixed test battery, this program BUILDS sequences that are",
    "provably unpredictable to a chosen crowd of predictors (their nemesis), with a",
    "tunable 'evasion temperature', and then measures - with independent observers, an",
    "optimal detector and the crowd's own Kelly wealth - the scars that evasion leaves",
    "and the price it extracts. 'How random is it?' becomes 'what did hiding cost, and",
    "who can tell?', a question a fixed battery cannot ask."))
  subheader("HYPOTHESES (each is tested and can fail)")
  hyp <- c(
    "H1 Scars exist: the hard nemesis of the 9-member crowd is flagged by the untargeted observer panel (family-wise 5%) in >= 80% of seeds.",
    "H2 Scars are two-faced: the nemesis is at once TOO EVEN (window sums fluctuate less than chance, z < -3) and TOO STRUCTURED (k-gram counts or an outside learner, z > +3).",
    "H3 Blind spots are not one-dimensional: among self-calibrating learners, 'who can read whose nemesis' carries more cyclic (curl) flow than a single ranking plus noise explains (p < 0.05).",
    "H4 Small-tilt law (a check of the theory): at the stealth point d' = 1 the contradiction loss equals (d'/2)*sqrt(S)/ln2 (log-log slope in [0.8, 1.2], R^2 >= 0.9).",
    "H5 Accountability shield: even the hard nemesis cannot drain the track-record-weighted crowd beyond the Bayesian regret scale (0.5*log2 n + log2 9 + 1 bits), while it drains an equal-weight committee of the SAME members beyond it (bootstrap P >= 0.95).",
    "H6 Humility dividend: learning targets win back a positive share of the contradiction loss, because being contradicted makes them less confident; a fixed heuristic wins back ~0.",
    "H7 Tempering beats dilution: at equal optimal-detector separation, tilting in proportion to the target's confidence imposes more contradiction than a hard nemesis diluted with coin flips (Cauchy-Schwarz).",
    "H8 Scar migration: the k-gram order at which over-structure begins moves outward as the crowd's memory deepens (Spearman rho > 0).")
  for (h in hyp) wrap_say(h, indent = "  ")
  subheader("DESIGN AT A GLANCE")
  say("  crowd: ", paste(MAIN_ZOO, collapse = ", "), " (uniform prior)")
  say("  main length n = ", sz$n_main, " bits after a ", PREFIX_LEN, "-bit fair-coin warm-up; horizons ",
      paste(sz$law_n, collapse = "/"))
  say("  replicates: core ", sz$reps_main, ", law ", sz$reps_law, ", tournament ", sz$reps_tour,
      ", migration ", sz$reps_mig, ", ablations ", sz$reps_abl, "; bootstrap ", sz$n_boot)
  say("  evasion temperatures beta: ", paste(beta_label(BETA_GRID), collapse = ", "))
  wrap_say("Hypotheses were sharpened on pilot runs that used other seeds; every number below is recomputed from scratch on the master seed.")
}


## ============================================================================
## REPORTING OF EACH EXPERIMENT
## ============================================================================
report_null <- function(nul) {
  say("  observers in the panel: ", length(nul$names), "  (", paste(unique(scar_family(nul$names)), collapse = ", "), ")")
  say("  empirical null: ", nul$sizes[1], " fair-coin sequences for standardization, ", nul$sizes[2],
      " to set the family-wise threshold, ", nul$sizes[3], " fresh ones to check it")
  say("  detection rule: max |z| over the panel > ", fmt(nul$tau, 2), "  (95th percentile under the null)")
  say("  false-positive check on fresh fair coins: ", fmt(100 * nul$fpr, 1), "%  (95% CI ",
      fmt(100 * nul$fpr_ci[1], 1), "-", fmt(100 * nul$fpr_ci[2], 1), "%; target 5%)")
  if (length(nul$degenerate)) say("  WARNING: degenerate null for: ", paste(nul$degenerate, collapse = ", "))
}

report_E0 <- function(e0) {
  say("  (a) martingale sanity - Kelly gain on fair coins, bits per bit (none may be reliably > 0):")
  wrap_say(paste(sprintf("%s %+.4f", names(e0$fair_rate), e0$fair_rate), collapse = "  "), indent = "      ")
  say("      -> ", if (e0$martingale_ok) "OK: no member profits from pure noise" else "FAIL: a member profits from noise")
  say("  (b) hard-nemesis invariant - largest one-step gain of the crowd: ", format(signif(e0$max_step_gain, 3)),
      if (e0$invariant_ok) "  -> OK (never positive)" else "  -> FAIL")
  say("  (c) determinism - same stream gives the same sequence: ", if (e0$deterministic) "OK" else "FAIL")
  say("  (d) optimal-detector approximation (", e0$n_llr, " exact likelihood-ratio tests per arm, n = ", e0$n_chk, "):")
  say("      predicted d' = ", fmt(e0$dprime_pred, 2), "  empirical d' = ", fmt(e0$dprime_emp, 2),
      "   predicted power = ", fmt(e0$power_pred, 2), "  empirical power = ", fmt(e0$power_emp, 2))
}

report_E1 <- function(e1) {
  d <- e1$desc
  say(sprintf("  %-20s %8s %11s %9s %14s %9s", "condition", "ones", "alternation", "mean run", "alpha (+-sd)", "flagged"))
  for (i in seq_len(nrow(d))) say(sprintf("  %-20s %8.3f %11.3f %9.3f %7.2f (%.2f) %8.0f%%", d$condition[i],
                                        d$share_of_ones[i], d$alternation[i], d$mean_run[i], d$alpha[i],
                                        d$alpha_sd[i], 100 * d$panel_power[i]))
  say("  (alpha = fluctuation exponent: about 1 for a fair coin, about 0 when partial sums never drift)")
  say("")
  say("  The crowd's own verdict (Kelly gain, bits per bit, full run):")
  wrap_say(paste0("on the nemesis: ", paste(sprintf("%s %+.4f", names(e1$zoo_rate_nem), e1$zoo_rate_nem), collapse = "  ")), indent = "    ")
  wrap_say(paste0("on fair coins : ", paste(sprintf("%s %+.4f", names(e1$zoo_rate_fair), e1$zoo_rate_fair), collapse = "  ")), indent = "    ")
  say("  A 'mirror' observer that knows the crowd and the rule predicts ", fmt(100 * e1$mirror_acc, 1),
      "% of nemesis bits exactly (ties are the only randomness left).")
  top_nem <- table(factor(colnames(e1$post_nem)[apply(e1$post_nem, 1, which.max)], levels = colnames(e1$post_nem)))
  top_fair <- table(factor(colnames(e1$post_fair)[apply(e1$post_fair, 1, which.max)], levels = colnames(e1$post_fair)))
  say("  Most-trusted member at the end (seeds): nemesis -> ",
      paste(sprintf("%s %d", names(top_nem)[top_nem > 0], top_nem[top_nem > 0]), collapse = ", "),
      "; fair coin -> ", paste(sprintf("%s %d", names(top_fair)[top_fair > 0], top_fair[top_fair > 0]), collapse = ", "))
  say("  mean final posterior weight on the nemesis: ",
      paste(sprintf("%s %.2f", colnames(e1$post_nem), colMeans(e1$post_nem)), collapse = "  "))
  say("")
  cen <- e1$census[order(-abs(e1$census$mean_z)), ]
  say("  Strongest scars of the hard nemesis (mean z; consistency = share of seeds with |z| > ", Z_SIG, ", same sign):")
  for (i in seq_len(min(10, nrow(cen)))) say(sprintf("    %-22s %-20s z = %+9.1f   consistency %3.0f%%",
                                                    pretty_stat(cen$stat[i]), cen$family[i], cen$mean_z[i],
                                                    100 * cen$seed_consistency[i]))
  flu <- e1$mz[grepl("^flu", names(e1$mz))]; strc <- e1$mz[grepl("^bal|^ext", names(e1$mz))]
  say("  two-faced test: most negative window-sum z = ", fmt(min(flu), 1), "; most positive k-gram/outsider z = ",
      fmt(max(strc), 1), "  -> two-faced: ", if (e1$two_faced) "YES" else "NO")
  say("  over-structured k-gram orders: {", paste(e1$pos_k, collapse = ","), "}")
  per <- e1$periods[is.finite(e1$periods)]
  say("  eventually periodic nemeses: ", length(per), " of ", length(e1$periods),
      if (length(per)) paste0(" (periods ", paste(unique(per), collapse = ","), ")") else "")
}

report_E2 <- function(e2) {
  X <- e2$Xmean
  say("  Kelly gain (bits/bit) of each SEEKER (rows) on the hard nemesis OF each member (columns):")
  say(sprintf("  %-8s %s", "", paste(sprintf("%7s", colnames(X)), collapse = "")))
  for (i in seq_len(nrow(X))) say(sprintf("  %-8s %s", rownames(X)[i], paste(sprintf("%7.3f", X[i, ]), collapse = "")))
  say("  (diagonal = each member on its own nemesis)")
  wrap_say(paste0("outsider KT5 on each nemesis: ", paste(sprintf("%s %+.3f", colnames(X), e2$ext[1, ]), collapse = "  ")), indent = "  ")
  wrap_say(paste0("panel flags each single-target nemesis in: ", paste(sprintf("%s %.0f%%", colnames(X), 100 * e2$power), collapse = "  ")), indent = "  ")
  for (nm in c("hodge_all", "hodge_learn")) {
    h <- e2[[nm]]
    say("")
    say("  ", if (nm == "hodge_all") "All 9 members" else "Self-calibrating learners only", ":")
    sp <- sort(h$potential, decreasing = TRUE)
    wrap_say(paste0("Hodge potential ('predictive depth'): ", paste(sprintf("%s %+.3f", names(sp), sp), collapse = "  ")), indent = "    ")
    say("    cyclic share of flow = ", fmt(h$C_obs, 3), "  vs. hierarchy+noise null mean ", fmt(mean(h$C_null), 4),
        "  (p = ", fmt_p(h$p), ")")
    if (nm == "hodge_learn" && !is.null(h$triangles)) {
      tt <- head(h$triangles, 3)
      for (i in seq_len(nrow(tt))) say(sprintf("    triangle %-36s circulation %.4f  z = %5.1f  [%s]", tt$triangle[i],
                                               tt$circulation[i], tt$z[i],
                                               if (tt$ordinal_cycle[i]) "rock-paper-scissors" else "cardinal inconsistency"))
    }
  }
  if (!is.null(e2$half)) say("  split-half replication of learner cyclicity: p = ", fmt_p(e2$half[1]), " and ", fmt_p(e2$half[2]))
}

report_E3 <- function(e3) {
  tab <- e3$table
  say(sprintf("  %-10s %7s %13s %9s %9s %8s %8s", "strategy", "level", "net (bits)", "contra", "humility", "d'", "flagged"))
  for (i in seq_len(nrow(tab))) say(sprintf("  %-10s %7s %7.2f+-%-5.2f %9.2f %9.2f %8.2f %7.0f%%",
                                            tab$strategy[i], if (tab$strategy[i] == "tempering") beta_label(tab$level[i]) else format(tab$level[i]),
                                            tab$Gamma[i], tab$Gamma_se[i], tab$Contra[i], tab$Humility[i],
                                            tab$dprime[i], 100 * tab$power[i]))
  if (!is.null(e3$stealth)) say("  STEALTH WINDOW: ", fmt(e3$stealth$Contra, 2), " bits of contradiction (net ",
                                fmt(e3$stealth$Gamma, 2), " +- ", fmt(e3$stealth$Gamma_se, 2), ") at beta = ",
                                beta_label(e3$stealth$level), " while the generic panel flags ", fmt(100 * e3$stealth$power, 0),
                                "%; the optimal detector is already at d' = ", fmt(e3$stealth$dprime, 2))
  if (!is.null(e3$first_notice)) say("  The generic panel first reaches 50% power at beta = ", beta_label(e3$first_notice$level),
                                     " (d' = ", fmt(e3$first_notice$dprime, 2), ")")
  b <- e3$betrayal[!is.na(e3$betrayal$beta), ]
  say("  Betrayal order (first temperature at which each observer reaches |z| > ", Z_SIG, "; Inf = only the hard nemesis):")
  for (i in seq_len(min(8, nrow(b)))) say(sprintf("    %-24s beta = %-5s z = %+7.1f", pretty_stat(b$stat[i]), beta_label(b$beta[i]), b$z[i]))
  say("  observers betrayed by some tempered (finite-beta) sequence: ", sum(is.finite(e3$betrayal$beta)),
      "; only by the hard nemesis: ", sum(is.infinite(e3$betrayal$beta)),
      "; never: ", sum(is.na(e3$betrayal$beta)), " (of ", nrow(e3$betrayal), ")")
  cm <- e3$compare
  say("  Tempering vs dilution at equal d' (paired bootstrap 95% CI); Cauchy-Schwarz factor A = ", fmt(e3$A_pred, 2), ":")
  for (i in seq_len(nrow(cm))) say(sprintf("    d' = %.1f: contradiction ratio %s   net difference (bits) %s", cm$dprime[i],
                                           fmt_ci(cm$ratio_contra[i], cm$contra_lo[i], cm$contra_hi[i], 2),
                                           fmt_ci(cm$net_diff[i], cm$net_diff_lo[i], cm$net_diff_hi[i], 2)))
}

report_E4 <- function(e4) {
  say(sprintf("  %-3s %8s %9s %15s %13s %8s  %s", "K", "onset k", "peak z", "min window z", "alpha (sd)", "flagged", "periodic?"))
  for (i in seq_along(e4$Ks)) {
    pr <- e4$period[i, ]; pr <- pr[is.finite(pr)]
    ptxt <- if (length(pr)) sprintf("%d/%d seeds, period %s%s", length(pr), ncol(e4$period), paste(unique(pr), collapse = ","),
                                    if (any(e4$de_bruijn[i, ] == 1, na.rm = TRUE)) " = a de Bruijn cycle" else "") else "no"
    say(sprintf("  %-3d %8s %9.1f %15.1f %7.2f (%.2f) %7.0f%%  %s", e4$Ks[i],
                ifelse(is.na(e4$onset[i]), "-", e4$onset[i]), e4$peak[i], e4$flu_z[i],
                mean(e4$alpha[i, ]), sd(e4$alpha[i, ]), 100 * e4$power[i], ptxt))
  }
  say("  Spearman rho(onset, K) = ", fmt(e4$rho, 2), "  bootstrap 95% CI [", fmt(e4$rho_ci[1], 2), ", ", fmt(e4$rho_ci[2], 2), "]",
      if (diff(e4$rho_ci) < 1e-9) "  (identical in every resample: the onsets never change)" else "")
}

report_E5 <- function(e5) {
  say("  (1) HARD DRAIN - bits the hard nemesis takes beyond what a fair coin costs (mean +- SE):")
  nn <- e5$drain$A1$n
  say(sprintf("    %-4s %s   %s", "", paste(sprintf("%13s", paste0("n=", nn)), collapse = ""), "exponent [95% CI]"))
  for (a in names(e5$drain)) {
    d <- e5$drain[[a]]
    say(sprintf("    %-4s %s   %s", a, paste(sprintf("%8.2f+-%-4.2f", d$mean, d$se), collapse = ""),
                if (isTRUE(d$growing)) sprintf("%.2f [%.2f, %.2f]", d$slope, d$slope_ci[1], d$slope_ci[2]) else "n/a (stays near 0)"))
  }
  say(sprintf("    %-4s %s", "ref", paste(sprintf("%13.2f", e5$regret_scale), collapse = "")),
      "   <- Bayesian regret scale 0.5*log2(n) + log2(9) + 1")
  for (a in names(e5$desc)) say("    ", a, ": ", e5$desc[[a]])
  say("")
  say("  (2) STEALTH CAPACITY at optimal-detector d' = 1 (bits):")
  for (a in names(e5$cap)) {
    cc <- e5$cap[[a]]; s <- e5$slopes[[a]]
    say(sprintf("    %s  contradiction %s | net %s | S %s", a,
                paste(sprintf("%6.2f", cc$Contra), collapse = ""), paste(sprintf("%6.2f", cc$Gamma), collapse = ""),
                paste(sprintf("%7.1f", cc$S), collapse = "")))
    kk <- nrow(cc)
    say("        contradiction exponent ", fmt_ci(s$est[["contra"]], s$ci_contra[1], s$ci_contra[2], 2),
        "   humility share ", fmt_ci(s$rho, s$ci_rho[1], s$ci_rho[2], 2),
        "   S(n)/S(n/2) at the last doubling ", fmt(cc$S[kk] / cc$S[kk - 1], 2))
  }
  say("  (S(n)/S(n/2) = 2 means the target's confidence never fades, i.e. sqrt(n) stealth capacity;")
  say("   a ratio drifting toward 1 means logarithmic growth, i.e. sqrt(log n) capacity.)")
  lf <- e5$law_fit
  say("  Small-tilt law, pooled: log-log slope ", fmt(lf$slope, 3), ", R^2 ", fmt(lf$r2, 4),
      ", measured/theory ", fmt(lf$ratio, 4), " (range ", fmt(lf$ratio_range[1], 3), "-", fmt(lf$ratio_range[2], 3), ")")
  say("  Accountability: hard drain at the largest n, committee A2 minus crowd A1 = ",
      fmt_ci(e5$drain_diff, e5$drain_diff_ci[1], e5$drain_diff_ci[2], 2), " bits   bootstrap P(> 0) = ", fmt(e5$p_accountability, 3))
  say("  crowd within the regret scale at every n: ", if (e5$a1_within_regret) "yes" else "no",
      ";  committee beyond it at the largest n: ", if (e5$a2_beyond_regret) "yes" else "no")
}

report_E6 <- function(e6) {
  tb <- e6$table
  say(sprintf("  %-24s %8s %12s %11s %11s %7s", "variant", "flagged", "profile cor", "top-5 kept", "two-faced", "alpha"))
  for (i in seq_len(nrow(tb))) say(sprintf("  %-24s %7.0f%% %12.3f %10.0f%% %11s %7.2f", tb$variant[i], 100 * tb$panel_power[i],
                                           tb$profile_cor[i], 100 * tb$top5_preserved[i],
                                           if (tb$two_faced[i]) "yes" else "no", tb$alpha[i]))
  say("  top-5 baseline scars: ", paste(pretty_stat(e6$top), collapse = "; "))
  pt <- e6$perturb
  say("  Perturbation - flip a random fraction of the hard nemesis' bits:")
  for (i in seq_len(nrow(pt))) say(sprintf("    flip %4.0f%%: panel flags %5.1f%%   mean max|z| %7.1f   crowd gain %+7.2f bits (best seed %+6.2f)",
                                           100 * pt$flip_rate[i], 100 * pt$panel_power[i], pt$max_abs_z[i],
                                           pt$crowd_gain_bits[i], pt$crowd_gain_max[i]))
}


## ============================================================================
## S10. FINDINGS: verdicts, robustness classes, machine-generated interpretation
## ============================================================================
build_findings <- function(R) {
  rows <- list()
  add <- function(id, claim, evidence, verdict, robustness)
    rows[[length(rows) + 1L]] <<- data.frame(id = id, claim = claim, evidence = evidence, verdict = verdict,
                                             robustness = robustness, stringsAsFactors = FALSE)
  e1 <- R$e1; e2 <- R$e2; e3 <- R$e3; e4 <- R$e4; e5 <- R$e5; e6 <- R$e6
  abl_ok <- function(col, thr = NULL) {
    if (is.null(e6)) return("not tested")
    v <- e6$table[[col]]; ok <- if (is.null(thr)) v else v >= thr
    if (all(ok)) "STABLE across all 5 ablations" else
      paste0("FRAGILE: fails under ", paste(e6$table$variant[!ok], collapse = "; "))
  }
  if (!is.null(e1)) {
    pw <- e1$power[["hard nemesis"]]; k <- round(pw * R$sz$reps_main); ci <- wilson(k, R$sz$reps_main)
    add("H1", "Evasion leaves scars an untargeted panel detects",
        sprintf("hard nemesis flagged in %.0f%% of %d seeds (95%% CI %.0f-%.0f%%); fair coins %.0f%%",
                100 * pw, R$sz$reps_main, 100 * ci[1], 100 * ci[2], 100 * e1$power[["fair coin"]]),
        if (pw >= 0.8) "SUPPORTED" else if (pw < 0.5) "REFUTED" else "INCONCLUSIVE",
        abl_ok("panel_power", 0.8))
    flu <- e1$mz[grepl("^flu", names(e1$mz))]; strc <- e1$mz[grepl("^bal|^ext", names(e1$mz))]
    add("H2", "Scars are two-faced: too even AND too structured",
        sprintf("most negative window-sum z %.1f (%s); most positive k-gram/outsider z %.1f (%s)",
                min(flu), pretty_stat(names(flu)[which.min(flu)]), max(strc), pretty_stat(names(strc)[which.max(strc)])),
        if (e1$two_faced) "SUPPORTED" else "REFUTED", abl_ok("two_faced"))
  }
  if (!is.null(e2)) {
    hl <- e2$hodge_learn; ha <- e2$hodge_all
    rob <- if (!is.null(e2$half)) {
      if (all(e2$half < 0.05)) "STABLE: significant in both halves of the replicates" else "FRAGILE: not significant in both halves"
    } else "not tested"
    ncyc <- if (!is.null(hl$triangles)) sum(hl$triangles$ordinal_cycle & hl$triangles$z > Z_SIG) else 0
    add("H3", "Blind spots are not one-dimensional",
        sprintf("learners: curl share %.3f vs null %.4f (p = %s); %d ordinal rock-paper-scissors triangle(s) with z > %d; all 9: %.3f (p = %s)",
                hl$C_obs, mean(hl$C_null), fmt_p(hl$p), ncyc, Z_SIG, ha$C_obs, fmt_p(ha$p)),
        if (is.finite(hl$p) && hl$p < 0.05) "SUPPORTED" else "REFUTED", rob)
  }
  if (!is.null(e5)) {
    lf <- e5$law_fit
    per_arch <- vapply(e5$cap, function(cc) exp(mean(log(cc$Contra / cc$theory), na.rm = TRUE)), 0)
    add("H4", "Small-tilt law (theory check): contradiction = (d'/2) sqrt(S)/ln2",
        sprintf("pooled log-log slope %.3f, R^2 %.4f, measured/theory %.4f", lf$slope, lf$r2, lf$ratio),
        if (lf$slope >= 0.8 && lf$slope <= 1.2 && lf$r2 >= 0.9) "SUPPORTED" else "REFUTED",
        if (all(per_arch > 0.9 & per_arch < 1.1)) "STABLE across all 4 architectures" else
          paste0("FRAGILE: off by >10% for ", paste(names(per_arch)[!(per_arch > 0.9 & per_arch < 1.1)], collapse = ",")))
    d1 <- e5$drain$A1; d2 <- e5$drain$A2; kmax <- length(d1$n)
    ok5 <- e5$p_accountability >= 0.95 && e5$a1_within_regret && e5$a2_beyond_regret
    add("H5", "Accountability shield: track record caps what a nemesis can take",
        sprintf("hard drain at n=%d: crowd %.1f +- %.1f bits (regret scale %.1f) vs committee %.1f +- %.1f bits%s; P(committee > crowd) = %.3f",
                d1$n[kmax], d1$mean[kmax], d1$se[kmax], e5$regret_scale[kmax], d2$mean[kmax], d2$se[kmax],
                if (isTRUE(d2$growing)) sprintf(" growing as n^%.2f", d2$slope) else "", e5$p_accountability),
        if (ok5) "SUPPORTED" else if (e5$p_accountability <= 0.5) "REFUTED" else "INCONCLUSIVE",
        paste0("crowd within regret scale at every n: ", if (e5$a1_within_regret) "yes" else "NO",
               "; committee beyond it at the largest n: ", if (e5$a2_beyond_regret) "yes" else "NO"))
    r1 <- e5$slopes$A1; r3 <- e5$slopes$A3; r4 <- e5$slopes$A4
    learners_ok <- is.finite(r1$ci_rho[1]) && r1$ci_rho[1] > 0 && is.finite(r3$ci_rho[1]) && r3$ci_rho[1] > 0
    fixed_ok <- is.finite(r4$rho) && abs(r4$rho) < 0.05
    add("H6", "Humility dividend: learners win back part of the contradiction loss",
        sprintf("share won back at d'=1: crowd %.2f [%.2f, %.2f]; KT2 %.2f [%.2f, %.2f]; committee %.2f; fixed heuristic %.3f",
                r1$rho, r1$ci_rho[1], r1$ci_rho[2], r3$rho, r3$ci_rho[1], r3$ci_rho[2], e5$slopes$A2$rho, r4$rho),
        if (learners_ok && fixed_ok) "SUPPORTED" else if (!learners_ok) "REFUTED" else "INCONCLUSIVE",
        "bootstrap over replicates")
  }
  if (!is.null(e3)) {
    cm <- e3$compare[e3$compare$dprime == 1, ]
    add("H7", "Tempering beats dilution (contradiction at equal d')",
        sprintf("ratio at d'=1: %.2f [%.2f, %.2f] vs Cauchy-Schwarz A = %.2f; net difference %.2f [%.2f, %.2f] bits",
                cm$ratio_contra, cm$contra_lo, cm$contra_hi, e3$A_pred, cm$net_diff, cm$net_diff_lo, cm$net_diff_hi),
        if (is.finite(cm$contra_lo) && cm$contra_lo > 1) "SUPPORTED" else
          if (is.finite(cm$contra_hi) && cm$contra_hi < 1) "REFUTED" else "INCONCLUSIVE",
        { r <- e3$compare; if (all(r$contra_lo > 1, na.rm = TRUE) && all(is.finite(r$contra_lo))) "STABLE at d' = 0.5, 1 and 2" else "FRAGILE: depends on d'" })
  }
  if (!is.null(e4)) {
    add("H8", "Scar migration: over-structure onset moves outward with memory",
        sprintf("onset k for K = 0..6: %s; Spearman rho %.2f [%.2f, %.2f]", paste(ifelse(is.na(e4$onset), "-", e4$onset), collapse = " "),
                e4$rho, e4$rho_ci[1], e4$rho_ci[2]),
        if (e4$rho_ci[1] > 0) "SUPPORTED" else if (e4$rho_ci[2] < 0) "REFUTED" else "INCONCLUSIVE",
        "bootstrap over replicates")
  }
  do.call(rbind, rows)
}

## Machine-generated interpretation: sentences assembled from the results
print_discoveries <- function(R) {
  e1 <- R$e1; e2 <- R$e2; e3 <- R$e3; e4 <- R$e4; e5 <- R$e5; e6 <- R$e6
  n <- 0L
  item <- function(txt) { n <<- n + 1L; wrap_say(paste0(n, ". ", txt), indent = "  ") }
  if (!is.null(e1)) {
    d <- e1$desc; hn <- d[d$condition == "hard nemesis", ]; fc <- d[d$condition == "fair coin", ]
    item(sprintf(paste("The hard nemesis looks flawless to first-order eyes (share of ones %.3f, alternation %.3f, mean run %.2f;",
                       "fair coin %.3f / %.3f / %.2f), yet the untargeted panel flags %.0f%% of seeds. Its partial sums never",
                       "drift: fluctuation exponent %.2f versus %.2f for fair coins."),
                 hn$share_of_ones, hn$alternation, hn$mean_run, fc$share_of_ones, fc$alternation, fc$mean_run,
                 100 * hn$panel_power, hn$alpha, fc$alpha))
    flu <- e1$mz[grepl("^flu", names(e1$mz))]; strc <- e1$mz[grepl("^bal|^ext", names(e1$mz))]
    item(sprintf("Two-faced scar: the sequence is too EVEN where the crowd looks (%s, z = %.1f) and too STRUCTURED where it does not (%s, z = %+.1f; over-structured k-gram orders {%s}).",
                 pretty_stat(names(flu)[which.min(flu)]), min(flu), pretty_stat(names(strc)[which.max(strc)]), max(strc),
                 paste(e1$pos_k, collapse = ",")))
    sh <- d[d$condition == "shuffled nemesis", ]; mk <- d[d$condition == "Markov-3 surrogate", ]
    bk <- d[d$condition == "block-shuffled (16)", ]
    item(sprintf("Controls locate the scar in ORDER, not in counts: shuffling the nemesis drops detection to %.0f%% (what remains is its exact 50/50 count); keeping only 16-bit blocks leaves %.0f%%; a Markov-3 copy (all statistics up to 4-grams) is flagged in %.0f%% - it keeps the 'too structured' face but loses the 'too even' one (alpha %.2f vs %.2f).",
                 100 * sh$panel_power, 100 * bk$panel_power, 100 * mk$panel_power, mk$alpha, hn$alpha))
    item(sprintf("Unpredictability is relational: no crowd member can profit from its nemesis, yet a mirror observer who knows the crowd predicts %.1f%% of its bits.", 100 * e1$mirror_acc))
    tops <- colnames(e1$post_nem)[apply(e1$post_nem, 1, which.max)]
    topf <- colnames(e1$post_fair)[apply(e1$post_fair, 1, which.max)]
    main_top <- names(sort(table(tops), decreasing = TRUE))[1]
    fair_top <- names(sort(table(topf), decreasing = TRUE))[1]
    if (main_top == fair_top) {
      item(sprintf("From the inside, the nemesis feels like noise: the crowd ends up trusting %s in %d of %d seeds (mean weight %.2f), exactly as on fair coins (%s, weight %.2f), and its wealth ends close to the fair-coin level (see E5). Only outside observers see the scars.",
                   main_top, sum(tops == main_top), length(tops), mean(e1$post_nem[, main_top]),
                   fair_top, mean(e1$post_fair[, fair_top])))
    } else {
      item(sprintf("Under attack the crowd shifts its trust: it ends up trusting %s in %d of %d seeds (mean weight %.2f), whereas on fair coins it trusts %s (%d of %d seeds).",
                   main_top, sum(tops == main_top), length(tops), mean(e1$post_nem[, main_top]),
                   fair_top, sum(topf == fair_top), length(topf)))
    }
    alt <- hn$alternation - fc$alternation
    item(sprintf("Human-randomness check: people asked to act randomly are often reported to over-alternate. This nemesis %s (alternation %+.3f vs fair coin), so evading THIS crowd does not by itself reproduce that bias; testing the idea needs real human data.",
                 if (abs(alt) < 0.01) "does not" else if (alt > 0) "does" else "does the opposite", alt))
  }
  if (!is.null(e3)) {
    b <- e3$betrayal[is.finite(e3$betrayal$beta), ]
    nb_hard <- sum(is.infinite(e3$betrayal$beta))
    if (nrow(b)) item(sprintf("First to notice: '%s' reaches |z| > %d at beta = %s, before any other of the %d observers (%d observers react only to the hard nemesis). Generated hypothesis: evasion of a memory-limited crowd is first betrayed by %s.",
                              pretty_stat(b$stat[1]), Z_SIG, beta_label(b$beta[1]), length(R$nul$names), nb_hard,
                              tolower(scar_family(b$stat[1]))))
    else item(sprintf("No single observer reaches |z| > %d for any tempered sequence; %d observers react only to the hard nemesis.", Z_SIG, nb_hard))
    if (!is.null(e3$stealth)) item(sprintf("Stealth window: an evader can impose %.2f bits of contradiction while the generic panel flags %.0f%% of replicates - but the crowd wins most of it back (net %.2f +- %.2f bits), and an optimal detector already sits at d' = %.2f.",
                                           e3$stealth$Contra, 100 * e3$stealth$power, e3$stealth$Gamma, e3$stealth$Gamma_se, e3$stealth$dprime))
    cm <- e3$compare[e3$compare$dprime == 1, ]
    net_txt <- if (is.finite(cm$net_diff_hi) && cm$net_diff_hi < 0) {
      sprintf(" But the net result reverses: tempering leaves the evader %.2f bits WORSE off [%.2f, %.2f], because contradicting a confident target teaches it the most humility.",
              -cm$net_diff, -cm$net_diff_hi, -cm$net_diff_lo)
    } else if (is.finite(cm$net_diff_lo) && cm$net_diff_lo > 0) {
      sprintf(" The net gain agrees: +%.2f bits [%.2f, %.2f].", cm$net_diff, cm$net_diff_lo, cm$net_diff_hi)
    } else sprintf(" In net terms (after the humility dividend) the two strategies are indistinguishable (difference %.2f [%.2f, %.2f] bits).",
                   cm$net_diff, cm$net_diff_lo, cm$net_diff_hi)
    item(sprintf("Tempering vs dilution at d' = 1: tempering imposes %.2fx the contradiction of dilution (Cauchy-Schwarz predicts %.2fx).%s",
                 cm$ratio_contra, e3$A_pred, net_txt))
  }
  if (!is.null(e2)) {
    hl <- e2$hodge_learn; tri <- hl$triangles
    top <- if (!is.null(tri)) tri[tri$ordinal_cycle & tri$z > Z_SIG, ] else NULL
    if (!is.null(top) && nrow(top)) {
      item(sprintf("A rock-paper-scissors loop of blind spots: %s (circulation z = %.1f). Generated hypothesis: these inductive biases are incomparable - evading one can make you easier prey for another.",
                   top$triangle[1], top$z[1]))
    } else {
      item(sprintf("Blind spots among learners carry significant curl (share %.3f, p = %s) but no clean rock-paper-scissors loop: 'predictive depth' is not one number, yet the inconsistency is cardinal (strongest in the triangle %s) rather than a full cycle.",
                   hl$C_obs, fmt_p(hl$p), if (!is.null(tri)) tri$members[1] else "-"))
    }
  }
  if (!is.null(e5)) {
    d1 <- e5$drain$A1; d2 <- e5$drain$A2; d3 <- e5$drain$A3; d4 <- e5$drain$A4; k <- length(d1$n)
    item(sprintf("Accountability is a shield: against the most hostile sequence possible, the same nine predictors lose %.1f bits beyond a fair coin when averaged equally%s, but only %.1f +- %.1f bits when weighted by track record (n = %d; the Bayesian regret scale is %.1f). A single calibrated learner loses %.1f bits; a single overconfident heuristic %.0f.",
                 d2$mean[k], if (isTRUE(d2$growing)) sprintf(" (growing as n^%.2f)", d2$slope) else "",
                 d1$mean[k], d1$se[k], d1$n[k], e5$regret_scale[k], d3$mean[k], d4$mean[k]))
    s <- e5$slopes
    item(sprintf("Humility dividend: at the stealth point, learning targets win back %.0f%% (crowd) and %.0f%% (KT2) of the contradiction they suffer, the committee %.0f%%, the fixed heuristic %.0f%%. Generated hypothesis: the share won back measures how fast a learner converts contradiction into doubt.",
                 100 * s$A1$rho, 100 * s$A3$rho, 100 * s$A2$rho, 100 * s$A4$rho))
  }
  if (!is.null(e4)) {
    on <- e4$onset
    sat <- length(unique(na.omit(on[e4$Ks >= 3]))) == 1
    item(sprintf("Scar migration: over-structure begins at k = %s for crowds of memory K = 0..6 (peak z falls from %.0f to %.0f). %s",
                 paste(ifelse(is.na(on), "-", on), collapse = ","), e4$peak[1], e4$peak[length(e4$peak)],
                 if (sat) "The onset tracks K+2 at first, then stalls: deeper memory mostly dims the scar instead of pushing it out."
                 else "The onset keeps moving outward as memory deepens."))
    if (any(e4$de_bruijn == 1, na.rm = TRUE)) {
      kk <- e4$Ks[apply(e4$de_bruijn == 1, 1, any)]
      item(sprintf("Discovered object: the nemesis of the memory-%s crowd locks into a de Bruijn cycle - the shortest loop containing every %s-bit word exactly once - perfectly balanced for the crowd and perfectly predictable for anyone with one more bit of memory.",
                   paste(kk, collapse = ","), paste(kk + 1, collapse = ",")))
    }
  }
  if (!is.null(e6)) {
    pt <- e6$perturb; half <- pt$flip_rate[pt$panel_power < 0.5]
    item(sprintf("Scars survive noise: with %.0f%% of bits flipped the panel still flags %.0f%% of seeds%s. The crowd's gain stays near its fair-coin level (%.1f bits at 30%% flips vs %.1f on the intact nemesis).",
                 100 * pt$flip_rate[pt$flip_rate == 0.1], 100 * pt$panel_power[pt$flip_rate == 0.1],
                 if (length(half)) sprintf("; detection drops below 50%% only at %.0f%% flips", 100 * min(half)) else "",
                 pt$crowd_gain_bits[nrow(pt)], pt$crowd_gain_bits[1]))
  }
}

print_closing <- function(R, runtime) {
  header("LIMITATIONS (what this program cannot establish)")
  lim <- c(
    "Every result is relative to THIS crowd of 9 simple predictors and THIS panel of observers; other crowds may leave other scars.",
    "Sequences are short (hundreds to thousands of bits). Growth exponents are fitted over 4-6 horizons and cannot separate log n from a small power of n.",
    "The small-tilt law is a second-order expansion checked numerically (H4), not proven; it is expected to fail for strong tilts.",
    "Novelty is claimed for the combination and the measurements, not for the ingredients (Ville/Kelly martingales, KT estimators, HodgeRank, hyperuniformity, de Bruijn sequences). No literature review was performed.",
    "The human-randomness comparison is qualitative; testing it needs real human-generated sequences.")
  for (l in lim) wrap_say(paste0("- ", l))
  header("REPRODUCIBILITY")
  say("  mode = ", CONFIG$mode, ", master seed = ", CONFIG$master_seed, ", runtime = ", fmt(runtime, 1), " s, ", R.version.string)
  say("  Every random stream is derived from the master seed by a string hash, so each experiment can be re-run alone.")
  say("  Change CONFIG$master_seed (or set SOE_SEED) to replicate the whole study on independent randomness.")
  if (CONFIG$save_files) say("  Files written to: ", normalizePath(CONFIG$out_dir, mustWork = FALSE))
  header("POTENTIAL EXTENSIONS")
  ext <- c(
    "Replace the crowd with real models (for example small neural sequence models) and ask what their nemeses reveal about their inductive biases.",
    "Feed real human 'random' sequences through the panel and compare their scar spectrogram with nemeses of different crowds.",
    "Derive the humility-dividend share analytically for KT learners and compare it with the measured value.",
    "Search over crowds for the one whose nemesis leaves the faintest scars (the 'hardest crowd to hide from').")
  for (l in ext) wrap_say(paste0("- ", l))
}

save_outputs <- function(R, findings) {
  if (!CONFIG$save_files) return(invisible(NULL))
  od <- CONFIG$out_dir
  w <- function(df, f) tryCatch(utils::write.csv(df, file.path(od, f), row.names = FALSE),
                                error = function(e) message("  could not write ", f, ": ", conditionMessage(e)))
  if (!is.null(findings)) w(findings, "findings.csv")
  if (!is.null(R$e1)) { w(R$e1$census, "E1_scar_census.csv"); w(R$e1$desc, "E1_descriptives.csv") }
  if (!is.null(R$e2)) {
    w(data.frame(seeker = rownames(R$e2$Xmean), R$e2$Xmean, check.names = FALSE), "E2_exploitation_matrix.csv")
    if (!is.null(R$e2$hodge_learn$triangles)) w(R$e2$hodge_learn$triangles, "E2_learner_triangles.csv")
  }
  if (!is.null(R$e3)) {
    w(R$e3$table, "E3_frontier.csv")
    w(data.frame(stat = rownames(R$e3$Zmean), R$e3$Zmean, check.names = FALSE), "E3_mean_z_by_condition.csv")
    w(R$e3$compare, "E3_tempering_vs_dilution.csv")
  }
  if (!is.null(R$e4)) w(data.frame(K = R$e4$Ks, onset = R$e4$onset, peak_z = R$e4$peak, min_window_z = R$e4$flu_z,
                                   alpha = rowMeans(R$e4$alpha), R$e4$zm), "E4_migration.csv")
  if (!is.null(R$e5)) {
    w(R$e5$pooled, "E5_stealth_capacity.csv")
    w(do.call(rbind, lapply(names(R$e5$drain), function(a) data.frame(arch = a, n = R$e5$drain[[a]]$n,
             drain = R$e5$drain[[a]]$mean, se = R$e5$drain[[a]]$se, contra = R$e5$drain[[a]]$contra,
             humility = R$e5$drain[[a]]$humility))), "E5_hard_drain.csv")
  }
  if (!is.null(R$e6)) { w(R$e6$table, "E6_ablations.csv"); w(R$e6$perturb, "E6_perturbation.csv") }
  writeLines(.SOE$lines, file.path(od, "report.txt"))
  writeLines(capture.output(sessionInfo()), file.path(od, "session_info.txt"))
  invisible(NULL)
}


## ============================================================================
## MAIN
## ============================================================================
safe_run <- function(label, expr) {
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch(expr, error = function(e) {
    say("  !! ", label, " FAILED: ", conditionMessage(e), "  (continuing with the remaining experiments)")
    NULL
  })
  if (!is.null(out)) say("  [", label, " finished in ", fmt(elapsed_since(t0), 1), " s]")
  out
}

main <- function() {
  t_start <- proc.time()[["elapsed"]]
  .SOE$lines <- character(0)
  sz <- study_sizes(CONFIG$mode)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  if (CONFIG$save_files) {
    ok <- tryCatch({ dir.create(CONFIG$out_dir, showWarnings = FALSE, recursive = TRUE); file.access(CONFIG$out_dir, 2) == 0 },
                   error = function(e) FALSE)
    if (!isTRUE(ok)) {
      CONFIG$out_dir <<- file.path(tempdir(), "scars_of_evasion_output")
      dir.create(CONFIG$out_dir, showWarnings = FALSE, recursive = TRUE)
      message("Working directory not writable; writing outputs to ", CONFIG$out_dir)
    }
  }
  print_preamble(sz)
  R <- list(sz = sz)
  main_zoo <- make_zoo(MAIN_ZOO)
  crowd <- list(type = "bayes", idx = seq_along(MAIN_ZOO))

  header("E0. Calibrating the independent observer panel")
  R$nul <- safe_run("E0 null calibration", calibrate_null(sz$n_main, sz$null_sizes, seed_for("null", sz$n_main)))
  if (is.null(R$nul)) stop("The observer panel could not be calibrated; nothing else can be measured.")
  report_null(R$nul)

  header("CORE RUNS. Tempering the Bayesian crowd (A1) and diluting its hard nemesis")
  R$core <- safe_run("A1 tempering batch", run_temper_batch(main_zoo, crowd, "A1", sz$reps_main, max(sz$law_n),
                                                             sz$law_n, n_keep = sz$n_main))
  if (is.null(R$core)) stop("Core runs failed; see the message above.")
  R$dil <- safe_run("A1 dilution batch", run_dilution_batch(main_zoo, crowd, "A1", sz$reps_main, sz$n_main, max(sz$law_n)))

  header("E0 (continued). Sanity checks of the machinery")
  R$e0 <- safe_run("E0 checks", experiment_E0_checks(R$core, sz))
  if (!is.null(R$e0)) report_E0(R$e0)

  header("E1. Anatomy of a nemesis (baselines and controls)")
  R$e1 <- safe_run("E1", experiment_E1_anatomy(R$core, R$nul, sz))
  if (!is.null(R$e1)) report_E1(R$e1)

  header("E2. The blind-spot tournament (nemesis of each member, read by all)")
  R$e2 <- safe_run("E2", experiment_E2_tournament(sz, R$nul))
  if (!is.null(R$e2)) report_E2(R$e2)

  header("E3. The evasion-detectability frontier (tempering vs dilution)")
  R$e3 <- if (!is.null(R$dil)) safe_run("E3", experiment_E3_frontier(R$core, R$dil, R$nul, sz)) else NULL
  if (!is.null(R$e3)) report_E3(R$e3)

  header("E4. Scar migration across crowd memory depth")
  R$e4 <- safe_run("E4", experiment_E4_migration(R$nul, sz))
  if (!is.null(R$e4)) report_E4(R$e4)

  header("E5. Accountability, humility and the stealth-capacity law")
  R$e5 <- safe_run("E5", experiment_E5_law(R$core, sz))
  if (!is.null(R$e5)) report_E5(R$e5)

  header("E6. Ablations and perturbations of the hard nemesis")
  R$e6 <- if (!is.null(R$e1)) safe_run("E6", experiment_E6_ablation(R$core, R$e1, R$nul, sz)) else NULL
  if (!is.null(R$e6)) report_E6(R$e6)

  header("FIGURES")
  figs <- list(
    list(f = if (!is.null(R$e1)) function() fig_river(R$e1), name = "fig1_living_with_a_nemesis", w = 12, h = 9),
    list(f = if (!is.null(R$e1) && !is.null(R$e3)) function() fig_spectrogram(R$e1, R$e3), name = "fig2_scar_spectrogram", w = 13, h = 10),
    list(f = if (!is.null(R$e2)) function() fig_tournament(R$e2), name = "fig3_blind_spot_tournament", w = 12, h = 8.5),
    list(f = if (!is.null(R$e3)) function() fig_frontier(R$e3), name = "fig4_price_of_hiding", w = 15, h = 6.5),
    list(f = if (!is.null(R$e5)) function() fig_law(R$e5), name = "fig5_accountability_shield", w = 13, h = 6.8),
    list(f = if (!is.null(R$e4)) function() fig_migration(R$e4), name = "fig6_scar_migration", w = 12.5, h = 6.5))
  for (fg in figs) if (!is.null(fg$f)) { show_figure(fg$f, fg$name, fg$w, fg$h); say("  drew ", fg$name) }
  if (CONFIG$save_files) {
    pdf_ok <- tryCatch({ pdf(file.path(CONFIG$out_dir, "all_figures.pdf"), width = 14, height = 9.5); TRUE },
                       error = function(e) FALSE)
    if (pdf_ok) {
      for (fg in figs) if (!is.null(fg$f)) tryCatch(fg$f(), error = function(e) message("  PDF page failed: ", conditionMessage(e)))
      dev.off()
      say("  saved all_figures.pdf")
    }
  }

  header("RESULTS. Hypothesis verdicts")
  findings <- tryCatch(build_findings(R), error = function(e) { say("  could not build findings: ", conditionMessage(e)); NULL })
  if (!is.null(findings)) for (i in seq_len(nrow(findings))) {
    say(sprintf("  %-3s %-13s %s", findings$id[i], findings$verdict[i], findings$claim[i]))
    wrap_say(paste0("evidence: ", findings$evidence[i]), indent = "        ")
    wrap_say(paste0("robustness: ", findings$robustness[i]), indent = "        ")
  }
  header("INTERPRETATION. What the engine discovered (machine-generated)")
  tryCatch(print_discoveries(R), error = function(e) say("  could not generate interpretation: ", conditionMessage(e)))
  runtime <- elapsed_since(t_start)
  print_closing(R, runtime)
  save_outputs(R, findings)
  rule("#")
  say("Done in ", fmt(runtime / 60, 1), " min. The full results object is SOE_RESULTS in your workspace.")
  rule("#")
  R$findings <- findings
  invisible(R)
}

SOE_RESULTS <- main()

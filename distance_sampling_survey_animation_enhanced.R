# Enhanced animated line-transect distance sampling survey.
#
# This version keeps the true detection function visible in every frame, fits
# an estimated half-normal detection function from the observed distances, and
# compares the true average detection probability within w with the running
# observed detection proportion.

# This idea was inspired by material at distancesampling.org

# and the code from David Miller at
# https://gist.github.com/dill/2b0c120d5484d338d8ef

# Note animals can be detected from multiple lines
# This could easily be changed if one wanted 
# by changing the coordinate system to be bounded in the (0,1) by (0,1) box
# 

set.seed(1234)

output_gif <- "distance_sampling_survey_animation_enhanced.gif"
frame_dir <- "distance_sampling_survey_animation_enhanced_frames"

pars <- list(
  n_animals = 250,
  n_transects = 8,
  sigma = 0.030,
  truncation_distance = 0.09,
  frame_every = 2,
  pause_at_end = 80,
  title_cex = 0.80
)

half_normal <- function(distance, sigma) {
  exp(-(distance^2) / (2 * sigma^2))
}

effective_strip_width <- function(sigma, w) {
  integrate(function(z) half_normal(z, sigma), lower = 0, upper = w)$value
}

true_detection_probability <- function(sigma, w) {
  effective_strip_width(sigma, w) / w
}

estimate_sigma <- function(distances, w, true_sigma) {
  if (length(distances) < 5 || length(unique(round(distances, 5))) < 3) {
    return(NA_real_)
  }

  neg_loglik <- function(log_sigma) {
    sigma <- exp(log_sigma)
    normalizer <- integrate(
      function(z) half_normal(z, sigma),
      lower = 0,
      upper = w
    )$value
    -sum(log(half_normal(distances, sigma) / normalizer))
  }

  fit <- try(
    optimize(
      neg_loglik,
      interval = log(c(true_sigma / 8, w * 8))
    ),
    silent = TRUE
  )
  if (inherits(fit, "try-error")) {
    return(NA_real_)
  }
  exp(fit$minimum)
}

simulate_animals <- function(n) {
  data.frame(
    id = seq_len(n),
    x = runif(n),
    y = runif(n),
    detected = FALSE,
    detected_transect = NA_integer_,
    detected_distance = NA_real_
  )
}

make_transects <- function(n) {
  x <- seq(0.05, 0.95, length.out = n)
  data.frame(
    id = seq_along(x),
    x = x,
    y0 = 0,
    y1 = 1
  )
}

draw_detection_panel <- function(sigma, w, hist_distances, n_opportunities,
                                 n_detection_events) {
  breaks <- seq(0, w, length.out = 13)
  counts <- tabulate(cut(hist_distances, breaks, labels = FALSE),
                     nbins = length(breaks) - 1)
  ymax <- max(8, counts + 2)

  hist(
    hist_distances,
    breaks = breaks,
    xlim = c(0, w),
    ylim = c(0, ymax),
    col = "#8ECAE6",
    border = "white",
    main = "Observed distances and detection functions",
    xlab = "Distance from transect",
    ylab = "Detected animals",
    las = 1
  )

  d <- seq(0, w, length.out = 300)
  bin_width <- diff(breaks)[1]
  scale_to_counts <- function(curve_sigma) {
    if (length(hist_distances) == 0) {
      return(rep(NA_real_, length(d)))
    }
    half_normal(d, curve_sigma) * length(hist_distances) * bin_width /
      integrate(function(z) half_normal(z, curve_sigma), 0, w)$value
  }

  true_curve <- scale_to_counts(sigma)
  if (all(is.na(true_curve))) {
    true_curve <- half_normal(d, sigma) * ymax * 0.85
  }
  lines(d, true_curve, col = "#1D4E89", lwd = 3)

  sigma_hat <- estimate_sigma(hist_distances, w, sigma)
  if (!is.na(sigma_hat)) {
    lines(d, scale_to_counts(sigma_hat), col = "#E63946", lwd = 3, lty = 2)
  }

  true_p <- true_detection_probability(sigma, w)
  observed_p <- if (n_opportunities > 0) n_detection_events / n_opportunities else NA_real_
  esw <- effective_strip_width(sigma, w)
  abline(v = esw, col = "#D95F02", lty = 2, lwd = 2)

  label <- sprintf(
    "true p = %.2f\nobs p = %d/%d = %s\nsigma: %.3f%s",
    true_p,
    n_detection_events,
    n_opportunities,
    if (is.na(observed_p)) "NA" else sprintf("%.2f", observed_p),
    sigma,
    if (is.na(sigma_hat)) "" else sprintf(" / %.3f", sigma_hat)
  )
  usr <- par("usr")
  text(
    usr[2] - 0.02 * diff(usr[1:2]),
    usr[4] - 0.10 * diff(usr[3:4]),
    label,
    adj = c(1, 1),
    cex = 1.36,
    col = "grey15"
  )
}

draw_detection_legend <- function() {
  plot.new()
  legend(
    "center",
    legend = c("true detection function", "estimated detection function", "true ESW"),
    col = c("#1D4E89", "#E63946", "#D95F02"),
    lty = c(1, 2, 2),
    lwd = c(3, 3, 2),
    bty = "n",
    cex = 0.72
  )
}

draw_survey <- function(animals, transects, tr_id, y_now, current_id, esw, pars,
                        n_opportunities, n_detection_events) {
  plot(
    NA,
    xlim = c(-0.02, 1.02),
    ylim = c(-0.02, 1.02),
    asp = 1,
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "Line-transect survey"
  )
  box(col = "grey35")

  done <- transects$id < tr_id
  current <- transects$id == tr_id

  if (any(done)) {
    apply(transects[done, ], 1, function(tr) {
      rect(
        as.numeric(tr["x"]) - pars$truncation_distance, 0,
        as.numeric(tr["x"]) + pars$truncation_distance, 1,
        col = adjustcolor("#BDBDBD", 0.16),
        border = NA
      )
      lines(rep(as.numeric(tr["x"]), 2), c(0, 1), col = "grey60", lty = 2)
    })
  }

  x_now <- transects$x[current]
  rect(
    max(0, x_now - pars$truncation_distance), 0,
    min(1, x_now + pars$truncation_distance), 1,
    col = adjustcolor("#F4A261", 0.18),
    border = NA
  )
  rect(
    max(0, x_now - esw), 0,
    min(1, x_now + esw), 1,
    col = adjustcolor("#D95F02", 0.12),
    border = NA
  )
  lines(rep(x_now, 2), c(0, 1), col = "#1D4E89", lwd = 3)
  segments(x_now, 0, x_now, y_now, col = "#E63946", lwd = 4)
  abline(h = y_now, col = adjustcolor("#E63946", 0.35), lty = 3)

  not_detected <- !animals$detected
  points(animals$x[not_detected], animals$y[not_detected],
         pch = 21, bg = "white", col = "grey60", cex = 0.75)
  points(animals$x[animals$detected], animals$y[animals$detected],
         pch = 21, bg = "#2A9D8F", col = "#155D54", cex = 0.95)

  if (!is.na(current_id)) {
    obs <- animals[animals$id == current_id, ]
    segments(x_now, obs$y, obs$x, obs$y, col = "#E63946", lwd = 2)
    points(obs$x, obs$y, pch = 21, bg = "#E63946", col = "white", cex = 1.35)
  }

  mtext(
    sprintf(
      "Transect %d/%d   unique detections: %d/%d",
      tr_id, nrow(transects), sum(animals$detected), nrow(animals)
    ),
    side = 1,
    line = 0.5,
    cex = 0.70
  )
  mtext(
    sprintf(
      "opportunities: %d   detected events: %d",
      n_opportunities, n_detection_events
    ),
    side = 1,
    line = 1.5,
    cex = 0.70
  )
}

draw_survey_legend <- function() {
  plot.new()
  legend(
    "center",
    legend = c("undetected", "detected", "current detection", "truncation strip", "ESW"),
    pch = c(21, 21, 21, NA, NA),
    pt.bg = c("white", "#2A9D8F", "#E63946", NA, NA),
    col = c("grey60", "#155D54", "white", "#F4A261", "#D95F02"),
    lty = c(NA, NA, NA, 1, 1),
    lwd = c(NA, NA, NA, 6, 6),
    bty = "n",
    cex = 0.70
  )
}

draw_frame <- function(animals, transects, tr_id, y_now, current_id, esw,
                       hist_distances, n_opportunities, n_detection_events,
                       pars) {
  layout(matrix(c(1, 2, 3, 4), nrow = 1), widths = c(1.15, 0.42, 1, 0.55))
  par(
    family = "sans",
    mar = c(3.2, 4.8, 3.4, 0.8),
    oma = c(0, 0, 2.2, 0),
    cex.main = pars$title_cex
  )

  draw_survey(
    animals = animals,
    transects = transects,
    tr_id = tr_id,
    y_now = y_now,
    current_id = current_id,
    esw = esw,
    pars = pars,
    n_opportunities = n_opportunities,
    n_detection_events = n_detection_events
  )
  par(mar = c(3.2, 0, 3.4, 0.4))
  draw_survey_legend()
  par(mar = c(3.2, 4.8, 3.4, 0.8), cex.main = pars$title_cex)
  draw_detection_panel(
    sigma = pars$sigma,
    w = pars$truncation_distance,
    hist_distances = hist_distances,
    n_opportunities = n_opportunities,
    n_detection_events = n_detection_events
  )
  par(mar = c(3.2, 0, 3.4, 0.4))
  draw_detection_legend()
  mtext(
    "Distance sampling survey: true and estimated detection functions",
    side = 3,
    outer = TRUE,
    line = 0.6,
    font = 2,
    cex = 0.84
  )
}

plotter <- function(record_frame = NULL) {
  animals <- simulate_animals(pars$n_animals)
  transects <- make_transects(pars$n_transects)
  esw <- effective_strip_width(pars$sigma, pars$truncation_distance)
  hist_distances <- numeric(0)
  frame_count <- 0
  n_opportunities <- 0
  n_detection_events <- 0

  emit_frame <- function(y_now, current_id) {
    record_frame(function() {
      old_par <- par(no.readonly = TRUE)
      on.exit(par(old_par), add = TRUE)
      draw_frame(
        animals = animals,
        transects = transects,
        tr_id = tr_id,
        y_now = y_now,
        current_id = current_id,
        esw = esw,
        hist_distances = hist_distances,
        n_opportunities = n_opportunities,
        n_detection_events = n_detection_events,
        pars = pars
      )
    })
  }

  for (tr_id in seq_len(nrow(transects))) {
    tr <- transects[tr_id, ]
    candidates <- animals[order(animals$y), ]
    distances <- abs(candidates$x - tr$x)
    in_strip <- distances <= pars$truncation_distance

    for (j in which(in_strip)) {
      obs <- candidates[j, ]
      p_detect <- half_normal(distances[j], pars$sigma)
      detected_event <- runif(1) < p_detect
      newly_detected <- !animals$detected[obs$id] && detected_event

      n_opportunities <- n_opportunities + 1
      n_detection_events <- n_detection_events + as.integer(detected_event)

      if (detected_event) {
        hist_distances <- c(hist_distances, distances[j])
      }
      if (newly_detected) {
        animals$detected[obs$id] <- TRUE
        animals$detected_transect[obs$id] <- tr_id
        animals$detected_distance[obs$id] <- distances[j]
      }

      frame_count <- frame_count + 1
      if (detected_event || frame_count %% pars$frame_every == 0) {
        emit_frame(
          y_now = obs$y,
          current_id = if (detected_event) obs$id else NA_integer_
        )
      }
    }
  }

  for (i in seq_len(pars$pause_at_end)) {
    tr_id <- nrow(transects)
    emit_frame(y_now = 1, current_id = NA_integer_)
  }
}

render_png_frames <- function(path = frame_dir) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }
  old_frames <- list.files(path, pattern = "^frame_[0-9]+[.]png$", full.names = TRUE)
  if (length(old_frames)) {
    file.remove(old_frames)
  }

  frame_id <- 0
  record_frame <- function(draw_fun) {
    frame_id <<- frame_id + 1
    filename <- file.path(path, sprintf("frame_%04d.png", frame_id))
    png(filename, width = 1250, height = 500, res = 120)
    on.exit(dev.off(), add = TRUE)
    draw_fun()
  }

  plotter(record_frame = record_frame)
  normalizePath(path, mustWork = FALSE)
}

frames_path <- render_png_frames()
message("PNG frames written to:")
message(frames_path)

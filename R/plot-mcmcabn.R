plot.mcmcabn <- function(x, max.score = FALSE, mark.moves = FALSE, ...) {
  if (!is.logical(mark.moves) || length(mark.moves) != 1 || is.na(mark.moves)) {
    stop("mark.moves should be TRUE or FALSE.")
  }
  dta <- data.frame(x[c("scores", "alpha", "method", "rejection")])
  dta$X <- seq_along(x$scores)
  ## best score: maximum for mlik, minimum for bic/aic/mdl (abn scale)
  lower <- .lowerIsBetter(x)
  max.score. <- if (lower) min(x$scores) else max(x$scores)
  ## the label of the best score lies on the inner side of the dashed line (the best score is
  ## at the edge of the panel), so that it is not cut
  label.vjust <- if (lower) -0.5 else 1.5
  best.line <- list(
    geom_hline(yintercept = max.score., linetype = "dashed", color = "red", alpha = 0.8),
    annotate("text", x = 1, y = max.score., label = round(max.score., digits = 2), hjust = 0,
      vjust = label.vjust, color = "red"))

  if (!max.score) {
    ## one colour per move type, whichever types occur; filled: accepted, open: rejected
    move.points <- NULL
    if (mark.moves) {
      mv <- dta[!is.na(dta$method), ]
      mv$move <- factor(mv$method, levels = c("MC3", "REV", "MBR"))
      mv$outcome <- factor(ifelse(mv$rejection == 0, "accepted", "rejected"),
        levels = c("accepted", "rejected"))
      move.points <- list(
        geom_point(data = mv, aes(color = .data$move, shape = .data$outcome), size = 1.2),
        scale_color_manual(values = c(MC3 = "#37454B", REV = "#56B4E9", MBR = "#F2C500"),
          drop = TRUE),
        scale_shape_manual(values = c(accepted = 16, rejected = 1), drop = TRUE),
        labs(color = "Last move", shape = NULL))
    }
    original_plot <- ggplot(data = dta, aes(x = .data$X, y = .data$scores)) +
      geom_line(alpha = 0.5) +
      best.line +
      move.points +
      labs(x = "Returned DAG", y = "Score", title = "Trace plot") +
      theme_pubr()

    y_density <- axis_canvas(original_plot, axis = "y", coord_flip = TRUE) +
      geom_density(data = dta, aes(x = .data$scores), fill = "grey50", color = NA,
        alpha = 0.3) +
      coord_flip()

    # create the combined plot
    g <- ggdraw(insert_yaxis_grob(plot = original_plot, grob = y_density, position = "right"))
    plot(g)
    invisible(g)
  } else {
    dta$cummax <- if (lower) cummin(dta$scores) else cummax(dta$scores)
    p <- ggplot(data = dta, aes(x = .data$X, y = .data$cummax)) +
      geom_line() +
      best.line +
      theme_pubr() +
      labs(x = "Returned DAG", y = "Best score so far", title = "Best score so far")
    plot(p)
    invisible(p)
  }
}  # EOF

## TRUE if smaller scores are better (bic, aic, mdl on the abn scale); outputs without
## a "score" component (earlier versions) are mlik; [[ ]] avoids partial matching of $scores
.lowerIsBetter <- function(x) {
  !is.null(x[["score"]]) && x[["score"]] %in% c("bic", "aic", "mdl")
}

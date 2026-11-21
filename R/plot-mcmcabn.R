plot.mcmcabn <- function(x, max.score = FALSE, ...) {
  dta <- data.frame(x[c("scores", "alpha", "method")])
  dta$X <- seq_along(x$scores)
  ## best score: maximum for mlik, minimum for bic/aic/mdl (abn scale)
  lower <- .lowerIsBetter(x)
  max.score. <- if (lower) min(x$scores) else max(x$scores)
  label.vjust <- if (lower) 1.5 else -0.5
  ## one colour per move type, whichever types occur in the run
  move.col <- c(MBR = "#F2C500", MC3 = "#37454B", REV = "#56B4E9")
  ## REV and MBR moves are marked by points (if there are any)
  large.points <- function(d) {
    large <- d[d$method %in% c("REV", "MBR"), ]
    if (nrow(large) > 0) {
      list(geom_point(data = large, aes(color = factor(.data$method))),
        scale_color_manual(values = move.col), labs(colour = "Methods"))
    }
  }

  if (!max.score) {
    original_plot <- ggplot(data = dta, aes(x = .data$X, y = .data$scores)) +
      geom_line(alpha = 0.5) +
      geom_hline(yintercept = max.score., linetype = "dashed", color = "red", alpha = 0.8) +
      annotate("text", x = 0, y = max.score., label = round(max.score., digits = 2), hjust = 0,
        vjust = label.vjust, color = "red") +
      large.points(dta) +
      labs(x = "DAG index", y = "DAG scores", title = "Trace plot") +
      theme_pubr()

    y_density <- axis_canvas(original_plot, axis = "y", coord_flip = TRUE) +
      geom_density(data = dta[!is.na(dta$method), ],
        aes(x = .data$scores, fill = factor(.data$method)), color = NA, alpha = 0.3) +
      scale_fill_manual(values = move.col) +
      coord_flip()

    # create the combined plot
    g <- ggdraw(insert_yaxis_grob(plot = original_plot, grob = y_density, position = "right"))
    plot(g)
    invisible(g)
  } else {
    dta$cummax <- if (lower) cummin(dta$scores) else cummax(dta$scores)
    p <- ggplot(data = dta, aes(x = .data$X, y = .data$cummax)) +
      geom_line() +
      geom_hline(yintercept = max.score., linetype = "dashed", color = "red", alpha = 0.8) +
      annotate("text", x = 0, y = max.score., label = round(max.score., digits = 2), hjust = 0,
        vjust = label.vjust, color = "red") +
      large.points(dta) +
      theme_pubr() +
      labs(x = "DAG index", y = "DAG scores", title = "Trace plot")
    plot(p)
    invisible(p)
  }
}  # EOF

## TRUE if smaller scores are better (bic, aic, mdl on the abn scale); outputs without
## a "score" component (earlier versions) are mlik; [[ ]] avoids partial matching of $scores
.lowerIsBetter <- function(x) {
  !is.null(x[["score"]]) && x[["score"]] %in% c("bic", "aic", "mdl")
}

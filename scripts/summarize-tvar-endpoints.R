args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Supply the private endpoint output directory.")
}
directory <- args[1L]
for (p in c(1L, 6L)) {
  path <- file.path(directory, paste0("p", p, ".csv"))
  if (!file.exists(path)) {
    next
  }
  x <- utils::read.csv(path)
  fields <- c("s", "H_minutes", "sigma_mg_dl")
  keep <- x[fields]
  draws <- keep
  draws$.iteration <- x$iteration
  draws$.chain <- x$chain
  draws$.draw <- seq_len(nrow(x))
  post <- posterior::summarise_draws(
    posterior::as_draws_df(draws),
    median = stats::median,
    q05 = function(y) stats::quantile(y, .05),
    q95 = function(y) stats::quantile(y, .95),
    rhat = posterior::rhat,
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  )
  utils::write.csv(
    post,
    file.path(directory, paste0("p", p, "-posterior.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    stats::cor(keep, method = "spearman"),
    file.path(directory, paste0("p", p, "-spearman.csv"))
  )
  print(post)
  print(stats::cor(keep, method = "spearman"))
  pairs <- do.call(
    rbind,
    lapply(split(x, x$chain), function(rows) {
      correlations <- stats::cor(rows[fields], method = "spearman")
      data.frame(
        chain = rows$chain[1L],
        s_H = correlations[1L, 2L],
        s_sigma = correlations[1L, 3L],
        H_sigma = correlations[2L, 3L]
      )
    })
  )
  utils::write.csv(
    pairs,
    file.path(directory, paste0("p", p, "-chain-correlations.csv")),
    row.names = FALSE
  )
  grDevices::pdf(file.path(directory, paste0("p", p, "-joint-posterior.pdf")))
  colors <- grDevices::adjustcolor(
    grDevices::hcl.colors(length(unique(x$chain)), "Dark 3"),
    alpha.f = 0.45
  )
  graphics::pairs(
    keep,
    col = colors[x$chain],
    pch = 16,
    cex = 0.4,
    main = paste("TV-AR order", p, "| colored by HMC chain")
  )
  grDevices::dev.off()
}

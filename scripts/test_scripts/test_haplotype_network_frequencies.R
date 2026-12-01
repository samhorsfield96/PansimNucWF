script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1L])))
network_script <- file.path(script_dir, "..", "plot_haplotypes_network.R")

test_frequencies <- function(top_n) {
  test_dir <- tempfile("haplotype-frequencies-")
  dir.create(test_dir)
  on.exit(unlink(test_dir, recursive = TRUE))
  outpref <- file.path(test_dir, "output")

  profiles <- list(
    list(pop = 0L, gen = 0L, sigs = c("", "1:10:G", "1:10:G", "1:20:T")),
    list(pop = 0L, gen = 1L, sigs = c("", "1:10:G", "1:10:G", "1:20:T", "1:20:T")),
    list(pop = 0L, gen = 2L, sigs = c("", "1:10:G", "1:10:G", "1:10:G", "1:20:T")),
    list(pop = 1L, gen = 0L, sigs = c("", "1:10:G", "1:10:G", "1:20:T", "1:30:A")),
    list(pop = 1L, gen = 1L, sigs = c("", "1:10:G", "1:20:T", "1:20:T",
                                      "1:30:A", "1:30:A;1:40:C")),
    list(pop = 1L, gen = 2L, sigs = c("", "1:10:G", "1:10:G", "1:20:T"))
  )
  sample_meta <- do.call(rbind, lapply(profiles, function(x) {
    genome_id <- seq_along(x$sigs)
    data.frame(
      sample = sprintf("pop_%d_gen_%d_genome_%d", x$pop, x$gen, genome_id),
      population_id = x$pop, generation = x$gen, genome_id = genome_id,
      mut_sig = x$sigs, log_sel_coeff = 0
    )
  }))
  saveRDS(sample_meta, paste0(outpref, "_genome_profiles.rds"))

  env <- new.env(parent = globalenv())
  env$commandArgs <- function(trailingOnly = FALSE) {
    c("unused.vcf", test_dir, outpref, as.character(top_n))
  }
  sys.source(network_script, envir = env)

  data <- env$hap_data
  totals <- aggregate(freq ~ population_id + generation, data, sum)
  stopifnot(all(abs(totals$freq - 1) < 1e-12))
  observed <- subset(data, population_id == 0 & generation == 0 & profile_str == "1:10:G")
  stopifnot(nrow(observed) == 1L, abs(observed$freq - 0.5) < 1e-12)
  if (top_n > 0L) {
    stopifnot(nrow(env$hap_lines) < nrow(data))
  }

  for (plot in list(env$p_area, env$p_hap, env$p_sel)) {
    built <- ggplot2::ggplot_build(env$add_facets(plot))$data[[1L]]
    at_generations <- built[abs(built$x - round(built$x)) < 1e-10, ]
    heights <- aggregate(ymax ~ PANEL + x, at_generations, max)
    stopifnot(nrow(heights) == nrow(totals), all(abs(heights$ymax - 1) < 1e-10))
  }
  area <- ggplot2::ggplot_build(env$add_facets(env$p_area))$data[[1L]]
  migrant <- subset(area, PANEL == 2 & x == 1 & fill == env$type_colour_values[["migrant"]])
  stopifnot(nrow(migrant) > 0L, any(migrant$ymax > migrant$ymin))
  patterns <- ggplot2::ggplot_build(env$add_facets(env$p_sel))$data[[1L]]
  migrant_pattern <- subset(patterns, PANEL == 2 & x == 1 & pattern == "circle")
  stopifnot(nrow(migrant_pattern) > 0L, any(migrant_pattern$ymax > migrant_pattern$ymin))
  for (entry in list(list(env$p_lines, "colour", env$hap_lines$type),
                     list(env$p_area, "fill", env$hap_area_data$type),
                     list(env$p_sel, "pattern", env$hap_area_data$type),
                     list(env$p_sel, "pattern_colour", env$hap_area_data$type))) {
    scale <- ggplot2::ggplot_build(env$add_facets(entry[[1L]]))$plot$scales$get_scales(entry[[2L]])
    breaks <- as.character(scale$get_breaks())
    breaks <- breaks[!is.na(breaks)]
    stopifnot(identical(breaks, intersect(env$type_stack_order, entry[[3L]])))
  }
}

test_frequencies(0L)
test_frequencies(1L)
message("Haplotype frequency and stacked-plot checks passed.")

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

  if (top_n == 0L) {
    fallback_profiles <- data.frame(
      sample = c("pop_0_gen_0_genome_1", "pop_0_gen_0_genome_2",
                 "pop_0_gen_1_genome_1"),
      population_id = 0L, generation = c(0L, 0L, 1L), genome_id = c(1L, 2L, 1L),
      mut_sig = c("A;X", "A;X1;X2;X3;X4;X5;X6;X7;X8", "A;B;C;D"),
      sel_coeff = 1, type = c("founder", "founder", NA_character_),
      migrant = FALSE, source_populations = 0L
    )
    fallback_result <- env$build_allele_network(fallback_profiles, 1L, 0L)
    child_parent <- fallback_result$parent_ids[fallback_result$generation == 1L]
    child_type <- fallback_result$type[fallback_result$generation == 1L]
    stopifnot(
      setequal(as.character(unlist(child_parent, use.names = FALSE)), c("0:0:1", "0:0:2")),
      identical(child_type, "mutant")
    )

    check_parent_hierarchy <- function(parent_types, parent_sigs, expected_type, child_source = 0L) {
      profiles <- data.frame(
        sample = c("pop_0_gen_0_genome_1", "pop_0_gen_0_genome_2",
                   "pop_0_gen_1_genome_1"),
        population_id = 0L, generation = c(0L, 0L, 1L), genome_id = c(1L, 2L, 1L),
        mut_sig = c(parent_sigs, "A;B;C"), sel_coeff = 1,
        type = c(parent_types, NA_character_), migrant = FALSE,
        source_populations = c(0L, 0L, child_source)
      )
      result <- env$build_allele_network(profiles, 1L, 0L)
      stopifnot(identical(result$type[result$generation == 1L], expected_type))
    }
    check_parent_hierarchy(
      c("extant-recombinant", "migrant-extant-recombinant"),
      c("A;B;C", "A;B;C;Y"), "extant-recombinant"
    )
    check_parent_hierarchy(
      c("migrant-extant-recombinant", "extant-recombinant"),
      c("A;B;C", "A;B;C;Y"), "extant-recombinant-mutant"
    )
    check_parent_hierarchy(
      c("migrant-extant-recombinant", "extant-recombinant"),
      c("A;B;C", "A;B;C;Y"), "migrant", child_source = 1L
    )
    check_parent_hierarchy(
      c("migrant-recombinant", "extant-recombinant-mutant"),
      c("A;B;C;X", "A;B;C;Y"), "extant-recombinant-mutant"
    )
    check_parent_hierarchy(
      c("migrant-extant-recombinant-mutant", "migrant-extant-recombinant"),
      c("A;B;C", "A;B;C;Y"), "migrant-extant-recombinant-mutant"
    )
    check_parent_hierarchy(
      c("founder", "migrant-recombinant"),
      c("A;B;C", "A;B;C;Y"), "migrant-recombinant-mutant"
    )
  }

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

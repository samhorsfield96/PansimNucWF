library(dplyr)
library(ggplot2)
library(tidyr)
library(ggsci)
library(ggpattern)
library(vcfR)
library(tools)
library(networkD3)
library(htmlwidgets)
library(stringr)

# Usage:
#   Rscript plot_haplotypes_network.R [vcf_file] [gff_dir] [output_prefix] [top_n] [recombination_threshold]
#
# Arguments:
#   vcf_file                – path to VCF/VCF.gz file
#   gff_dir                 – directory containing GFF files
#   output_prefix           – prefix for output files       (default: haplotypes)
#   top_n                   - Number of top-changing haplotypes per type in the
#                             frequency plot. 0 keeps all; composition plots keep all.
#   recombination_threshold - accepted for compatibility; network classification uses
#                             shared alleles rather than this threshold.
#
# Sample names must follow: pop_<N>_gen_<N>_genome_<N>
# If they do not, all samples are assigned population_id=0 and generation=0.
#
# Output: a haplotype summary CSV, four PDFs, an igraph RDS and an interactive HTML network.

args    <- commandArgs(trailingOnly = TRUE)
args    <- args[!grepl("^--", args)]
vcf_file <- if (length(args) >= 1) args[1] else stop("VCF file path required as first argument")
gff_dir <- if (length(args) >= 2) args[2] else "."
outpref  <- if (length(args) >= 3) args[3] else "haplotypes"
top_n    <- if (length(args) >= 4) as.integer(args[4]) else 5L
recombination_threshold <- if (length(args) >= 5) as.numeric(args[5]) else 1.0

# assignment hierachy for parent labels
assignment_hierarchy <- c("extant-recombinant", "extant-recombinant-mutant", 
                          "migrant-extant-recombinant", "migrant-extant-recombinant-mutant",
                          "migrant-recombinant", "migrant-recombinant-mutant",
                          "founder", "mutant", "migrant", "migrant-mutant")

# ── Parse sample names → population_id / generation / genome_id ──────────────

parse_sample_name <- function(nm) {
  m <- regmatches(nm, regexpr("^pop_(\\d+)_gen_(\\d+)_genome_(\\d+)$", nm, perl = TRUE))
  if (length(m) == 0L) return(list(population_id = NA, generation = NA, genome_id = NA))
  parts <- as.integer(strsplit(sub("^pop_", "", m), "_gen_|_genome_")[[1L]])
  list(population_id = parts[1L], generation = parts[2L], genome_id = parts[3L])
}

parse_attrs <- function(attr_str) {
  pairs <- strsplit(attr_str, ";", fixed = TRUE)[[1L]]
  kv    <- strsplit(pairs, "=", fixed = TRUE)
  keys  <- vapply(kv, `[[`, character(1L), 1L)
  vals  <- vapply(kv, function(x) if (length(x) >= 2L) x[[2L]] else NA_character_,
                  character(1L))
  setNames(vals, keys)
}

# read the start of gff files to get selection coefficients for mutations, if available
get_gff_data <- function(gff_dir) {
  gff_files <- list.files(gff_dir, pattern = "\\.gff(\\.gz)?$", full.names = TRUE)
  sel_coeffs <- data.frame(chrom = character(), pos = integer(), sel_coeff = numeric(), stringsAsFactors = FALSE)
  rows <- lapply(gff_files, function(gff_file) {
    # remove all extensions including compression
    base <- file_path_sans_ext(file_path_sans_ext(basename(gff_file)))
    parsed <- parse_sample_name(base)
    con = file(gff_file, "r")
    while(TRUE) {
      line = readLines(con, n = 1)
      if (!startsWith(line, "#")) {
        break
      }
    }
    close(con) 
    
    if (length(line) > 0) {
      f <- strsplit(line, "\t")[[1]]
      a <- parse_attrs(f[9L])
      contig_name  <- f[1L]
      contig_index <- suppressWarnings(
        as.integer(sub("contig_", "", contig_name)) - 1L
      )
      data.frame(
        sample_name = base,
        population = parsed$population_id,
        generation = parsed$generation,
        genome = parsed$genome_id,
        contig_index = contig_index,
        start        = as.integer(f[4L]),   # GFF is 1-based
        end          = as.integer(f[5L]),
        strand       = f[7L],
        element_id   = suppressWarnings(as.integer(a[["element_id"]])),
        feature_type = a[["feature_type"]],
        log_sel_coeff = suppressWarnings(as.numeric(a[["log_genome_selection_coefficient"]])),
        log_sel_prob = suppressWarnings(as.numeric(a[["log_genome_selection_probability"]])),
        stringsAsFactors = FALSE
      )
    }
  })
  bind_rows(Filter(Negate(is.null), rows))
}

# ── Read VCF and build per-genome mutation profiles ───────────────────────────

# make a note of the reference log sel coefficient
reference_log_sel_coeff <- 0.0

genome_profiles_rds <- paste0(outpref, "_genome_profiles.rds")
if (!file.exists(genome_profiles_rds)) {
  message("Reading VCF: ", vcf_file)
  vcf <- read.vcfR(vcf_file, verbose = FALSE)
  gff_data <- get_gff_data(gff_dir)
  
  gt_mat <- extract.gt(vcf, element = "GT", as.numeric = FALSE)
  # Guard against single-variant VCFs which drop the matrix dimension
  if (!is.matrix(gt_mat)) {
    gt_mat <- matrix(gt_mat, nrow = 1L, dimnames = list(NULL, names(gt_mat)))
  }
  
  chrom      <- getCHROM(vcf)
  pos        <- getPOS(vcf)
  alt        <- getALT(vcf)
  mut_tokens <- paste(chrom, pos, alt, sep = ":")
  
  # Any non-ref, non-missing call is treated as carrying the alt allele
  ref_gts <- c("0", "0/0", "0|0")
  has_alt  <- !is.na(gt_mat) & !gt_mat %in% ref_gts
  
  sample_names <- colnames(gt_mat)
  
  n_unparsed <- sum(vapply(sample_names,
                           function(nm) is.na(parse_sample_name(nm)[1]), logical(1L)))
  if (n_unparsed > 0L) {
    message(n_unparsed, " sample name(s) could not be parsed as pop_N_gen_N_genome_N; ",
            "assigning population_id=0, generation=0.")
  }
  
  sample_meta <- do.call(rbind, lapply(seq_along(sample_names), function(i) {
    nm      <- sample_names[i]
    parsed  <- parse_sample_name(nm)
    toks    <- mut_tokens[has_alt[, i]]
    mut_sig <- if (length(toks) == 0L) NA_character_ else paste(sort(toks), collapse = ";")
    if (is.na(parsed[1])) {
      #determine if reference, take this as the reference sel coefficient
      if (is.na(mut_sig))
      {
        log_sel_coeff <- gff_data$log_sel_coeff[gff_data$sample_name == nm]
        population_id = -1
        generation = -1
        reference_log_sel_coeff <<- if (length(log_sel_coeff) > 0) mean(log_sel_coeff) else 0.0
      } else
      {
        log_sel_coeff = 0.0
        population_id = 0L
        generation = 0L
      }
      
      # write output
      data.frame(sample = nm, population_id = 0L, generation = 0L,
                 genome_id = i, mut_sig = mut_sig, log_sel_coeff = if (length(log_sel_coeff) > 0) log_sel_coeff else 0.0,
                 stringsAsFactors = FALSE)
    } else {
      log_sel_coeff <- gff_data$log_sel_coeff[gff_data$sample_name == nm]
      data.frame(sample = nm, population_id = parsed$population_id,
                 generation = parsed$generation, genome_id = parsed$genome_id,
                 mut_sig = mut_sig, log_sel_coeff = if (length(log_sel_coeff) > 0) log_sel_coeff else 0.0,
                 stringsAsFactors = FALSE)
    }
  }))
  
  saveRDS(sample_meta, genome_profiles_rds)
} else {
  sample_meta <- readRDS(genome_profiles_rds)
  reference_coeffs <- sample_meta$log_sel_coeff[sample_meta$generation == 0]
  if (length(reference_coeffs) > 0L) reference_log_sel_coeff <- mean(reference_coeffs)
}

if (nrow(sample_meta) == 0L) stop("No samples found in VCF.")
message(sprintf("Loaded profiles for %d sample(s) across %d generation(s).",
                nrow(sample_meta), length(unique(sample_meta$generation))))

# The reference genome's log selection coefficient is the fixed baseline.
sample_meta$sel_coeff <- exp(sample_meta$log_sel_coeff - reference_log_sel_coeff)

# Edges describe shared observed alternate alleles, not confirmed parentage.
# Exact copies retain their predecessor's type. A single-parent mutant can add
# alleles absent from the previous generation in the same population. Other
# types count incoming candidate predecessors, not confirmed parents.
normalise_profile <- function(sig) {
  if (is.na(sig) || !nzchar(sig)) return("")
  paste(sort(unique(strsplit(sig, ";", fixed = TRUE)[[1L]])), collapse = ";")
}

build_interactive_allele_network <- function(graph) {
  nodes <- igraph::as_data_frame(graph, what = "vertices")
  edges <- igraph::as_data_frame(graph, what = "edges")
  nodes$label <- paste0("P", nodes$population_id, " gen ", nodes$generation,
                        " n=", nodes$count)
  links <- data.frame(
    source = match(edges$from, nodes$name) - 1L,
    target = match(edges$to, nodes$name) - 1L,
    shared_count = edges$n_shared_alleles
  )
  if (anyNA(links$source) || anyNA(links$target)) {
    stop("Network edges refer to unknown nodes.")
  }
  
  # networkD3 warns when node zero has no edges, even though indices are valid.
  widget <- withCallingHandlers(
    networkD3::forceNetwork(
      Links = links, Nodes = nodes, Source = "source", Target = "target",
      Value = "shared_count", NodeID = "label", Nodesize = "count", Group = "type",
      linkColour = if (nrow(links) == 0L) character() else "#666666",
      arrows = TRUE, zoom = TRUE, legend = TRUE, opacity = 0.8
    ),
    warning = function(w) {
      if (identical(conditionMessage(w),
                    "It looks like Source/Target is not zero-indexed. This is required in JavaScript and so your plot may not render.")) {
        invokeRestart("muffleWarning")
      }
    }
  )
  widget$x$nodes$details <- paste0(
    nodes$label, "\nType: ", nodes$type, "\nGenomes: ", nodes$genome_ids,
    "\nOrigin population: ", nodes$origin_population_id,
    "\nMigrant lineage: ", nodes$migrant,
    "\nAlleles: ", ifelse(nzchar(nodes$mut_sig), nodes$mut_sig, "(none)")
  )
  widget$x$links$details <- if (nrow(edges) > 0L) {
    paste0("Shared alleles: ", edges$shared_alleles)
  } else {
    character()
  }
  htmlwidgets::onRender(widget, "
    function(el) {
      d3.select(el).selectAll('.node').append('title')
        .text(function(d) { return d.details; });
      d3.select(el).selectAll('.link').append('title')
        .text(function(d) { return d.details; });
    }
  ")
}

# One database per population: mut_sig -> type assigned in earlier generations
haplotype_dbs <- list()
get_haplotype_db <- function(population_num) {
  key <- as.character(population_num)
  if (is.null(haplotype_dbs[[key]])) haplotype_dbs[[key]] <<- new.env(hash = TRUE)
  haplotype_dbs[[key]]
}

# build allele network for two generations at a time, don't need to over complicate it. Can detect mutations and recombination in generation N based on generation N-1
build_allele_network <- function(sample_meta, generation_num, population_num) {
  # get minimum generation for this population number
  min_gen <- min(sample_meta$generation[sample_meta$population_id == population_num])
  
  # sample metadata for previous and current generation
  subset_sample_meta <- subset(sample_meta, (generation == generation_num | generation == generation_num - 1) & population_id == population_num) 
  
  nodes <- subset_sample_meta %>%
    mutate(mut_sig = mut_sig) %>%
    group_by(population_id, generation, mut_sig, source_populations, migrant, type) %>%
    summarise(
      count = n(),
      genome_ids = paste(sort(paste(population_id, generation, genome_id, sep = ":")), collapse = ","),
      .groups = "drop"
    ) %>%
    arrange(population_id, generation, mut_sig, source_populations, migrant, type) %>%
    mutate(name = paste0("node_", row_number())) %>%
    select(name, everything())
  mutations <- lapply(nodes$mut_sig, function(sig) {
    if (!nzchar(sig)) character(0L) else strsplit(sig, ";", fixed = TRUE)[[1L]]
  })
  
  # build graph, identified where haplotypes in consecutive generations share single allele based on current generation and one previous
  edge_list <- list()
  {
    previous <- which(nodes$generation == generation_num - 1L)
    current <- which(nodes$generation == generation_num)
    
    previous_snps <- unlist(mutations[previous], use.names = FALSE)
    previous_index <- split(rep(previous, lengths(mutations[previous])), previous_snps)
    for (child in current) {
      child_snps <- mutations[[child]]
      candidate_indices <- unique(unlist(previous_index[mutations[[child]]], use.names = FALSE))
      for (parent in candidate_indices) {
        shared <- base::intersect(mutations[[parent]], mutations[[child]])
        
        
        edge_list[[length(edge_list) + 1L]] <- data.frame(
          from = nodes$name[parent],
          to = nodes$name[child],
          shared_alleles = paste(shared, collapse = ";"),
          n_shared_alleles = length(shared),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  
  edges <- if (length(edge_list) > 0L) {
    bind_rows(edge_list)
  } else {
    data.frame(from = character(), to = character(), shared_alleles = character(),
               n_shared_alleles = integer(), stringsAsFactors = FALSE)
  }
  graph <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = nodes)
  
  # classification of types
  haplotype_db <- get_haplotype_db(population_num)
  types <- rep("unresolved", nrow(nodes))
  parent_ids <- rep(NA, nrow(nodes))
  migrant <- rep(FALSE, nrow(nodes))
  for (i in seq_len(nrow(nodes))) {
    if (nodes$generation[i] != generation_num) next

    current_haplotype <- mutations[[i]]
    parents <- as.integer(igraph::neighbors(graph, i, mode = "in"))
    is_migrant <- nodes$population_id[i] != nodes$source_populations[i]

    if (length(current_haplotype) == 0L) {
      types[i] <- "reference"
    } else {
      # identify haplotypes that contribute uniquely to a child, identifying which genomes they are found in
      parent_alleles <- lapply(parents, function(parent) {
        sort(unique(intersect(mutations[[parent]], current_haplotype)))
      })
      
      # group parent haplotypes into groups to remove redundancy
      parent_allele_keys <- vapply(parent_alleles, function(alleles) {
        paste(alleles, collapse = ";")
      }, character(1L))
      unique_parent_keys <- unique(parent_allele_keys)
      unique_parent_alleles <- parent_alleles[match(unique_parent_keys, parent_allele_keys)]
      parent_groups <- match(parent_allele_keys, unique_parent_keys)

      # Find unique contributors among distinct child-overlap haplotypes.
      unique_haplotype_contributors <- vapply(seq_along(unique_parent_alleles), function(j) {
        other_alleles <- unlist(unique_parent_alleles[-j], use.names = FALSE)
        any(!(unique_parent_alleles[[j]] %in% other_alleles))
      }, logical(1L))
      unique_contributors <- unique_haplotype_contributors[parent_groups]
      
      # If no unique contributors, take the parent with the most alleles in common with the child, breaking ties by order.
      if (length(unique_parent_alleles) > 0L && !any(unique_haplotype_contributors)) {
        unique_haplotype_contributors[which.max(lengths(unique_parent_alleles))] <- TRUE
        unique_contributors <- unique_haplotype_contributors[parent_groups]
      }
      
      parent_lineages <- NULL
      parent_types <- NULL
      parent_haplotypes <- NULL
      if (sum(unique_contributors) > 0) {
        parent_ids[i] <- list(nodes$genome_ids[parents[unique_contributors]])
        parent_types <- nodes$type[parents[unique_contributors]]
        parent_lineages <- grepl("migrant", parent_types)
        parent_haplotypes <- mutations[parents[unique_contributors]]
      }
      migrant[i] <- is_migrant || any(parent_lineages)
      
      tmp_type <- if (sum(unique_haplotype_contributors) >= 2L) "recombinant" else "mutant"
      unique_parent_types <- unique(parent_types)
      
      # now assign final type. Logic is
      if (length(current_haplotype) == 0L) {
        # if no mutations -> reference
        types[i] <- "reference"
      } else if (exists(nodes$mut_sig[i], envir = haplotype_db, inherits = FALSE)) {
        # haplotype already labelled in this population -> reuse its label
        types[i] <- get(nodes$mut_sig[i], envir = haplotype_db, inherits = FALSE)
      } else if (nodes$generation[i] == min_gen) {
        # if found at first generation of population split in new population -> founder 
        types[i] <- "founder"
      } else if (is_migrant) {
        # if is_migrant, means it has arisen previously in previous generation -> migrant
        types[i] <- "migrant"

        # need to identify if parent is founder, and it is identical, therefore is still founder
        if (length(parent_types) > 0) {
          # assign label based on hierarchy of parent assignment, based on likelihood to die off over course of simulation
          matching_types <- assignment_hierarchy[vapply(assignment_hierarchy, function(type) {
            any(unique_parent_types == type)
          }, logical(1L))]
          
          # determine what could be names of child
          parent_candidates <- if (length(matching_types) > 0L) {
            which(parent_types == matching_types[1L])
          } else {
            1L
          }
          
          # identify any names of parents that match exactly, if so just reassign if so founder
          identical_parents <- parent_candidates[vapply(parent_haplotypes[parent_candidates], function(haplotype) {
            setequal(current_haplotype, haplotype)
          }, logical(1L))]
          if (length(identical_parents) > 0L) {
            types[i] <- parent_types[identical_parents[1L]]
          } 
        }

      } else if (!is_migrant & tmp_type == "mutant") {
        # if !is_migrant, has one parent which is not migrant -> mutant
        types[i] <- "mutant"

        if (length(parent_types) > 0) {
          # assign label based on hierarchy of parent assignment, based on likelihood to die off over course of simulation
          matching_types <- assignment_hierarchy[vapply(assignment_hierarchy, function(type) {
            any(unique_parent_types == type)
          }, logical(1L))]
          
          # determine what could be names of child
          parent_candidates <- if (length(matching_types) > 0L) {
            which(parent_types == matching_types[1L])
          } else {
            1L
          }
          
          # identify any names of parents that match exactly, if so just reassign
          identical_parents <- parent_candidates[vapply(parent_haplotypes[parent_candidates], function(haplotype) {
            setequal(current_haplotype, haplotype)
          }, logical(1L))]
          if (length(identical_parents) > 0L) {
            types[i] <- parent_types[identical_parents[1L]]
          } else {
            # otherwise add -mutant
            parent_type <- parent_types[parent_candidates[1L]]
            if (grepl("recombinant", parent_type, fixed = TRUE) || grepl("migrant", parent_type, fixed = TRUE)) {
              types[i] <- paste0(str_remove(parent_type, "-mutant"), "-mutant")
            }
          }
        }
      } else if (!is_migrant & tmp_type == "recombinant" & sum(parent_lineages) == 0) {
        # if !is_migrant, and has two or more parents which are not migrants -> extant-recombinant
        types[i] <- "extant-recombinant"
      } else if (!is_migrant & tmp_type == "recombinant" & (sum(parent_lineages) != 0 & sum(parent_lineages) != length(parent_lineages))) {
        # if !is_migrant, has two or more parents, some but not all are migrants -> migrant-extant-recombinant
        types[i] <- "migrant-extant-recombinant"
      } else if (!is_migrant & tmp_type == "recombinant" & (sum(parent_lineages) != 0 & sum(parent_lineages) == length(parent_lineages))) {
        # if !is_migrant, has two or more parents, all of which are migrants -> migrant-recombinant
        types[i] <- "migrant-recombinant"
      }
      if (!exists(nodes$mut_sig[i], envir = haplotype_db, inherits = FALSE)) {
        assign(nodes$mut_sig[i], types[i], envir = haplotype_db)
      }
    }
  }
  igraph::V(graph)$type <- types
  igraph::V(graph)$migrant <- migrant
  igraph::V(graph)$parent_ids <- parent_ids
  
  #TESTING
  # interactive_network <- build_interactive_allele_network(graph)
  # htmlwidgets::saveWidget(interactive_network, file = paste0(outpref, "_allele_network.html"),
  #                         selfcontained = FALSE)
  
  network_haplotypes <- igraph::as_data_frame(graph, what = "vertices")

  sample_meta_current_gen <- subset_sample_meta[
    subset_sample_meta$generation == generation_num, ]
  node_types <- network_haplotypes[, c("population_id", "generation", "mut_sig", "type", "parent_ids", "migrant")]
  sample_meta_current_gen$type <- NULL
  sample_meta_current_gen$parent_ids <- NULL
  sample_meta_current_gen$migrant <- NULL
  sample_meta_current_gen <- merge(
    sample_meta_current_gen, node_types,
    by = c("population_id", "generation", "mut_sig"), all.x = TRUE, sort = FALSE
  )

  sample_rows <- match(sample_meta_current_gen$sample, sample_meta$sample)
  if (!"type" %in% names(sample_meta)) sample_meta$type <- NA_character_
  if (!"parent_ids" %in% names(sample_meta)) sample_meta$parent_ids <- NA_character_
  if (!"migrant" %in% names(sample_meta)) sample_meta$migrant <- NA_character_
  sample_meta$type[sample_rows] <- sample_meta_current_gen$type
  sample_meta$parent_ids[sample_rows] <- sample_meta_current_gen$parent_ids
  sample_meta$migrant[sample_rows] <- sample_meta_current_gen$migrant
  sample_meta
}

# ready sample metadata
sample_meta$mut_sig[is.na(sample_meta$mut_sig)] <- ""
sample_meta$mut_sig <- vapply(sample_meta$mut_sig, normalise_profile, character(1L))
sample_meta$type <- NA
sample_meta$migrant <- FALSE

# determine migrant haplotypes
# Profile origins and edges are inferred from observations, not a pedigree.
origins <- sample_meta %>%
  arrange(generation, population_id) %>%
  group_by(mut_sig) %>%
  slice_head(n = 1L) %>%
  ungroup()
origin_index <- match(sample_meta$mut_sig, origins$mut_sig)
sample_meta$source_populations <- origins$population_id[origin_index]

for (population_id in seq(0, max(unique(sample_meta$population_id)))) {
  min_gen <- min(sample_meta$generation[sample_meta$population_id == population_id])
  max_gen <- max(sample_meta$generation[sample_meta$population_id == population_id])
  for (generation in seq(min_gen, max_gen)) {
    sample_meta <- build_allele_network(sample_meta, generation_num = generation, population_num = population_id)
  }
}

global_profiles <- sample_meta %>%
  arrange(generation, population_id, mut_sig) %>%
  distinct(mut_sig, .keep_all = TRUE) %>%
  mutate(
    prefix = case_when(
      mut_sig == "" ~ "REF",
      grepl("recombinant", type, fixed = TRUE) ~ "R",
      TRUE ~ "M"
    ),
    number = ave(seq_along(prefix), prefix, FUN = seq_along),
    base_haplotype_id = ifelse(prefix == "REF", prefix, paste0(prefix, number))
  ) %>%
  select(mut_sig, base_haplotype_id)
sample_meta <- sample_meta %>%
  left_join(global_profiles, by = "mut_sig") %>%
  mutate(haplotype_id = paste0("P", population_id, base_haplotype_id))
sample_meta$name <- paste(sample_meta$population_id, sample_meta$generation, sample_meta$genome_id, sep = ":")

# get association between genome ids and new labels
node_labels <- setNames(sample_meta$haplotype_id, sample_meta$name)

# create summary file with counts and assigned parental ids
resolve_node_refs <- function(refs, values) {
  if (anyNA(refs)) return(NA_character_)
  refs <- paste0(unlist(refs), collapse = ",")
  ids <- strsplit(refs, ",", fixed = TRUE)[[1L]]
  result <- unique(unname(values[ids]))
  if (anyNA(result)) stop("Haplotype metadata refers to unknown network nodes.")
  paste(result, collapse = ",")
}

hap_data <- sample_meta %>%
  mutate(
    profile_str = ifelse(mut_sig == "", "NA", mut_sig),
    parents = vapply(parent_ids, resolve_node_refs, character(1L), values = node_labels)
  ) %>%
  group_by(population_id, generation, haplotype_id, base_haplotype_id, profile_str,
           type, parents, source_populations) %>%
  summarise(count = n(), sel_coeff = mean(sel_coeff, na.rm = TRUE), .groups = "drop") %>%
  group_by(population_id, generation) %>%
  mutate(freq = count / sum(count)) %>%
  ungroup() %>%
  select(-count)

# write summary
hap_summary <- hap_data %>%
  group_by(population_id, haplotype_id, type, profile_str) %>%
  summarise(
    first_generation = min(generation),
    peak_freq = max(freq),
    mean_sel_coeff = mean(sel_coeff, na.rm = TRUE),
    source_population_id = { v <- source_populations[!is.na(source_populations)]; if (length(v)) v[1L] else NA_character_ },
    parents = { v <- parents[!is.na(parents)]; if (length(v)) v[1L] else NA_character_ },
    .groups = "drop"
  ) %>%
  arrange(population_id, first_generation)
write.csv(hap_summary, paste0(outpref, "_haplotype_summary.csv"), row.names = FALSE)
write.csv(sample_meta %>% select(-parent_ids) %>% arrange(population_id, generation, genome_id), paste0(outpref, "_simulation_summary.csv"), row.names = FALSE)

hap_data <- hap_data %>%
  group_by(population_id) %>%
  complete(generation = unique(generation), haplotype_id = unique(haplotype_id),
           fill = list(freq = 0)) %>%
  group_by(population_id, haplotype_id) %>%
  fill(type, base_haplotype_id, profile_str, sel_coeff, .direction = "downup") %>%
  ungroup()

hap_lines <- hap_data
if (top_n > 0L) {
  top_haps <- hap_data %>%
    arrange(population_id, haplotype_id, generation) %>%
    group_by(population_id, haplotype_id, type) %>%
    summarise(max_val = max(freq), .groups = "drop") %>%
    group_by(population_id, type) %>%
    slice_max(max_val, n = top_n, with_ties = FALSE) %>%
    ungroup()
  hap_lines <- hap_data %>% semi_join(top_haps, by = c("population_id", "haplotype_id"))
}

type_stack_order <- c(
  "reference", "founder", "mutant", "migrant", "migrant-mutant",
  "extant-recombinant", "extant-recombinant-mutant",
  "migrant-extant-recombinant", "migrant-extant-recombinant-mutant",
  "migrant-recombinant", "migrant-recombinant-mutant", "unresolved"
)
hap_id_levels <- hap_data %>%
  distinct(haplotype_id, type) %>%
  mutate(type = factor(type, levels = type_stack_order)) %>%
  arrange(type, haplotype_id) %>%
  distinct(haplotype_id) %>%
  pull(haplotype_id)
hap_data <- hap_data %>% mutate(haplotype_id = factor(haplotype_id, levels = hap_id_levels))
hap_lines <- hap_lines %>% mutate(haplotype_id = factor(haplotype_id, levels = hap_id_levels))
hap_area_data <- hap_data %>%
  group_by(population_id, haplotype_id) %>%
  complete(generation = unique(generation), type = unique(type), fill = list(freq = 0)) %>%
  fill(base_haplotype_id, profile_str, sel_coeff, .direction = "downup") %>%
  ungroup()

type_colour_values <- c(
  reference = "#a6cee3", founder = "#1f78b4", mutant = "#b15928",
  migrant = "#b2df8a", "migrant-mutant" = "#33a02c",
  "extant-recombinant" = "#fb9a99", "extant-recombinant-mutant" = "#e31a1c",
  "migrant-extant-recombinant" = "#fdbf6f",
  "migrant-extant-recombinant-mutant" = "#ff7f00",
  "migrant-recombinant" = "#cab2d6",
  "migrant-recombinant-mutant" = "#6a3d9a", unresolved = "grey70"
)
type_pattern_values <- c(
  reference = "none", founder = "none", mutant = "pch",
  migrant = "circle", "migrant-mutant" = "circle",
  "extant-recombinant" = "crosshatch", "extant-recombinant-mutant" = "crosshatch",
  "migrant-extant-recombinant" = "wave",
  "migrant-extant-recombinant-mutant" = "wave",
  "migrant-recombinant" = "stripe", "migrant-recombinant-mutant" = "stripe",
  unresolved = "none"
)
add_facets <- function(p) {
  if (length(unique(hap_data$population_id)) > 1L) {
    p + facet_grid(population_id ~ ., labeller = as_labeller(function(x) paste0("population_id: ", x)))
  } else {
    p
  }
}
base_theme <- theme_light(base_size = 11) +
  theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"))

p_lines <- ggplot(hap_lines, aes(x = generation, y = freq, colour = type,
                                group = interaction(haplotype_id, population_id))) +
  geom_line(alpha = 0.8) +
  labs(x = "Generation", y = "Haplotype frequency", colour = "Haplotype") +
  scale_y_continuous(limits = c(0, 1)) +
  scale_colour_manual(values = type_colour_values, breaks = type_stack_order, name = "Haplotype") + base_theme
ggsave(paste0(outpref, "_haplotype_freq.pdf"), plot = add_facets(p_lines), width = 8, height = 6)

p_area <- ggplot(hap_area_data, aes(x = generation, y = freq, fill = type,
                                     group = interaction(haplotype_id, type))) +
  geom_area(position = "stack", colour = NA, alpha = 0.8) +
  labs(x = "Generation", y = "Cumulative haplotype frequency", fill = "Haplotype") +
  coord_cartesian(ylim = c(0, 1)) +
  scale_fill_manual(values = type_colour_values, breaks = type_stack_order, name = "Haplotype") + base_theme
ggsave(paste0(outpref, "_haplotype_composition.pdf"), plot = add_facets(p_area), width = 8, height = 6)

p_hap <- ggplot(hap_data, aes(x = generation, y = freq, fill = base_haplotype_id,
                              group = haplotype_id)) +
  geom_area(position = "stack", colour = NA, alpha = 0.8) +
  labs(x = "Generation", y = "Cumulative haplotype frequency", fill = "Haplotype ID") +
  coord_cartesian(ylim = c(0, 1)) + base_theme
ggsave(paste0(outpref, "_per_haplotype_composition.pdf"), plot = add_facets(p_hap), width = 8, height = 6)

p_sel <- ggplot(hap_area_data, aes(x = generation, y = freq, fill = sel_coeff, colour = sel_coeff,
                                   pattern = type, pattern_colour = type,
                                   group = interaction(haplotype_id, type))) +
  geom_area_pattern(position = "stack", colour = NA, alpha = 0.8, pattern_density = 0.35,
                    pattern_spacing = 0.025, pattern_frequency = 10, pattern_shape = 4,
                    pattern_fill = NA) +
  scale_pattern_manual(values = type_pattern_values, breaks = type_stack_order, name = "Haplotype type") +
  scale_pattern_colour_manual(values = setNames(rep("grey30", length(type_pattern_values)),
                                                names(type_pattern_values)),
                              breaks = type_stack_order,
                              name = "Haplotype type") +
  labs(x = "Generation", y = "Cumulative haplotype frequency", fill = "Selection coefficient") +
  coord_cartesian(ylim = c(0, 1)) + base_theme
ggsave(paste0(outpref, "_sel_coeff_composition.pdf"), plot = add_facets(p_sel), width = 8, height = 6)

#TESTING
# network_nodes <- igraph::as_data_frame(allele_network, what = "vertices")
# network_nodes$plot_row <- ave(seq_len(nrow(network_nodes)), network_nodes$generation,
#                               FUN = seq_along)
# network_layout <- cbind(network_nodes$generation, network_nodes$plot_row)
# type_colours <- c(
#   reference = "#3C5488FF", founder = "grey70", mutant = "steelblue",
#   unresolved = "orange",
#   migrant = "purple", `migrant-mutant` = "darkgreen",
#   `extant-recombinant` = "tomato", `extant-recombinant-mutant` = "tomato",
#   `migrant-extant-recombinant` = "brown",
#   `migrant-extant-recombinant-mutant` = "brown",
#   `migrant-recombinant` = "brown", `migrant-recombinant-mutant` = "brown"
# )
#  
# plot(
#   allele_network, layout = network_layout,
#   vertex.color = type_colours[network_nodes$type],
#   vertex.size = 10 + 3 * sqrt(network_nodes$count),
#   vertex.label = paste0("P", network_nodes$population_id, " n=", network_nodes$count),
#   vertex.label.cex = 0.6,
#   edge.arrow.size = 0.3,
#   main = "Shared alternate alleles between consecutive generations"
# )



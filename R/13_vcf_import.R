## =============================================================================
## LDscnR-multi/R/13_vcf_import.R
##
## Build a dataset folder (input/genotypes.rds, map.rds, population.rds and,
## optionally, phenotype.rds, structure_group.rds and perm_fun.R) from an
## individual-level VCF plus a sample table. Written for the RepAdapt data sets
## (rawg####_genus_species_name.vcf.gz + .metadata.tsv), but nothing here is
## RepAdapt-specific.
##
## Needs bcftools on the PATH. Filtering (biallelic SNPs, MAF, missingness,
## optional chromosome subset) is done by bcftools before anything is read into
## R, so the R side only ever holds the markers that pass.
##
## Pool-seq VCFs (*.pool.vcf.gz) hold allele counts per pool, not individual
## genotypes, and cannot be converted this way.
## =============================================================================

## @param vcf Path to a bgzipped VCF. With `chroms`, an index (.tbi/.csi) makes
##   the subset fast; without one the whole file is streamed.
## @param samples data.frame with one row per individual to keep. Needs the
##   columns named by id_col and population_col; phenotype_col (one or more
##   columns; several are written to input/phenotypes.rds) and group_col
##   are optional. Individuals absent from the VCF are dropped with a message.
## @param dataset_dir Folder to create. input/ is written inside it.
## @param chroms Optional character vector of chromosomes to keep.
## @param min_contig_length Optional: keep only contigs at least this long (bp,
##   from the VCF header). Combined with `chroms` when both are given.
## @param maf,max_missing Marker filters (minor allele frequency, fraction of
##   missing genotypes), applied by bcftools after subsetting to `samples`.
## @param max_ind_missing Individuals with a larger fraction of missing
##   genotypes (after marker filtering) are dropped; an individual with no
##   calls at all otherwise makes the GRM undefined.
## @param thin Optional: keep every thin-th marker that passes the filters
##   (seeded, phenotype-blind), for a quick test run.
## @param perm_template If TRUE and a phenotype is given, write the
##   population-level, structure-preserving perm_fun.R used by the examples.
##   Check that it fits the data set's sampling design before a real run.
vcf_to_dataset <- function(vcf, samples, dataset_dir,
                           id_col = "sample_id", population_col = "population",
                           phenotype_col = NULL, group_col = NULL,
                           chroms = NULL, min_contig_length = NULL, maf = 0.05, max_missing = 0.2,
                           max_ind_missing = 0.5, thin = NULL, seed = 1L, perm_template = TRUE,
                           bcftools = Sys.which("bcftools")) {
  if (!nzchar(bcftools)) stop("bcftools not found on the PATH.")
  if (!file.exists(vcf)) stop("VCF not found: ", vcf)
  samples <- as.data.frame(samples)
  for (cl in c(id_col, population_col, phenotype_col, group_col))
    if (!cl %in% names(samples)) stop("samples has no column '", cl, "'.")

  vcf_ids <- system2(bcftools, c("query", "-l", shQuote(vcf)), stdout = TRUE)
  ids <- as.character(samples[[id_col]])
  keep <- ids %in% vcf_ids
  if (!all(keep))
    message(sum(!keep), " of ", length(ids), " samples are not in the VCF and are dropped.")
  samples <- samples[keep, , drop = FALSE]
  ids <- ids[keep]
  if (length(ids) < 10L) stop("Fewer than 10 samples match the VCF.")

  if (!is.null(min_contig_length)) {
    hdr <- system2(bcftools, c("view", "-h", shQuote(vcf)), stdout = TRUE, stderr = FALSE)
    ctg <- regmatches(hdr, regexec("^##contig=<ID=([^,>]+).*length=([0-9]+)", hdr))
    ctg <- do.call(rbind, ctg[lengths(ctg) == 3L])
    long <- ctg[as.numeric(ctg[, 3]) >= min_contig_length, 2]
    chroms <- if (length(chroms)) intersect(chroms, long) else long
    if (!length(chroms)) stop("No contigs of at least ", min_contig_length, " bp.")
    say("Keeping %d contigs >= %g bp.\n", length(chroms), min_contig_length)
  }

  in_dir <- file.path(dataset_dir, "input")
  dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
  id_file <- tempfile(fileext = ".txt")
  on.exit(unlink(id_file), add = TRUE)
  writeLines(ids, id_file)

  ## bcftools: subset samples, recompute AF/F_MISSING on that subset, keep
  ## biallelic SNPs passing MAF and missingness, then print CHROM POS GT...
  ## -r needs an index; -t streams the whole file and needs none.
  has_index <- file.exists(paste0(vcf, ".tbi")) || file.exists(paste0(vcf, ".csi"))
  region <- if (length(chroms))
    c(if (has_index) "-r" else "-t", shQuote(paste(chroms, collapse = ","))) else character()
  filt <- sprintf("MAF>=%g && F_MISSING<=%g", maf, max_missing)
  cmd <- paste(
    shQuote(bcftools), "view", paste(region, collapse = " "), "-S", shQuote(id_file),
    "--force-samples -m2 -M2 -v snps -Ou", shQuote(vcf), "|",
    shQuote(bcftools), "+fill-tags -Ou -- -t MAF,F_MISSING |",
    shQuote(bcftools), "view -i", shQuote(filt), "-Ou |",
    shQuote(bcftools), "query -f '%CHROM\\t%POS[\\t%GT]\\n'")
  say("Reading genotypes: %s\n", basename(vcf))
  gt <- data.table::fread(cmd = cmd, header = FALSE, sep = "\t",
                          colClasses = "character", showProgress = FALSE)
  if (!nrow(gt)) stop("No markers passed the filters.")
  data.table::setnames(gt, c("Chr", "Pos", ids))

  if (!is.null(thin) && thin > 1) {
    set.seed(seed)
    gt <- gt[sort(sample.int(nrow(gt), ceiling(nrow(gt) / thin)))]
  }

  ## GT string -> ALT allele dosage (0/1/2, NA). Handles / and |, and haploid
  ## calls (0, 1 -> 0, 2, so haploid data sets keep the same 0..2 scale).
  codes <- unique(unlist(gt[, ..ids], use.names = FALSE))
  dose <- vapply(codes, function(s) {
    a <- strsplit(s, "[/|]")[[1]]
    if (any(a == ".")) return(NA_real_)
    a <- as.numeric(a != "0")
    if (length(a) == 1L) 2 * a else sum(a)
  }, numeric(1))
  ## gt is markers x individuals; LDscnR wants individuals x markers.
  G <- t(matrix(dose[match(as.matrix(gt[, ..ids]), codes)], nrow = nrow(gt),
                dimnames = list(NULL, ids)))

  ind_miss <- rowMeans(is.na(G))
  drop_ind <- ind_miss > max_ind_missing
  if (any(drop_ind)) {
    message(sum(drop_ind), " individual(s) with > ", 100 * max_ind_missing, "% missing genotypes dropped: ",
            paste(sprintf("%s (%.0f%%)", ids[drop_ind], 100 * ind_miss[drop_ind]), collapse = ", "))
    G <- G[!drop_ind, , drop = FALSE]
    keep_rows <- match(rownames(G), ids)
    samples <- samples[keep_rows, , drop = FALSE]
    ids <- ids[keep_rows]
  }

  map <- data.table::data.table(marker = paste0(gt$Chr, "_", gt$Pos),
                                Chr = gt$Chr, Pos = as.integer(gt$Pos))
  dup <- duplicated(map$marker)
  if (any(dup)) {
    message(sum(dup), " duplicated positions dropped.")
    map <- map[!dup]
    G <- G[, !dup, drop = FALSE]
  }
  colnames(G) <- map$marker

  saveRDS(G, file.path(in_dir, "genotypes.rds"))
  saveRDS(map, file.path(in_dir, "map.rds"))
  pop <- stats::setNames(as.character(samples[[population_col]]), ids)
  saveRDS(pop, file.path(in_dir, "population.rds"))
  if (!is.null(group_col))
    saveRDS(stats::setNames(as.character(samples[[group_col]]), ids),
            file.path(in_dir, "structure_group.rds"))
  if (!is.null(phenotype_col)) {
    ph <- as.data.frame(lapply(samples[phenotype_col], as.numeric), row.names = ids)
    bad <- vapply(ph, anyNA, logical(1))
    if (any(bad)) stop("Phenotype column(s) with NA or non-numeric values: ",
                       paste(phenotype_col[bad], collapse = ", "))
    ## One column: input/phenotype.rds. Several: input/phenotypes.rds, which
    ## run_dataset() analyses once per column (variables/<column>/).
    if (length(phenotype_col) == 1L) saveRDS(stats::setNames(ph[[1]], ids), file.path(in_dir, "phenotype.rds"))
    else saveRDS(ph, file.path(in_dir, "phenotypes.rds"))
    if (perm_template && !file.exists(file.path(in_dir, "perm_fun.R")))
      writeLines(c(
        "## Written by vcf_to_dataset(): population-level permutation within",
        "## structure groups (all populations in one group when structure_group.rds",
        "## is absent). Check that it fits this data set's sampling design.",
        "population <- readRDS(file.path(.dataset_dir, \"input\", \"population.rds\"))",
        "sg_f <- file.path(.dataset_dir, \"input\", \"structure_group.rds\")",
        "structure_group <- if (file.exists(sg_f)) readRDS(sg_f) else",
        "  stats::setNames(rep(\"all\", length(population)), names(population))",
        "perm_fun <- function(b, y) perm_within_groups(y, population, structure_group)"),
        file.path(in_dir, "perm_fun.R"))
  }
  say("Wrote %s: %d individuals, %d markers on %d chromosomes, %.1f%% missing.\n",
      in_dir, nrow(G), ncol(G), data.table::uniqueN(map$Chr), 100 * mean(is.na(G)))
  invisible(list(n = nrow(G), m = ncol(G), map = map))
}

#!/usr/bin/env Rscript
# =============================================================================
# Joint GENESPACE run: all genomes (except sviridisv2) in one working directory.
# Synteny settings left at defaults to match the pairwise runs.
# =============================================================================

library(GENESPACE)
library(parallel)

# ------------------------------- CONFIG --------------------------------------

genomeRepo       <- "/scratch/rawGenomes"
path2mcscanx     <- "/shares/baxter/users/pbhandari/MCScanX"
orthofinder_path <- "/shares/baxter/users/pbhandari/OrthoFinder_source/orthofinder.py"

wd <- "/scratch/genespace_joint_all"

# Same genome IDs / directory names as the pairwise runs (sviridisv2 excluded)
genomes <- c("Sviridisv4", "Sbicolorv5", "Zmays", "Msinensis", "AgerardiHAP2", "Sitalica",
             "Osativa", "Bdistachyon", "HvulgareMorex", "Jascendens",
             "Mtruncatula", "Lculinaris", "Vunguiculata", "GmaxWm82ISU",
             "Ptrichocarpa", "Spurpurea", "Mesculenta", "Egrandis", "Athaliana")

nCores <- 16          # use every core on the instance

dir.create(wd, showWarnings = FALSE, recursive = TRUE)

# fail early if a raw genome folder is missing
missing <- genomes[!dir.exists(file.path(genomeRepo, genomes))]
if (length(missing)) stop("Not found in ", genomeRepo, ": ", paste(missing, collapse = ", "))

t0 <- Sys.time()
message("Joint run: ", length(genomes), " genomes, ", nCores, " cores -> ", wd)

# ------------------------- PARSE (skip if already done) ----------------------

pep_files <- file.path(wd, "peptide", paste0(genomes, ".fa"))
if (!all(file.exists(pep_files))) {
  parse_annotations(
    rawGenomeRepo = genomeRepo,
    genomeDirs    = genomes,
    genomeIDs     = genomes,
    presets       = "phytozome",
    genespaceWd   = wd
  )
} else {
  message("Peptide files already present; skipping parse_annotations")
}

# ------------------------------- INIT ----------------------------------------

gs_args <- list(wd               = wd,
                nCores           = nCores,
                path2mcscanx     = path2mcscanx,
                path2orthofinder = orthofinder_path)

# skip the pairwise dotplots if this GENESPACE version supports it
if ("dotplots" %in% names(formals(init_genespace))) gs_args$dotplots <- "never"

gpar <- do.call(init_genespace, gs_args)
gpar$shellCalls$orthofinder <- orthofinder_path
saveRDS(gpar, file.path(wd, "gpar.rds"))

# -------------------------------- RUN ----------------------------------------

# overwrite = FALSE: a restart reuses finished steps (OrthoFinder, synteny)
out <- run_genespace(gpar, overwrite = FALSE)
saveRDS(out, file.path(wd, "out.rds"))

message("Done in ", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2),
        " h. Blocks: ", file.path(wd, "results", "syntenicBlock_coordinates.csv"))
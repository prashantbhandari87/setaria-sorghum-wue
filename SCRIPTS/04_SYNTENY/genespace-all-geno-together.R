#!/usr/bin/env Rscript


library(GENESPACE)
library(parallel)


genomeRepo       <- "/scratch/rawGenomes"
path2mcscanx     <- "/shares/baxter/users/pbhandari/MCScanX"
orthofinder_path <- "/shares/baxter/users/pbhandari/OrthoFinder_source/orthofinder.py"

wd <- "/scratch/genespace_joint_all"

genomes <- c("Sviridisv4", "Sbicolorv5", "Zmays", "Msinensis", "AgerardiHAP2", "Sitalica",
             "Osativa", "Bdistachyon", "HvulgareMorex", "Jascendens",
             "Mtruncatula", "Lculinaris", "Vunguiculata", "GmaxWm82ISU",
             "Ptrichocarpa", "Spurpurea", "Mesculenta", "Egrandis", "Athaliana")

nCores <- 16          

dir.create(wd, showWarnings = FALSE, recursive = TRUE)

missing <- genomes[!dir.exists(file.path(genomeRepo, genomes))]
if (length(missing)) stop("Not found in ", genomeRepo, ": ", paste(missing, collapse = ", "))

t0 <- Sys.time()
message("Joint run: ", length(genomes), " genomes, ", nCores, " cores -> ", wd)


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


gs_args <- list(wd               = wd,
                nCores           = nCores,
                path2mcscanx     = path2mcscanx,
                path2orthofinder = orthofinder_path)

if ("dotplots" %in% names(formals(init_genespace))) gs_args$dotplots <- "never"

gpar <- do.call(init_genespace, gs_args)
gpar$shellCalls$orthofinder <- orthofinder_path
saveRDS(gpar, file.path(wd, "gpar.rds"))


out <- run_genespace(gpar, overwrite = FALSE)
saveRDS(out, file.path(wd, "out.rds"))

message("Done in ", round(as.numeric(difftime(Sys.time(), t0, units = "hours")), 2),
        " h. Blocks: ", file.path(wd, "results", "syntenicBlock_coordinates.csv"))

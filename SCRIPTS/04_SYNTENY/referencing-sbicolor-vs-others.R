# =============================================================================
# Pairwise GENESPACE: Sorghum vs one other genome at a time.
# Each pair runs in its own working directory under baseWd.
# =============================================================================

library(GENESPACE)
library(parallel)

# ------------------------------- CONFIG --------------------------------------

genomeRepo       <- "/scratch/rawGenomes"
path2mcscanx     <- "/shares/baxter/users/pbhandari/MCScanX"
orthofinder_path <- "/shares/baxter/users/pbhandari/OrthoFinder_source/orthofinder.py"

# Parent directory that will hold one sub-directory per pairwise run.
baseWd <- "/scratch/genespace_pairwise"

# Reference genome (must match the directory / ID used by parse_annotations).
reference <- "Sviridisv4"

# Every genome to compare Sorghum against, one at a time.
# others <- c(
#   "AgerardiHAP2", "Bdistachyon", "GmaxWm82ISU",  "Jascendens",
#   "Mesculenta",   "Mtruncatula", "Ptrichocarpa", "Sitalica",
#   "sviridisv2",   "Vunguiculata","Egrandis",     "HvulgareMorex",
#   "Lculinaris",   "Msinensis",   "Osativa",      "Spurpurea",
#   "Zmays",       "Athaliana","Sbicolorv5"
# )

others <- c("Egrandis",     "HvulgareMorex",
  "Lculinaris",   "Msinensis",   "Osativa",      "Spurpurea",
  "Zmays",       "Athaliana","Sbicolorv5"
)


nCores <- max(1, detectCores() - 1)

dir.create(baseWd, showWarnings = FALSE, recursive = TRUE)

# ------------------------------- RUN LOOP ------------------------------------

for (other in others) {
  
  pairWd <- file.path(baseWd, paste0(reference, "_vs_", other))
  dir.create(pairWd, showWarnings = FALSE, recursive = TRUE)
  
  gsIn <- c(reference, other)
  message("\n==== ", reference, " vs ", other, "  ->  ", pairWd, " ====")
  
  parse_annotations(
    rawGenomeRepo = genomeRepo,
    genomeDirs    = gsIn,
    genomeIDs     = gsIn,
    presets       = "phytozome",
    genespaceWd   = pairWd
  )
  
  gpar <- init_genespace(
    wd               = pairWd,
    nCores           = nCores,
    path2mcscanx     = path2mcscanx,
    path2orthofinder = orthofinder_path
  )
  gpar$shellCalls$orthofinder <- orthofinder_path
  saveRDS(gpar, file.path(pairWd, "gpar.rds"), compress = TRUE)
  
  out <- run_genespace(gpar, overwrite = TRUE)
  saveRDS(out, file.path(pairWd, "out.rds"), compress = TRUE)
}

message("\nAll pairs done. Results under ", baseWd)
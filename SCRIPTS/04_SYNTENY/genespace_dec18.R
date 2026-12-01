library(GENESPACE)
genomeRepo <- "/shares/baxter/users/pbhandari/GENESPACE_DEC18/rawGenomes"
wd <- getwd()
path2mcscanx <- "/shares/baxter/users/pbhandari/MCScanX"

genomes2run <- c("sorghum", "setaria")

parsedPaths <- parse_annotations(
  rawGenomeRepo = genomeRepo,
  genomeDirs = genomes2run,
  genomeIDs = genomes2run,
  presets = "phytozome",
  genespaceWd = wd)

orthofinder_path <- "/shares/baxter/users/pbhandari/OrthoFinder_source/orthofinder.py"

gpar <- init_genespace(
  wd = wd,nCores = 3,
  path2mcscanx = path2mcscanx,
  path2orthofinder = orthofinder_path
)


gpar$shellCalls$orthofinder <- orthofinder_path
saveRDS(gpar,"gpar.rds",compress = TRUE)


out <- run_genespace(gpar,overwrite = TRUE)
saveRDS(out,"out.rds",compress = TRUE)


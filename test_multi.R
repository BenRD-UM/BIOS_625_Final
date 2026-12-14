.libPaths(c("~/R/x86_64-pc-linux-gnu-library/4.6", .libPaths()))
# test version to run quickly for debugging sbatch
args <- commandArgs(trailingOnly = TRUE)
spot_id <- args[1]
output_fp <- args[2]
full_path <- file.path(output_fp, paste0(spot_id, "_test.rds"))

# Need to test writing to output
readRDS("~/625Final/BIOS_625/data/test.rds")


# write the r data structures for the model back to home
saveRDS(fits, file = output_fp)

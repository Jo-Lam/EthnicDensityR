# run_all.R
# Run full ethnic-density network analysis pipeline

start_time <- Sys.time()

message("Running ethnic-density network analysis pipeline.")
message("Start time: ", start_time)

source(file.path("R", "00_setup.R"))
source(file.path("R", "01_import.R"))
source(file.path("R", "02_clean_variables.R"))
source(file.path("R", "03_construct_measures.R"))
source(file.path("R", "04_descriptives.R"))
source(file.path("R", "05_network_models.R"))
source(file.path("R", "06_network_comparisons.R"))
source(file.path("R", "05b_network_models_england.R"))
source(file.path("R", "07_spatial_clustering.R"))
source(file.path("R", "08_spatially_adjusted_network.R"))

source(file.path("scripts", "check_data_quality.R"))

end_time <- Sys.time()

message("Pipeline complete.")
message("End time: ", end_time)
message("Elapsed time: ", round(difftime(end_time, start_time, units = "mins"), 2), " minutes")

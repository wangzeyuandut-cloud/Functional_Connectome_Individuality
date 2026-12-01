source("config.example.R")
source("core.R")
stopifnot(file.exists(fc_file),file.exists(reference_file),nzchar(result_file),
          dir.exists(dirname(result_file)),!file.exists(result_file))
saveRDS(project_fc(readRDS(fc_file),readRDS(reference_file)),result_file)

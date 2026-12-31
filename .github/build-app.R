# Builds the app of run_app() as a website that runs in the browser, with no server. It uses shinylive, i.e., R compiled
# to WebAssembly. Run by the pkgdown workflow, after installing port:
#   Rscript .github/build-app.R <output folder>

output <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(output))

# port is not in the repository of packages for the browser, so shinylive warns that it cannot find it
withCallingHandlers(
  shinylive::export(system.file("apps", "port", package = "port", mustWork = TRUE), output,
                    template_params = list(title = "port: check a reported correlation matrix")),
  warning = function(w) if (grepl("\\bport\\b", conditionMessage(w))) invokeRestart("muffleWarning"))

# port has no compiled code, so the installed package also works in the browser. Add it next to its dependencies.
packages <- file.path(output, "shinylive", "webr", "packages")
file <- paste0("port_", utils::packageVersion("port"), ".tgz")
unlink(file.path(packages, "port"), recursive = TRUE)
dir.create(file.path(packages, "port"))
target <- file.path(normalizePath(file.path(packages, "port")), file)
old <- setwd(dirname(system.file(package = "port")))
utils::tar(target, "port", compression = "gzip", tar = "internal")
setwd(old)

metadata <- readRDS(file.path(packages, "metadata.rds"))
metadata$port$path <- paste0("packages/port/", file)
metadata$port$cached <- TRUE
metadata$port$assets <- list(list(filename = file, url = ""))
saveRDS(metadata, file.path(packages, "metadata.rds"))

absent <- names(metadata)[vapply(metadata, function(package) is.null(package$path), logical(1))]
if (length(absent) > 0) stop("Not available for the browser: ", paste(absent, collapse = ", "))

# Run from the jaspRegression checkout. Restore the analysis and example dependencies.
# jaspTools writes HTML containing Unicode model labels and mathematical symbols.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  Sys.setlocale("LC_CTYPE", ".UTF-8")
if (!identical(Sys.getenv("RENV_PROJECT"), normalizePath(".", winslash = "/")))
  source("renv/activate.R")

local({
  imports <- read.dcf("DESCRIPTION", fields = "Imports")[1]
  packages <- c(trimws(strsplit(imports, ",")[[1]]), "jaspTools", "jaspSyntax", "mice", "mitml")
  renv::restore(packages = packages, prompt = FALSE)
})

# Initialize jaspTools resources once. renv already installed its R dependencies.
if (!jaspTools:::.isSetupComplete())
  jaspTools::setupJaspTools(pathJaspDesktop = NULL, installJaspModules = FALSE,
                            installJaspCorePkgs = FALSE, jaspVersion = "development")

# Install the checkout in this session's library. Another Windows R session
# may already have the project library's jaspRegression DLL open.
local({
  moduleLibrary <- file.path(tempdir(), "jasp-mi-module")
  dir.create(moduleLibrary, showWarnings = FALSE)
  .libPaths(c(moduleLibrary, .libPaths()))
})
library(jaspTools)
jaspTools::setPkgOption("module.dirs", normalizePath("."))
jaspTools::setPkgOption("reinstall.modules", TRUE)
library(mice)

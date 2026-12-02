# Run from the jaspRegression checkout. Restore the analysis and example dependencies.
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

# The syntax runner installs and runs the module in this checkout.
library(jaspTools)
jaspTools::setPkgOption("module.dirs", normalizePath("."))
jaspTools::setPkgOption("reinstall.modules", TRUE)
library(mice)

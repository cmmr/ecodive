if (requireNamespace("tinytest", quietly = TRUE)) {

  local({
    # Attach the namespace
    env_name <- "all_ecodive"
    attach(loadNamespace("ecodive"), name = env_name)

    # Guarantee detachment when this local block finishes or fails
    on.exit(detach(env_name, character.only = TRUE))

    # Two test suites.
    #  - cran/: the CRAN suite. It ships in the package and runs everywhere.
    #    Every exported function runs on a small input and returns a result
    #    of the right class and shape. It compares nothing with stored
    #    results or with references computed by R, whose BLAS/LAPACK and
    #    math library differ between CRAN's machines.
    #  - full/: the full suite, with the stored reference results in
    #    full/expected/. .Rbuildignore keeps it out of the package tarball,
    #    so CRAN never has it. It runs wherever it exists: from a source
    #    checkout, and on GitHub CI, whose workflows delete that
    #    .Rbuildignore line before building.
    test_dir <- if (dir.exists("cran")) "." else "tests"
    cran_dir <- file.path(test_dir, "cran")
    full_dir <- file.path(test_dir, "full")

    # The CRAN suite runs with at most 2 threads, as on CRAN, even off
    # CRAN's machines or without --as-cran (n_cpus() follows this variable).
    old_limit <- Sys.getenv("_R_CHECK_LIMIT_CORES_", NA)
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = "TRUE")
    results <- tinytest::run_test_dir(cran_dir, at_home = FALSE)
    if (is.na(old_limit)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
    else Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_limit)

    print(results)
    passed <- as.logical(results)

    if (dir.exists(full_dir)) {
      source(file = file.path(full_dir, 'helper.r'))
      results <- tinytest::run_test_dir(full_dir, at_home = TRUE)
      print(results)
      passed <- c(passed, as.logical(results))
    }

    if (!all(passed)) {
      stop("One or more tinytest tests failed.")
    }
  })

}

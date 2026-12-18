## Resubmission

This is a resubmission. In this version I have:

* Replaced the relative links to `audit/` and `LICENSE.md` in README.md
  (files excluded from the package) with absolute links to the GitHub
  repository, as requested.

## Submission

qqrtools was first submitted to CRAN as version 0.4.1.

qqrtools estimates quantile-on-quantile regression (Sim and Zhou, 2015)
by kernel-weighted local polynomial quantile regression, with bandwidth
rules, multiplicity-adjusted pointwise inference, a bandwidth sensitivity
analysis, comparison with standard quantile regression, graphics and
export tools.

## Test environments

* Local: Windows 11, R 4.6.2.
* GitHub Actions: macOS (R release), Windows (R release), Ubuntu (R devel,
  release and oldrel-1).

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

## Notes for the reviewers

* Examples, tests and vignettes write files only to `tempdir()`. The
  export functions have no default output path, so nothing is written to
  the user's working directory unless the user names a file.
* Three examples use `\dontrun{}` (in `qqr_heatmap()`, `qqr_contour()`
  and `qqr_plotly()`). They save self-contained HTML widgets and a static
  image, which needs pandoc and the Python package 'kaleido', so they
  cannot run on every check machine. All other examples run.
* The interactive `rgl` example of `Int.plot()` runs only in interactive
  sessions.
* Tests that need the suggested package 'np' are skipped on CRAN because
  of their run time.

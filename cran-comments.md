## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
## Test environments
* Local: Windows 11 x64, R 4.5.2
* win-builder: R-devel (2026-11-17 r90926 ucrt) and R release (4.6.2)
* GitHub Actions: Windows and macOS (R release); Ubuntu (R release, devel, oldrel-1)

## R CMD check results
0 errors | 0 warnings | 1 note

* This is a new submission.

## Notes for reviewers
* Long-running tests and vignette chunks are skipped on CRAN (`skip_on_cran()`
  and the `NOT_CRAN` environment variable). They run in full in our CI.
* Examples that take more than a few seconds are wrapped in `\donttest{}`.
* The package is licensed MIT + file LICENSE. Parts of the algorithm derive from
  the pyReSpect Python implementation (MIT licence, "Copyright (c) 2018 shane5ul");
  the original notice is kept in `inst/LICENSE.note` and `inst/COPYRIGHTS`.
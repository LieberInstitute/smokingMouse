# smokingMouse 1.12.2

SIGNIFICANT USER-VISIBLE CHANGES

* Added Nicholas J. Eagles (@Nick-Eagles) as a contributor (`ctb`). Nick
helps maintain `smokingMouse`.

# smokingMouse 1.12.1

MINOR IMPROVEMENTS

* Updated the GitHub Actions workflow with `biocthis::use_bioc_github_action()`
from `biocthis` version 1.25.24, keeping the lines specific to `smokingMouse`.
* Added the R-universe GitHub Actions workflow with
`biocthis::use_bioc_runiverse_action()`. It runs the same build, check, and
`BiocCheck` steps that R-universe runs for Bioconductor packages. The `README`
now has two R-universe badges: one for the Bioconductor R-universe checks at
<https://bioc.r-universe.dev/smokingMouse> and one for the results of this workflow.
* The `URL` field of `DESCRIPTION` and `_pkgdown.yml` now include the URL of
the documentation website, as `pkgdown::check_pkgdown()` requires.
* The GitHub Actions workflow of the `RELEASE_3_24` branch checks the package
with Bioconductor 3.24.
* These changes were backported from `smokingMouse` versions 1.13.1 to 1.13.3
in Bioconductor devel.

BUG FIXES

* The vignette and the metadata test no longer fail when the suggested
packages `AnnotationHubData` and `ExperimentHubData` are not installed. These
packages are currently not available in Bioconductor devel, which made the
vignette fail to build in the GitHub Actions checks. The vignette now cites
them only when they are installed, and the test is skipped without
`AnnotationHubData`.
* Added `SummarizedExperiment` to Suggests, since the vignette loads it. It
used to be installed through `AnnotationHubData`, which is not available in
Bioconductor devel, so the vignette failed to build without it.

# smokingMouse 0.99.0

NEW FEATURES

* Get access to the smoking-nicotine-mouse LIBD project data. Check [here](https://github.com/LieberInstitute/smoking-nicotine-mouse/) for the code and data generation.

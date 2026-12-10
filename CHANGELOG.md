# Changelog

All notable changes to XenoPanel are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow [Semantic Versioning](https://semver.org/).
A patch release fixes a bug without changing results, a minor release adds a feature or changes a default in a
way that can change results, a major release changes the configuration format or the input layout.

## [Unreleased]

- CI: current GitHub Actions versions (checkout 7, upload-artifact 7).

## [1.1.0] - 2026-12-10

Archived at Zenodo, DOI 10.5281/zenodo.25065227.

### Added
- `validation/check_crossreactivity_fit.R`: held-out check of how well the two-arm cross-reactivity model reproduces the dilution-series mixtures, with a table, a figure and a summary paragraph.
- `codemeta.json` (CodeMeta 3.0) describing the software for Software Heritage and other aggregators; citation block, structured data and canonical link on the documentation site.
- `.zenodo.json` so that every GitHub release is archived on Zenodo with the full title, description, keywords, related identifiers, references and community; descriptive title in `CITATION.cff` to match the Zenodo record.
- XenoPanel is now an installable R package: `DESCRIPTION`, `NAMESPACE` and help pages were added, the
  pipeline moved into `xenopanel_run(cfg_path)` (`R/pipeline.R`), and `run.R` is a thin wrapper around it.
  Install with `remotes::install_github("SpencerFrangou/XenoPanel")` and run with
  `XenoPanel::xenopanel_run("my_config.yaml")`. CI builds and checks the package on Linux.
- `Rscript run.R --version`; the version is printed in the run banner and written, with the run time, the
  configuration path and its checksum and the enabled modules, at the top of `sessionInfo.txt` in every output
  folder.
- GitHub Actions workflow that installs the R dependencies, generates the synthetic example, runs the
  pipeline and the recovery test on Linux, macOS and Windows, exercises the Python plotting layer, and
  repeats monthly against current CRAN and Bioconductor releases.
- `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, issue templates, `docs/statement_of_need.md`.

### Changed
- CI: actions/checkout v5 and actions/setup-python v6 (Node 24 runners); Dependabot configured for monthly GitHub Actions updates.

### Fixed
- The run banner and the Python plotting script still said "DriverMap toolkit" after the rename to XenoPanel.
- `have()` reported an installed package that failed to load (igraph without the GLPK system library on
  Linux) as "not installed"; it now prints the loader's message so the cause is visible in the run log.

## [1.0.0] - 2026-10-29

First public release: cross-reactivity estimation and exclusion mask from a dilution series; QC, TMM
normalization and edgeR quasi-likelihood differential expression with TREAT; heritable/environmental
decomposition over three states; transcriptome diversity, network entropy (SCENT, CCAT), singscore, PROGENy
and CollecTRI activity; YAML configuration; synthetic example with recovery test; optional Python plotting
layer; GitHub Pages site. Archived at Zenodo, DOI 10.5281/zenodo.23768221.

[Unreleased]: https://github.com/SpencerFrangou/XenoPanel/compare/v1.1.0...HEAD
[1.1.0]: https://github.com/SpencerFrangou/XenoPanel/releases/tag/v1.1.0
[1.0.0]: https://github.com/SpencerFrangou/XenoPanel/releases/tag/v1.0.0

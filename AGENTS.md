# Repository Guidelines

## Project Structure & Module Organization

This repository is the source of the `som` R package. R functions and S3 methods live in `R/` (`som.R`); package metadata and exported symbols are defined in `DESCRIPTION` and `NAMESPACE`. Native C++ implementation and headers are in `src/`, including the bundled TNT matrix headers. Help pages are maintained as Rd files in `man/`, and the compressed yeast example data is in `data/`. `Changes` records the package history. There is currently no separate test directory.

## Build, Test, and Development Commands

Use the R package tools from the repository root:

- `R CMD build .` creates a source package archive for distribution.
- `R CMD check som_*.tar.gz` checks package metadata, documentation, compilation, installation, and examples.
- `R CMD INSTALL .` installs the working tree locally for interactive development.

Run `R CMD check` after changes to R code, C++ code, documentation, or package metadata. The package includes no dedicated test framework; add regression coverage through package checks and runnable examples, or introduce tests under `tests/` when appropriate.

## Coding Style & Naming Conventions

Follow the existing base R style: indent R code with two spaces, use `<-` for assignment, and keep public function names and argument spelling consistent with the exported API. Document user-facing functions and arguments in the corresponding `man/*.Rd` pages. Native code is C++; preserve the established header and naming conventions, and keep changes compatible with R's package compilation flow. Avoid unrelated reformatting of this older codebase.

## Testing Guidelines

For behavior changes, include a reproducible example or a test under `tests/` that exercises the affected function, and run `R CMD check`. Cover both successful inputs and relevant validation errors. For changes to native routines, ensure the package compiles and the affected R-level entry points execute.

## Commit & Pull Request Guidelines

The available checkout does not expose readable Git history, so no repository-specific commit convention could be confirmed. Use a short imperative commit subject that names the change. Pull requests should explain the user-visible effect, list validation performed (including the exact `R CMD` command), link any related issue, and note changes to exported functions, documentation, or compatibility.

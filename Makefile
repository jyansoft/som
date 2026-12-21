PKG_NAME := $(shell sed -n 's/^Package: *//p' DESCRIPTION)
PKG_VERSION := $(shell sed -n 's/^Version: *//p' DESCRIPTION)
PKG_TARBALL := $(PKG_NAME)_$(PKG_VERSION).tar.gz

.PHONY: help document test build check check-local install clean

help:
	@printf '%s\n' \
	  'document   Regenerate Rd files and NAMESPACE with roxygen2' \
	  'test       Run the testthat suite in the working tree' \
	  'build      Document and build the source package' \
	  'check      Build and run R CMD check --as-cran' \
	  'check-local Build and run R CMD check without incoming CRAN checks' \
	  'install    Build and install the source package locally' \
	  'clean      Remove generated archives, check output, and native objects'

document:
	Rscript -e 'roxygen2::roxygenise()'

test:
	Rscript -e 'testthat::test_local()'

build: document
	R CMD build --no-build-vignettes .

check: build
	R CMD check --as-cran $(PKG_TARBALL)

check-local: build
	R CMD check --no-manual $(PKG_TARBALL)

install: build
	R CMD INSTALL $(PKG_TARBALL)

clean:
	rm -rf $(PKG_NAME).Rcheck
	rm -f $(PKG_NAME)_*.tar.gz src/*.o src/*.so

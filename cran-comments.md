## Test environments

- Ubuntu 26.04.1 LTS, R 4.6.2, aarch64

## R CMD check results

- `R CMD check --as-cran som_0.4-0.tar.gz`: Status OK with 2 NOTEs and no
  errors or warnings.
- The first NOTE reports the maintainer change from Jun Yan's former UConn
  address to his current address.
- The second NOTE reports non-portable compiler flags supplied by the local
  aarch64 R toolchain (`-mbranch-protection=standard` and
  `-mno-omit-leaf-frame-pointer`).

## Maintainer email change

The package's previous maintainer address, `jyan@stat.uconn.edu`, is no longer
active. The maintainer address is now `jun.yan@uconn.edu`. Confirmation from the
previous address is not possible because that mailbox no longer works.

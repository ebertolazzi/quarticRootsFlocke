# Getting started

`quarticRootsFlocke` computes the roots of real-coefficient polynomials:
Flocke's solvers for degree 2, 3 and 4, and Jenkins-Traub for any degree.

- [GitHub repository](https://github.com/ebertolazzi/quarticRootsFlocke)
- [Releases](https://github.com/ebertolazzi/quarticRootsFlocke/releases)

## Build and install

Requires **CMake ≥ 3.28** and a **C++20** compiler. The Boost headers are
needed only for the optional high-precision `HQ` solvers.

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # configure
cmake --build build                              # build
ctest --test-dir build --output-on-failure       # run the test suite
cmake --install build                            # install (into ./lib by default)
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install into ./lib
rake test    # build the tests and run CTest
```
:::

::::

### CMake options

| option | default | meaning |
|---|---|---|
| `QRF_ENABLE_TESTS` | `ON` (top level) | build the executables in `src_tests/` |
| `QRF_BUILD_SHARED` | `OFF` | also build a shared library |
| `QRF_INSTALL_LOCAL` | `ON` | install into `./lib` instead of the system prefix |
| `QRF_ENABLE_ARBITRARY_PRECISION` | `OFF` | enable the Boost-based `HQ` solvers |
| `QRF_BUILD_FAT` | `ON` on Apple (top level) | build universal binaries |
| `QRF_GIT_VERSION` | `ON` | take the project version from the Git tags |

## Use it from another CMake project

`FetchContent` downloads and builds the library as part of your project.
When embedded this way the tests are not built and the Apple universal build
is not forced, so the parent project's settings are kept; any `QRF_*` option
can still be set before `FetchContent_MakeAvailable`.

```cmake
include( FetchContent )
FetchContent_Declare(
  quarticRootsFlocke
  GIT_REPOSITORY https://github.com/ebertolazzi/quarticRootsFlocke.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
FetchContent_MakeAvailable( quarticRootsFlocke )

add_executable( my_app main.cc )
target_link_libraries( my_app PRIVATE quarticRootsFlocke::quarticRootsFlocke )
```

`quarticRootsFlocke::quarticRootsFlocke` is the shared library when
`QRF_BUILD_SHARED=ON`, the static one otherwise. `add_subdirectory()` on a
local checkout works the same way.

## C++ usage

Include the single header `PolynomialRoots.hh`.

### Degree 2, 3, 4

```cpp
#include "PolynomialRoots.hh"
#include <iostream>

using namespace PolynomialRoots;

int main() {
  Quartic q4( 1, 0, -5, 0, 4 );      // x^4 - 5x^2 + 4 = (x^2-1)(x^2-4)

  q4.info( std::cout );              // human readable report

  for ( int i = 0; i < q4.num_roots(); ++i ) {
    auto z = q4.root( i );
    std::cout << z.real() << " + I*" << z.imag() << '\n';
  }
  std::cout << "backward error: " << q4.backward_error() << '\n';
}
```

`Quadratic q2(a,b,c)` and `Cubic q3(a,b,c,d)` work the same way.

### Any degree: Jenkins-Traub

```cpp
double coeffs[] = { 8, -8, 16, -16, 8, -8 };  // highest degree first
double zeror[5], zeroi[5];
int    degree = 5;

RootsError err = jenkins_traub_roots( coeffs, degree, zeror, zeroi );
if ( err != RootsError::SUCCESS )
  std::cerr << "failed: " << to_string( err ) << '\n';
```

The {doc}`tutorial <doxygen/html/index>` covers reading the roots, multiple
roots, the accuracy measures and the precision backends.

## References

- **N. Flocke**,
  *Algorithm 954: An Accurate and Efficient Cubic and Quartic Equation Solver
  for Physical Applications*, ACM TOMS, 41(4), 2015.

- **M. A. Jenkins and J. F. Traub**,
  *A Three-Stage Algorithm for Real Polynomials Using Quadratic Iteration*,
  SIAM Journal on Numerical Analysis, 7(4), 1970.

- **J. H. Wilkinson**,
  *Rounding Errors in Algebraic Processes*, Prentice Hall, 1963.

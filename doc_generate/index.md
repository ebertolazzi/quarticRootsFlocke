# quarticRootsFlocke

```{image} ../logo.png
:alt: quarticRootsFlocke
:class: spl-logo dark-light
:align: center
:width: 420px
```

<p class="spl-tagline">
Accurate roots of real polynomials: Flocke's quadratic, cubic and quartic
solvers in C++20, plus Jenkins-Traub for higher degrees.
</p>

**quarticRootsFlocke** is a C++ port of Norbert Flocke's cubic/quartic solver
(ACM TOMS Algorithm 954) for real-coefficient polynomials up to degree 4, with a
real Jenkins-Traub implementation for higher degrees. Every solver reports the
real and complex roots, their multiplicity, and the relative backward error;
optional `HQ` solvers run the same algorithms in 100-digit arithmetic through
Boost.Multiprecision.

```cpp
#include "PolynomialRoots.hh"
using namespace PolynomialRoots;

Quartic q4( 1, -10, 35, -50, 24 );   // (x-1)(x-2)(x-3)(x-4)

double r[4];
int    nr = q4.get_real_roots( r );  // 4 real roots, ascending
double be = q4.backward_error();     // relative backward error
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build and install the library, run the tests, first examples.
:::

:::{grid-item-card} {octicon}`mortar-board;1.5em;sd-mr-1` Tutorial
:link: doxygen/html/index
:link-type: doc

The solvers, reading the roots, multiple roots, accuracy and the precision
backends.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

Every class and function of namespace `PolynomialRoots`, generated from the
header comments.
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi, University of Trento.
:::

::::

## Build in one minute

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install into ./lib
rake test    # build the tests and run CTest
rake doc     # build this documentation
```
:::

:::{tab-item} FetchContent
```cmake
include( FetchContent )
FetchContent_Declare(
  quarticRootsFlocke
  GIT_REPOSITORY https://github.com/ebertolazzi/quarticRootsFlocke.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
FetchContent_MakeAvailable( quarticRootsFlocke )

target_link_libraries( my_app PRIVATE quarticRootsFlocke::quarticRootsFlocke )
```
:::

::::

Requires CMake ≥ 3.28 and a C++20 compiler; Boost headers only for the optional
`HQ` solvers. The source code is on
[GitHub](https://github.com/ebertolazzi/quarticRootsFlocke); see the
[README](https://github.com/ebertolazzi/quarticRootsFlocke#readme) for all the
CMake options.

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
Author <author>
License <LICENSE>
```

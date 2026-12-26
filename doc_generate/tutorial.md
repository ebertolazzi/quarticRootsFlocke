# quarticRootsFlocke tutorial

`quarticRootsFlocke` computes the roots of real-coefficient polynomials. The public header is `PolynomialRoots.hh`; everything lives in namespace `PolynomialRoots`.

## Solvers

```cpp
#include "PolynomialRoots.hh"
#include <iostream>

using namespace PolynomialRoots;

double coeffs[] = { 8, -8, 16, -16, 8, -8 };
double zeror[5], zeroi[5];
int    degree = 5;

RootsError err = jenkins_traub_roots( coeffs, degree, zeror, zeroi );
if ( err != RootsError::SUCCESS ) {
  std::cerr << "failed: " << to_string(err) << '\n';
} else {
  for ( int i = 0; i < degree; ++i )
    std::cout << zeror[i] << " + I*" << zeroi[i] << '\n';
}
```

`roots()` is kept as a thin wrapper returning the same codes as plain integers.

For the specialized low-degree solvers:

```cpp
Quadratic q2(a,b,c);
Cubic     q3(a,b,c,d);
Quartic   q4(a,b,c,d,e);

q4.info( std::cout );          // human readable report
bool   ok = q4.check();        // silent quality check
double be = q4.backward_error();
```

### Reading the roots

Every solver stores its roots in a flat set of real components; the complex
pairs are reconstructed on demand:

```cpp
int n = q4.num_roots();              // real + complex
int r = q4.num_real_roots();
int c = q4.num_complex_roots();

for ( int i = 0; i < n; ++i ) {
  auto z = q4.root(i);               // complex_type, throws if i is out of range
  std::cout << z.real() << " + I*" << z.imag() << '\n';
}

double rr[4];
int nr = q4.get_real_roots( rr );    // only the real ones, ascending
nr = q4.get_positive_roots( rr );
nr = q4.get_negative_roots( rr );
nr = q4.get_roots_in_range( lo, hi, rr );
nr = q4.get_roots_in_open_range( lo, hi, rr );
```

Note that `real_root0()` / `real_root1()` return the *stored components*: when
the roots are a conjugate pair they are the real and the imaginary part of that
pair, not two real roots. Use `root(i)` or `get_real_roots()` when in doubt.

Non-finite coefficients and out-of-range root indices throw `std::runtime_error`.

### Multiple roots

```cpp
int m  = q4.root_multiplicity(i);     // multiplicity of the i-th root
int mx = q4.max_root_multiplicity();
bool d = q4.double_root();            // a root of multiplicity exactly 2
bool t = q4.triple_root();
bool f = q4.quadruple_root();         // Quartic only
```

In floating point two roots are "the same root" when no perturbation of the
last bits of the coefficients can tell them apart, so the test cannot be an
exact comparison nor a fixed tolerance. The library applies the classical
characterization of a root of multiplicity `m` at `c`, namely
`p(c) = p'(c) = ... = p^(m-1)(c) = 0`, and compares each of those Taylor
coefficients with the one of the polynomial built from the *absolute values* of
the coefficients, scaled by the unit roundoff:

```
|p^(j)(c)/j!|  <=  K * eps * A_j(|c|),    j = 0 ... m-1
```

Both sides come from the same Horner shift, so the criterion needs no
assumption on the magnitude of the roots and adapts by itself to the scalar
type: `machine_eps<T_real>()` is the only precision-dependent quantity, which is
why the very same code resolves roots `1e-10` apart with `QuarticHQ` while
`Quartic` reports them as a double root.

`is_multiple_root()` exposes the test and `multiple_root_separation()` the
companion estimate of how far such roots spread,
`(eps * S(c) / (|p^(m)(c)|/m!))^(1/m)` — the familiar rule that a double root
keeps half the significant digits and a triple root a third of them. The safety
factor is `multiple_root_safety_factor`; with its default value of 64, measured
over 100000 random polynomials spanning six decades of scale, every exact
multiple root of the tested families is recognized (worst case 99.5%) and no
multiplicity is reported for roots separated by more than `1e-5` in relative
terms. The band around `sqrt(eps)` is intrinsically ambiguous and no algorithm
can do better there.

### Accuracy

`check()` and `backward_error()` measure the **relative backward error**

```
|p(r)| / sum_k |a_k| |r|^(n-k)
```

rather than the bare residual `|p(r)|`, which grows with the magnitude of the
root and of the coefficients and is therefore meaningless as an absolute
quality threshold.

## Precision backends

The library is built around `double` by default:

- `Quadratic`, `Cubic`, `Quartic` - the standard `double` solvers
- `QuadraticHQ`, `CubicHQ`, `QuarticHQ` - the optional high-quality solvers

The `HQ` classes are the same class templates instantiated on
`boost::multiprecision::cpp_bin_float_100` (exposed as
`PolynomialRoots::quad_real`). They are compiled **only** when the project is
configured with `-DQRF_ENABLE_ARBITRARY_PRECISION=ON` *and* the Boost headers
are found; in that case the macro `POLYNOMIAL_ROOTS_HAS_MULTIPRECISION` is
defined to 1 for the library and for every consumer of the CMake target.

Boost is resolved, in order, from a local `../boost` checkout, from
`find_package(Boost)`, from `BOOST_ROOT` / `BOOST_INCLUDEDIR`, and finally from
the usual Homebrew prefixes (see `cmake/ResolveBoostMultiprecision.cmake`).

The Jenkins-Traub entry point is `double` only.


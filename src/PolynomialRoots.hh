/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2014                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#ifndef POLYNOMIAL_ROOTS_HH
#define POLYNOMIAL_ROOTS_HH

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iosfwd>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

//!
//! Implementation of Flocke algorithm for roots
//! of 3rd and 4th degree polynomials.
//!
//! There are 3 classed for 2nd, 3rd and 4th degree polynomial.
//! An experimental translation to C++ of a C implementation of
//! Jenkins--Traub algorithm is available.
//!
//! **References**
//!
//! - **N.Flocke**
//!   Algorithm 954: An Accurate and Efficient Cubic and Quartic
//!   Equation Solver for Physical Applications
//!   ACM TOMS, vol 41, n.4, 2015
//!
//! - **M.A. Jenkins and J.F.Traub**
//!   A Three-Stage Algorithm for Real Polynomials Using Quadratic Iteration
//!   SIAM Journal on Numerical Analysis
//!   Vol. 7, No.4 (Dec., 1970), pp.545-566
//!

#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
#include <boost/math/special_functions/cbrt.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#endif

namespace PolynomialRoots
{

  //! Scalar type used by the standard-precision API.
  using real_type = double;
  //! Integer type used for degrees, counts and indices.
  using integer = int;
  //! Output stream type used by diagnostic methods.
  using ostream_type = std::basic_ostream<char>;
  //! Input stream type reserved for formatted input helpers.
  using istream_type = std::basic_istream<char>;

  //! Maximum degree accepted by the Jenkins-Traub entry point.
  inline constexpr integer max_degree{ 100 };

  //! \deprecated Use `max_degree`.
  [[deprecated( "use max_degree" )]] inline constexpr integer MAXDEGREE{ max_degree };

  //!
  //! Error codes returned by `jenkins_traub_roots()` (and by its `roots()` alias).
  //!
  enum class RootsError : int
  {
    SUCCESS          = 0,   //!< all the roots have been computed
    DEGREE_TOO_SMALL = -1,  //!< `Degree < 1`
    LEADING_ZERO     = -2,  //!< the leading coefficient is zero
    DEGREE_TOO_LARGE = -3,  //!< `Degree > max_degree`
    NO_CONVERGENCE   = -4   //!< the shift strategy did not converge
  };

  //! Convert a `RootsError` to its integer representation.
  //!
  //! \param[in] e  error code
  //! \return       integer value of \p e
  inline constexpr int to_int( RootsError const e )
  { return static_cast<int>( e ); }

  //! Return a human readable description of a `RootsError` value.
  //!
  //! \param[in] e  error code
  //! \return       null-terminated description of \p e
  [[nodiscard]] char const * to_string( RootsError e );

  //! Implementation helpers, not part of the public API.
  namespace detail
  {
    //! Append the remaining \p text, which contains no more `{}` markers, to \p out.
    //!
    //! \param[in,out] out   stream receiving the message
    //! \param[in]     text  trailing text of the format string
    inline void append_message( std::ostringstream & out, std::string_view text ) { out << text; }

    //! Append \p text to \p out replacing the first `{}` marker with \p value.
    //!
    //! The remaining arguments are used recursively for the following markers.
    //! When no marker is left the text is written unchanged.
    //!
    //! \param[in,out] out    stream receiving the message
    //! \param[in]     text   format string with `{}` markers
    //! \param[in]     value  value written in place of the first marker
    //! \param[in]     args   values for the following markers
    template <typename T, typename... Args>
    void append_message( std::ostringstream & out, std::string_view text, T && value, Args &&... args )
    {
      std::size_t const marker{ text.find( "{}" ) };
      if ( marker == std::string_view::npos )
      {
        out << text;
        return;
      }
      out << text.substr( 0, marker ) << std::forward<T>( value );
      append_message( out, text.substr( marker + 2 ), std::forward<Args>( args )... );
    }
  }  // namespace detail

  //!
  //! Lightweight assertion helper used by the solvers to validate inputs.
  //!
  //! Throws `std::runtime_error` when \p cond is false.
  //!
  //! \param[in] cond  condition that must hold
  //! \param[in] fmt   format string used to build the diagnostic message, `{}` marks an argument
  //! \param[in] args  arguments interpolated in \p fmt
  //!
  template <typename... Args> inline void root_assert( bool cond, std::string_view fmt, Args &&... args )
  {
    if ( !cond )
    {
      std::ostringstream message;
      detail::append_message( message, fmt, std::forward<Args>( args )... );
      throw std::runtime_error( message.str() );
    }
  }

#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! High-precision scalar type used when multiprecision support is enabled.
  using quad_real = boost::multiprecision::cpp_bin_float_100;
#endif

}  // namespace PolynomialRoots

#include "PolynomialRoots-complex.hxx"

namespace PolynomialRoots
{
  using std::isfinite;

  //!
  //! Return the machine epsilon associated with the scalar type.
  //!
  //! The primary template works for every type modelling `std::numeric_limits`;
  //! `real_type` and `quad_real` are specialized in the library.
  //!
  //! \return machine epsilon of \p T_real
  //!
  template <typename T_real> T_real machine_eps()
  { return std::numeric_limits<T_real>::epsilon(); }

  //!
  //! Return the default relative tolerance used by `check()` to accept a root.
  //!
  //! The primary template returns a type-dependent multiple of the machine
  //! epsilon; `real_type` and `quad_real` are specialized in the library.
  //!
  //! \return default residual tolerance for \p T_real
  //!
  template <typename T_real> T_real residual_tolerance()
  { return T_real( 1000 ) * machine_eps<T_real>(); }

  //! Machine epsilon for `real_type`.
  //! \return machine epsilon of `real_type`
  template <> real_type machine_eps<real_type>();
  //! Default residual tolerance for `real_type`.
  //! \return default residual tolerance of `real_type`
  template <> real_type residual_tolerance<real_type>();
#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Machine epsilon for `quad_real`.
  //! \return machine epsilon of `quad_real`
  template <> quad_real machine_eps<quad_real>();
  //! Default residual tolerance for `quad_real`.
  //! \return default residual tolerance of `quad_real`
  template <> quad_real residual_tolerance<quad_real>();
#endif

  //! \deprecated Use `machine_eps()`.
  //!
  //! \return machine epsilon of \p T_real
  template <typename T_real> [[deprecated( "use machine_eps" )]] T_real machepsiT()
  { return machine_eps<T_real>(); }

  //! \deprecated Use `residual_tolerance()`.
  //!
  //! \return default residual tolerance for \p T_real
  template <typename T_real> [[deprecated( "use residual_tolerance" )]] T_real toleranceT()
  { return residual_tolerance<T_real>(); }

  //! Evaluate a real polynomial at a real point with a numerically stable scheme.
  //!
  //! \param[in] op      polynomial coefficients in descending powers, `op[0..Degree]`
  //! \param[in] Degree  polynomial degree, must be `>= 0`
  //! \param[in] x       evaluation point
  //! \return            value of the polynomial at \p x
  template <typename T_real> T_real eval_poly( T_real const op[], integer Degree, T_real const & x );

  //! Evaluate a real polynomial and its first derivative at a real point.
  //!
  //! \param[in]  op      polynomial coefficients in descending powers, `op[0..Degree]`
  //! \param[in]  Degree  polynomial degree, must be `>= 0`
  //! \param[in]  x       evaluation point
  //! \param[out] p       polynomial value at \p x
  //! \param[out] dp      derivative value at \p x
  template <typename T_real>
  void eval_poly_Dpoly( T_real const op[], integer Degree, T_real const & x, T_real & p, T_real & dp );

  //! Apply one Newton update to a real polynomial root estimate.
  //!
  //! \param[in]     op      polynomial coefficients in descending powers, `op[0..Degree]`
  //! \param[in]     Degree  polynomial degree, must be `>= 1`
  //! \param[in,out] x       current estimate, overwritten with the updated value
  //! \return                `true` when the step was applied, `false` when the
  //!                        derivative vanishes and \p x is left unchanged
  template <typename T_real> bool Newton_step( T_real const op[], integer Degree, T_real & x );

  //! Evaluate a real polynomial at a complex point.
  //!
  //! \param[in] op      polynomial coefficients in descending powers, `op[0..Degree]`
  //! \param[in] Degree  polynomial degree, must be `>= 0`
  //! \param[in] x       complex evaluation point
  //! \return            value of the polynomial at \p x
  template <typename T_real, typename T_complex>
  T_complex eval_poly_complex( T_real const op[], integer Degree, T_complex const & x );

  //!
  //! Safety factor of the multiple-root test.
  //!
  //! The test below compares quantities that should vanish with what a relative
  //! perturbation of the coefficients of size \f$ \varepsilon \f$ can produce,
  //! so a constant is needed to absorb the error accumulated while computing the
  //! roots.  Measured over 100000 random polynomials spanning six decades of
  //! scale, the value 64 recognizes the exact multiple roots of every family
  //! tested (worst case 99.5%) and reports no multiplicity at all for roots
  //! separated by more than \f$ 10^{-5} \f$ in relative terms:
  //!
  //! | factor | detection | false positives at 1e-6 | at 1e-5 |
  //! |--------|-----------|-------------------------|---------|
  //! |      8 |   97.1%   |          0.2%           |   0.0%  |
  //! |     64 |   99.5%   |          4.3%           |   0.0%  |
  //! |    256 |   99.9%   |         54%             |   0.0%  |
  //!
  //! The band around \f$ \sqrt{\varepsilon} \f$ is intrinsically ambiguous: two
  //! roots that close cannot be told apart from a double root by any algorithm,
  //! because a perturbation of the last bits of the coefficients merges them.
  //!
  inline constexpr integer multiple_root_safety_factor{ 64 };

  //!
  //! Does \p op have, within rounding, a root of multiplicity \p multiplicity
  //! at \p centre?
  //!
  //! A root of multiplicity \f$ m \f$ at \f$ c \f$ is characterised by
  //! \f$ p(c)=p'(c)=\cdots=p^{(m-1)}(c)=0 \f$.  In floating point those
  //! derivatives are never exactly zero, so each of them is compared with what a
  //! relative perturbation \f$ \varepsilon \f$ of the coefficients would produce
  //! in it:
  //!
  //! \f[ \left|\frac{p^{(j)}(c)}{j!}\right| \le K\,\varepsilon\,A_j(|c|),
  //!     \qquad j = 0,\dots,m-1 \f]
  //!
  //! where \f$ A_j \f$ is the same Taylor coefficient of the polynomial built
  //! with the absolute values of the coefficients.  Both sides are computed by
  //! the same Horner shift, so the test is dimensionally consistent, free of any
  //! assumption on the magnitude of the roots, and automatically correct for
  //! every scalar type: `machine_eps<T_real>()` is the only precision-dependent
  //! quantity involved.
  //!
  //! \param[in] op            polynomial coefficients in descending powers
  //! \param[in] Degree        polynomial degree, `1 <= Degree <= 7`
  //! \param[in] multiplicity  multiplicity under test, `2 <= multiplicity <= Degree`
  //! \param[in] centre        point to be tested
  //! \return                  `true` when the condition above holds
  //!
  template <typename T_real, typename T_complex>
  bool is_multiple_root( T_real const op[], integer Degree, integer multiplicity, T_complex const & centre );

  //!
  //! Spread of a root of multiplicity \p multiplicity of \p op located at
  //! \p centre, that is the accuracy such a root can be computed with.
  //!
  //! Perturbing the coefficients by a relative amount \f$ \varepsilon \f$ changes
  //! the polynomial near \f$ c \f$ by \f$ \varepsilon S(c) \f$ with
  //! \f$ S(c)=\sum_j |a_j||c|^{n-j} \f$, while locally
  //! \f$ p(x)\simeq \frac{p^{(m)}(c)}{m!}(x-c)^m \f$.  Equating the two gives
  //!
  //! \f[ \delta \simeq \left( \frac{\varepsilon\,S(c)}{|p^{(m)}(c)|/m!} \right)^{1/m} \f]
  //!
  //! which is the familiar rule that a double root carries about half the
  //! significant digits and a triple root about a third of them.  It is reported
  //! for the caller that needs a tolerance of its own; the library decides the
  //! multiplicity with `is_multiple_root()`, a test that does not degrade when
  //! \f$ p^{(m)}(c) \f$ happens to vanish for unrelated reasons.
  //!
  //! \param[in] op            polynomial coefficients in descending powers
  //! \param[in] Degree        polynomial degree, `1 <= Degree <= 7`
  //! \param[in] multiplicity  multiplicity of the root, `>= 2`
  //! \param[in] centre        location of the root
  //! \return                  the expected spread, 0 when not applicable
  //!
  template <typename T_real, typename T_complex>
  T_real multiple_root_separation( T_real const op[], integer Degree, integer multiplicity, T_complex const & centre );

  //!
  //! Multiplicity of each computed root, as resolvable in the working precision.
  //!
  //! The roots are grouped top down, the largest group of mutually compatible
  //! roots first: the four roots of \f$ (x-r)^4 \f$ spread over
  //! \f$ \varepsilon^{1/4} \f$, far beyond what is admissible for a double root,
  //! so a bottom-up merge would never reach multiplicity 4.
  //!
  //! \param[in]  op     polynomial coefficients in descending powers
  //! \param[in]  Degree polynomial degree
  //! \param[in]  roots  the computed roots
  //! \param[in]  n      number of roots, `<= 4`
  //! \param[out] mult   multiplicity of `roots[i]`, filled for `i < n`
  //!
  template <typename T_real, typename T_complex>
  void root_multiplicities( T_real const op[], integer Degree, T_complex const roots[], integer n, integer mult[] );

  //!
  //! Relative backward error of \p x seen as a root of the polynomial \p op.
  //!
  //! The quantity returned is
  //! \f[ \frac{|p(x)|}{\sum_k |op_k|\,|x|^{n-k}} \f]
  //! which, unlike the bare residual \f$ |p(x)| \f$, does not grow with the
  //! magnitude of the root and is therefore a meaningful accuracy indicator
  //! for both tiny and huge roots.
  //!
  //! \param[in] op      polynomial coefficients in descending powers, `op[0..Degree]`
  //! \param[in] Degree  polynomial degree, must be `>= 0`
  //! \param[in] x       point to be tested
  //! \return            the relative backward error, `0` for the null polynomial
  //!
  template <typename T_real, typename T_complex>
  T_real root_backward_error( T_real const op[], integer Degree, T_complex const & x );

  //!
  //! Find the roots of a generic real polynomial with the Jenkins-Traub method.
  //!
  //! The polynomial is \f$ op[0] x^n + op[1] x^{n-1} + \cdots + op[n] \f$ with
  //! \f$ n = \f$ \p Degree.  On success the \p Degree roots are stored in
  //! \p zeror / \p zeroi; both arrays must be able to hold \p Degree values.
  //!
  //! \param[in]  op     the coefficients of the polynomial, `op[0..Degree]`
  //! \param[in]  Degree degree of the polynomial, `1 <= Degree <= max_degree`
  //! \param[out] zeror  real part of the roots
  //! \param[out] zeroi  imaginary part of the roots
  //!
  //! \return `RootsError::SUCCESS` or the code describing the failure
  //!
  [[nodiscard]] RootsError jenkins_traub_roots(
    real_type const * op,
    integer           Degree,
    real_type *       zeror,
    real_type *       zeroi );

  //!
  //! Backward compatible wrapper of `jenkins_traub_roots()` returning a plain
  //! integer error code (see `RootsError`).
  //!
  //! \param[in]  op     the coefficients of the polynomial, `op[0..Degree]`
  //! \param[in]  Degree degree of the polynomial, `1 <= Degree <= max_degree`
  //! \param[out] zeror  real part of the roots
  //! \param[out] zeroi  imaginary part of the roots
  //!
  //! \return 0 on success, a negative `RootsError` code otherwise
  //!
  [[nodiscard]] inline int roots( real_type const * op, integer const Degree, real_type * zeror, real_type * zeroi )
  { return to_int( jenkins_traub_roots( op, Degree, zeror, zeroi ) ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  /*\
   |    ___                  _           _   _
   |   / _ \ _   _  __ _  __| |_ __ __ _| |_(_) ___
   |  | | | | | | |/ _` |/ _` | '__/ _` | __| |/ __|
   |  | |_| | |_| | (_| | (_| | | | (_| | |_| | (__
   |   \__\_\\__,_|\__,_|\__,_|_|  \__,_|\__|_|\___|
   |
   |  A * x^2 + B * x + C
  \*/
  //! Quadratic polynomial class
  //!
  //! **Constructor**
  //!
  //! ```{cpp}
  //!   double a = 1;
  //!   double b = 2;
  //!   double c = 3;
  //!   Quadratic q(a,b,c); // build an solve `a x^2 + b x + c = 0`
  //!
  //!   Quadratic q;
  //!   q.setup(a,b,c); // build an solve `a x^2 + b x + c = 0`
  //! ```
  //!
  //! **Get kind of solution**
  //!
  //! ```{cpp}
  //!   int  nroots            = q.num_roots();
  //!   bool has_complex_root  = q.complex_root();
  //!   bool has_a_double_root = q.double_root();
  //! ```
  //!
  //! **Get real roots**
  //!
  //! ```{cpp}
  //!   double r_min = 0;
  //!   double r_max = 2;
  //!   double r[2];
  //!   int nroots;
  //!   nroots = p.getRealRoots( r );
  //!   nroots = p.getPositiveRoots( r );
  //!   nroots = p.getNegativeRoots( r );
  //!   nroots = p.getRootsInRange( r_min, r_max, r );
  //!   nroots = p.getRootsInOpenRange( r_min, r_max, r );
  //! ```
  //!
  //! **Get roots**
  //!
  //! ```{cpp}
  //!   real_type    r0 = p.real_root0();
  //!   real_type    r1 = p.real_root1();
  //!   real_complex r0 = p.root0();
  //!   real_complex r1 = p.root1();
  //!
  //!   real_complex r;
  //!   double re, im;
  //!   p.getRoot0( re, im );
  //!   p.getRoot0( r );
  //!   p.getRoot1( re, im );
  //!   p.getRoot1( r );
  //! ```
  //!
  //! **Evaluate polynomial**
  //!
  //! ```{cpp}
  //!   {double or complex} v, x;
  //!   v = p.eval( x );
  //!
  //!   p.eval( x, p, dp );
  //! ```
  //!
  //! **Information**
  //!
  //! ```{cpp}
  //!   p.info( cout );
  //!   bool ok = p.check( cout );
  //! ```
  //!
  template <typename T_real, typename T_complex> class QuadraticT
  {
    T_real  m_ABC[3]{ 0, 0, 0 };
    T_real  m_r0   = 0;
    T_real  m_r1   = 0;
    integer m_nrts = 0;
    bool    m_cplx = false;
    void    find_roots();

    //!
    //! Multiplicity of every computed root.  Evaluated on demand rather than
    //! stored: the solvers are used in inner loops where most callers never ask
    //! for it, and computing it eagerly costs more than finding the roots.
    //!
    //! \param[out] mult  multiplicities, `mult[i]` refers to `root(i)`
    //! \return           number of entries written
    //!
    integer multiplicities( integer mult[] ) const
    {
      integer const n{ m_nrts };
      T_complex     r[2];
      for ( integer i{ 0 }; i < n; ++i ) r[i] = root( i );
      root_multiplicities<T_real, T_complex>( m_ABC, 2, r, n, mult );
      return n;
    }

    bool has_multiplicity( integer const m ) const
    {
      integer       mult[2];
      integer const n{ multiplicities( mult ) };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] == m ) return true;
      return false;
    }

  public:
    //! Scalar type of the coefficients and of the real roots.
    using value_type   = T_real;
    //! Complex type used for the roots.
    using complex_type = T_complex;

    //! Build an empty quadratic solver instance.
    QuadraticT() = default;

    //!
    //! Build the object that store the roots
    //! of the quadratic polynomial
    //!
    //! \f[ q(x) = a x^2 + b x + c \f]
    //!
    //! \param[in] a leading coefficient of \f$ q(x) \f$
    //! \param[in] b coefficient of \f$ x \f$
    //! \param[in] c coefficient of \f$ x^0 \f$
    //!
    QuadraticT( T_real const & a, T_real const & b, T_real const & c )
    {
      m_ABC[0] = a;
      m_ABC[1] = b;
      m_ABC[2] = c;
      // find roots only on finite values
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ),
        "QuadraticT( a={}, b={}, c={} ) arguments must be finite!",
        a,
        b,
        c );
      find_roots();
    }

    //!
    //! Setup the object that store the roots of the quadratic polynomial
    //!
    //! \f[ q(x) = a x^2 + b x + c \f]
    //!
    //! \param[in] a leading coefficient of \f$ q(x) \f$
    //! \param[in] b coefficient of \f$ x \f$
    //! \param[in] c coefficient of \f$ x^0 \f$
    //!
    void setup( T_real const & a, T_real const & b, T_real const & c )
    {
      m_ABC[0] = a;
      m_ABC[1] = b;
      m_ABC[2] = c;
      // find roots only on finite values
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ),
        "QuadraticT::setup( a={}, b={}, c={} ) arguments must be finite!",
        a,
        b,
        c );
      find_roots();
    }

    //!
    //! Return the number of computed roots of
    //!
    //! \f[ q(x) = a x^2 + b x + c \f]
    //!
    //! Normally return 2 but if e.g. \f$ a = 0 \f$
    //! return 1 or less depending on the values of \f$ a, b, c \f$
    //!
    //! \return number of computed roots
    //!
    integer num_roots() const { return m_nrts; }

    //! \deprecated Use `num_roots()`.
    //!
    //! \return number of computed roots
    [[deprecated( "use num_roots" )]] integer numRoots() const { return m_nrts; }

    //!
    //! Number of real roots, 0, 1 or 2.
    //!
    //! \return number of real roots
    //!
    integer num_real_roots() const { return m_cplx ? 0 : m_nrts; }

    //!
    //! Number of complex roots, 0 or 2.
    //!
    //! \return number of complex roots
    //!
    integer num_complex_roots() const { return m_cplx ? m_nrts : 0; }

    //!
    //! true if roots are complex conjugated
    //!
    //! \return `true` when the roots include a complex conjugate pair
    //!
    bool complex_root() const { return m_cplx; }

    //! \deprecated Use `complex_root()`.
    //!
    //! \return `true` when the roots include a complex conjugate pair
    [[deprecated( "use complex_root" )]] bool complexRoot() const { return m_cplx; }

    //!
    //! true if \f$ p(x) = a x^2 + b x + c = (x-r)^2 \f$
    //!
    //! The two computed roots are declared equal when their separation is below
    //! `multiple_root_separation()`, which is the resolution limit of the
    //! working precision: an exact comparison would miss every double root
    //! whose coefficients are not exactly representable.
    //!
    //! \return `true` when a root of multiplicity exactly 2 exists
    //!
    bool double_root() const { return has_multiplicity( 2 ); }

    //! \deprecated Use `double_root()`.
    //!
    //! \return `true` when a root of multiplicity exactly 2 exists
    [[deprecated( "use double_root" )]] bool doubleRoot() const { return double_root(); }

    //!
    //! Multiplicity of the \p i-th root, as resolvable in the working precision.
    //!
    //! \param[in] i root index in `[0,num_roots()-1]`
    //! \return multiplicity of the \p i-th root
    //!
    integer root_multiplicity( integer const i ) const
    {
      root_assert(
        i >= 0 && i < m_nrts,
        "QuadraticT::root_multiplicity( i={} ): index out of range [0,{}]",
        i,
        m_nrts - 1 );
      integer mult[2];
      (void) multiplicities( mult );
      return mult[i];
    }

    //!
    //! Largest multiplicity among the computed roots, 0 when there is none.
    //!
    //! \return largest root multiplicity
    //!
    integer max_root_multiplicity() const
    {
      integer       mult[2];
      integer const n{ multiplicities( mult ) };
      integer       m{ 0 };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] > m ) m = mult[i];
      return m;
    }

    //!
    //! Get the real roots
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots, 0, 1 or 2
    //!
    integer get_real_roots( T_real r[] ) const;

    //! \deprecated Use `get_real_roots()`.
    //!
    //! \param[out] r  array filled with the real roots
    //! \return number of real roots written to \p r
    [[deprecated( "use get_real_roots" )]] integer getRealRoots( T_real r[] ) const { return get_real_roots( r ); }

    //!
    //! Get positive real roots
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of positive real roots, 0, 1 or 2
    //!
    integer get_positive_roots( T_real r[] ) const;

    //! \deprecated Use `get_positive_roots()`.
    //!
    //! \param[out] r  array filled with the positive real roots
    //! \return number of positive real roots written to \p r
    [[deprecated( "use get_positive_roots" )]] integer getPositiveRoots( T_real r[] ) const
    { return get_positive_roots( r ); }

    //!
    //! Get negative real roots
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of negative real roots, 0, 1 or 2
    //!
    integer get_negative_roots( T_real r[] ) const;

    //! \deprecated Use `get_negative_roots()`.
    //!
    //! \param[out] r  array filled with the negative real roots
    //! \return number of negative real roots written to \p r
    [[deprecated( "use get_negative_roots" )]] integer getNegativeRoots( T_real r[] ) const
    { return get_negative_roots( r ); }

    //!
    //! Get real roots in a closed range
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the range \f$ [a,b] \f$
    //!
    integer get_roots_in_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ [a,b] \f$ written to \p r
    [[deprecated( "use get_roots_in_range" )]] integer getRootsInRange( T_real const & a, T_real const & b, T_real r[] )
      const
    { return get_roots_in_range( a, b, r ); }

    //!
    //! Get real roots in an open range
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the open range \f$ (a,b) \f$
    //!
    integer get_roots_in_open_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_open_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ (a,b) \f$ written to \p r
    [[deprecated( "use get_roots_in_open_range" )]] integer getRootsInOpenRange(
      T_real const & a,
      T_real const & b,
      T_real         r[] ) const
    { return get_roots_in_open_range( a, b, r ); }

    //!
    //! Return the first stored real component.
    //!
    //! When the polynomial has a complex conjugate pair, this is the common
    //! real part of the pair returned by `root0()` and `root1()`.
    //!
    //! \return first stored real component
    //!
    T_real real_root0() const { return m_r0; }

    //! Return the second stored real component.
    //!
    //! When the polynomial has a complex conjugate pair, this is the positive
    //! imaginary part paired with `real_root0()`. Otherwise it is the second
    //! real root.
    //!
    //! \return second stored real component
    T_real real_root1() const { return m_r1; }

    //! Return the first root as a complex value.
    //!
    //! \return first root
    T_complex root0() const { return m_cplx ? T_complex( m_r0, m_r1 ) : T_complex( m_r0, 0 ); }

    //! Return the second root as a complex value.
    //!
    //! \return second root
    T_complex root1() const { return m_cplx ? T_complex( m_r0, -m_r1 ) : T_complex( m_r1, 0 ); }

    //!
    //! Get the first root (complex or real)
    //!
    //! \param[out] re the first complex root, real part
    //! \param[out] im the first complex root, imaginary part
    //!
    void get_root0( T_real & re, T_real & im ) const
    {
      if ( m_cplx )
      {
        re = m_r0;
        im = m_r1;
      }
      else
      {
        re = m_r0;
        im = 0;
      }
    }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] re  real part of the first root
    //! \param[out] im  imaginary part of the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_real & re, T_real & im ) const { return get_root0( re, im ); }

    //!
    //! Get the first root (complex or real)
    //!
    //! \param[out] r the first complex root
    //!
    void get_root0( T_complex & r ) const { r = m_cplx ? T_complex( m_r0, m_r1 ) : T_complex( m_r0, 0 ); }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] r  the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_complex & r ) const { return get_root0( r ); }

    //!
    //! Get the second root (complex or real)
    //!
    //! \param[out] re the second complex root, real part
    //! \param[out] im the second complex root, imaginary part
    //!
    void get_root1( T_real & re, T_real & im ) const
    {
      if ( m_cplx )
      {
        re = m_r0;
        im = -m_r1;
      }
      else
      {
        re = m_r1;
        im = 0;
      }
    }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] re  real part of the second root
    //! \param[out] im  imaginary part of the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_real & re, T_real & im ) const { return get_root1( re, im ); }

    //!
    //! Get the second root (complex or real)
    //!
    //! \param[out] r the second complex root
    //!
    void get_root1( T_complex & r ) const { r = m_cplx ? T_complex( m_r0, -m_r1 ) : T_complex( m_r1, 0 ); }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] r  the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_complex & r ) const { return get_root1( r ); }

    //! Return the \p i-th root as a complex value.
    //!
    //! \param[in] i root index in `[0,1]`
    //! \return      requested root, or zero for an invalid index
    T_complex root( integer const i ) const
    {
      switch ( i )
      {
        case 0: return root0();
        case 1: return root1();
        default: break;
      }
      root_assert( false, "QuadraticT::root( i={} ): index out of range [0,1]", i );
      return T_complex( 0, 0 );
    }

    //! Store the \p i-th root in split real/imaginary form.
    //!
    //! Throws `std::runtime_error` when \p i is outside `[0,1]`.
    //!
    //! \param[in]  i   root index in `[0,1]`
    //! \param[out] re  real part of the selected root
    //! \param[out] im  imaginary part of the selected root
    void get_root( integer const i, T_real & re, T_real & im ) const
    {
      switch ( i )
      {
        case 0: return get_root0( re, im );
        case 1: return get_root1( re, im );
        default: break;
      }
      root_assert( false, "QuadraticT::get_root( i={} ): index out of range [0,1]", i );
    }

    //!
    //! Evaluate the quadratic polynomial at a real point.
    //!
    //! \param[in] x  value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    //!
    T_real eval( T_real const & x ) const { return eval_poly<T_real>( m_ABC, 2, x ); }

    //! Evaluate the quadratic polynomial at a complex point.
    //!
    //! \param[in] x  complex value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    T_complex eval( T_complex const & x ) const { return eval_poly_complex<T_real, T_complex>( m_ABC, 2, x ); }

    //!
    //! Evaluate the polynomial with its derivative
    //!
    //! \param[in]  x   value where compute \f$ p(x) \f$
    //! \param[out] p   value \f$ p(x) \f$
    //! \param[out] dp  value \f$ p'(x) \f$
    //!
    void eval( T_real const & x, T_real & p, T_real & dp ) const { eval_poly_Dpoly<T_real>( m_ABC, 2, x, p, dp ); }

    //!
    //! Print info of the roots of the polynomial.
    //!
    //! \param[out] s  stream where the report is written
    //!
    void info( ostream_type & s ) const;

    //!
    //! Maximum relative backward error over the computed roots.
    //!
    //! \return 0 when no root has been computed
    //!
    [[nodiscard]] T_real backward_error() const;

    //!
    //! Check tolerance and quality of the computed roots, printing a report.
    //!
    //! \param[out] s  stream where the report is written
    //! \return `true` when every computed root has a relative backward error below `residual_tolerance<T_real>()`
    //!
    [[nodiscard]] bool check( ostream_type & s ) const;

    //!
    //! Silent version of `check()`: `true` when every computed root has a
    //! relative backward error below `residual_tolerance<T_real>()`.
    //!
    //! \return `true` when all the computed roots pass the check
    //!
    [[nodiscard]] bool check() const { return backward_error() <= residual_tolerance<T_real>(); }
  };

  //! Quadratic solver in standard precision (`real_type`).
  using Quadratic = QuadraticT<real_type, real_complex>;
#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Quadratic solver in high precision (`quad_real`).
  using QuadraticHQ = QuadraticT<quad_real, quad_complex>;
#endif

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  /*\
   |    ____      _     _
   |   / ___|   _| |__ (_) ___
   |  | |  | | | | '_ \| |/ __|
   |  | |__| |_| | |_) | | (__
   |   \____\__,_|_.__/|_|\___|
   |
   |  A * x^3 + B * x^2 + C * x + D
  \*/
  //! Cubic polynomial class
  //!
  //! **Constructor**
  //!
  //! ```{cpp}
  //!   double a = 1;
  //!   double b = 2;
  //!   double c = 3;
  //!   double d = 3;
  //!   Cubic p(a,b,c,d); // build an solve a x^3 + b x^2 + c x + d = 0
  //!
  //!   Cubic p;
  //!   p.setup(a,b,c,d); // build an solve a x^3 + b x^2 + c x + d = 0
  //! ```
  //!
  //! **Get kind of solution**
  //!
  //! ```{cpp}
  //!   int  nroots = p.num_roots();
  //!   bool has_complex_root  = p.complex_root();
  //!   bool has_a_double_root = p.double_root();
  //!   bool has_a_triple_root = p.triple_root();
  //! ```
  //!
  //! **Get real roots**
  //!
  //! ```{cpp}
  //!   double r_min = 0;
  //!   double r_max = 2;
  //!   double r[3];
  //!   int nroots;
  //!   nroots = p.getRealRoots( r );
  //!   nroots = p.getPositiveRoots( r );
  //!   nroots = p.getNegativeRoots( r );
  //!   nroots = p.getRootsInRange( r_min, r_max, r );
  //!   nroots = p.getRootsInOpenRange( r_min, r_max, r );
  //! ```
  //!
  //! **Get roots**
  //!
  //! ```{cpp}
  //!   real_type    r0 = p.real_root0();
  //!   real_type    r1 = p.real_root1();
  //!   real_type    r2 = p.real_root2();
  //!   real_complex r0 = p.root0();
  //!   real_complex r1 = p.root1();
  //!   real_complex r2 = p.root2();
  //!
  //!   real_complex r;
  //!   real_type    re, im;
  //!   p.getRoot0( re, im );
  //!   p.getRoot0( r );
  //!   p.getRoot1( re, im );
  //!   p.getRoot1( r );
  //!   p.getRoot2( re, im );
  //!   p.getRoot2( r );
  //! ```
  //!
  //! **Evaluate polynomial**
  //!
  //! ```{cpp}
  //!   {double or complex} v, x;
  //!   v = p.eval( x );
  //!
  //!   p.eval( x, p, dp );
  //! ```
  //!
  //! **Information**
  //!
  //! ```{cpp}
  //!   p.info( cout );
  //!   bool ok = p.check( cout );
  //! ```
  //!
  template <typename T_real, typename T_complex> class CubicT
  {
    T_real  m_ABCD[4]{ 0, 0, 0, 0 };
    T_real  m_r0   = 0;
    T_real  m_r1   = 0;
    T_real  m_r2   = 0;
    integer m_nrts = 0;
    integer m_iter = 0;
    bool    m_cplx = false;  // complex root
    void    find_roots();

    //!
    //! Multiplicity of every computed root.  Evaluated on demand rather than
    //! stored: the solvers are used in inner loops where most callers never ask
    //! for it, and computing it eagerly costs more than finding the roots.
    //!
    //! \param[out] mult  multiplicities, `mult[i]` refers to `root(i)`
    //! \return           number of entries written
    //!
    integer multiplicities( integer mult[] ) const
    {
      integer const n{ m_nrts };
      T_complex     r[3];
      for ( integer i{ 0 }; i < n; ++i ) r[i] = root( i );
      root_multiplicities<T_real, T_complex>( m_ABCD, 3, r, n, mult );
      return n;
    }

    bool has_multiplicity( integer const m ) const
    {
      integer       mult[3];
      integer const n{ multiplicities( mult ) };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] == m ) return true;
      return false;
    }

  public:
    //! Scalar type of the coefficients and of the real roots.
    using value_type   = T_real;
    //! Complex type used for the roots.
    using complex_type = T_complex;

    //!
    //! Build an empty instance of Cubic polynomial solver
    //!
    //! Build an empty cubic solver instance.
    CubicT() = default;

    //!
    //! Build the instance of the calss and compute the roots of cubic polynomial
    //! \f$ a x^3 + b x^2 + c x + d \f$
    //!
    //! \param[in] a coefficient of \f$ x^3 \f$
    //! \param[in] b coefficient of \f$ x^2 \f$
    //! \param[in] c coefficient of \f$ x   \f$
    //! \param[in] d coefficient of \f$ x^0 \f$
    //!
    CubicT( T_real const & a, T_real const & b, T_real const & c, T_real const & d )
    {
      m_ABCD[0] = a;
      m_ABCD[1] = b;
      m_ABCD[2] = c;
      m_ABCD[3] = d;
      // find roots only on finite values
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ) && isfinite( d ),
        "CubicT( a={}, b={}, c={}, d={} ) arguments must be finite!",
        a,
        b,
        c,
        d );
      find_roots();
    }

    //!
    //! Compute the roots of cubic polynomial
    //! \f$ a x^3 + b x^2 + c x + d \f$
    //!
    //! \param[in] a coefficient of \f$ x^3 \f$
    //! \param[in] b coefficient of \f$ x^2 \f$
    //! \param[in] c coefficient of \f$ x   \f$
    //! \param[in] d coefficient of \f$ x^0 \f$
    //!
    void setup( T_real const & a, T_real const & b, T_real const & c, T_real const & d )
    {
      m_ABCD[0] = a;
      m_ABCD[1] = b;
      m_ABCD[2] = c;
      m_ABCD[3] = d;
      m_nrts    = 0;
      m_iter    = 0;
      m_cplx    = false;  // complex root
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ) && isfinite( d ),
        "CubicT::setup( a={}, b={}, c={}, d={} ) arguments must be finite!",
        a,
        b,
        c,
        d );
      find_roots();
    }

    //!
    //! Number of found roots.
    //!
    //! \return number of computed roots
    //!
    integer num_roots() const { return m_nrts; }

    //! \deprecated Use `num_roots()`.
    //!
    //! \return number of computed roots
    [[deprecated( "use num_roots" )]] integer numRoots() const { return m_nrts; }

    //!
    //! Number of real roots, 0, 1, 2 or 3.
    //!
    //! \return number of real roots
    //!
    integer num_real_roots() const { return m_cplx ? m_nrts - 2 : m_nrts; }

    //!
    //! Number of complex roots, 0 or 2.
    //!
    //! \return number of complex roots
    //!
    integer num_complex_roots() const { return m_cplx ? 2 : 0; }

    //!
    //! Has complex roots?
    //!
    //! \return `true` when the roots include a complex conjugate pair
    //!
    bool complex_root() const { return m_cplx; }

    //! \deprecated Use `complex_root()`.
    //!
    //! \return `true` when the roots include a complex conjugate pair
    [[deprecated( "use complex_root" )]] bool complexRoot() const { return m_cplx; }

    //!
    //! Has a root of multiplicity exactly 2?
    //!
    //! Roots closer than `multiple_root_separation()` are counted as one; the
    //! previous implementation only looked at the quadratic left by the
    //! deflation, and therefore missed the double root of, say,
    //! \f$ (x-1)^2(x-2) \f$ whenever Newton isolated one of the two equal roots.
    //!
    //! \return `true` when a root of multiplicity exactly 2 exists
    //!
    bool double_root() const { return has_multiplicity( 2 ); }

    //! \deprecated Use `double_root()`.
    //!
    //! \return `true` when a root of multiplicity exactly 2 exists
    [[deprecated( "use double_root" )]] bool doubleRoot() const { return double_root(); }

    //!
    //! Has a root of multiplicity exactly 3?
    //!
    //! \return `true` when a root of multiplicity exactly 3 exists
    //!
    bool triple_root() const { return has_multiplicity( 3 ); }

    //! \deprecated Use `triple_root()`.
    //!
    //! \return `true` when a root of multiplicity exactly 3 exists
    [[deprecated( "use triple_root" )]] bool tripleRoot() const { return triple_root(); }

    //!
    //! Multiplicity of the \p i-th root, as resolvable in the working precision.
    //!
    //! \param[in] i root index in `[0,num_roots()-1]`
    //! \return multiplicity of the \p i-th root
    //!
    integer root_multiplicity( integer const i ) const
    {
      root_assert(
        i >= 0 && i < m_nrts,
        "CubicT::root_multiplicity( i={} ): index out of range [0,{}]",
        i,
        m_nrts - 1 );
      integer mult[3];
      (void) multiplicities( mult );
      return mult[i];
    }

    //!
    //! Largest multiplicity among the computed roots, 0 when there is none.
    //!
    //! \return largest root multiplicity
    //!
    integer max_root_multiplicity() const
    {
      integer       mult[3];
      integer const n{ multiplicities( mult ) };
      integer       m{ 0 };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] > m ) m = mult[i];
      return m;
    }

    //!
    //! Get the real roots.
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots, 0, 1, 2 or 3
    //!
    integer get_real_roots( T_real r[] ) const;

    //! \deprecated Use `get_real_roots()`.
    //!
    //! \param[out] r  array filled with the real roots
    //! \return number of real roots written to \p r
    [[deprecated( "use get_real_roots" )]] integer getRealRoots( T_real r[] ) const { return get_real_roots( r ); }

    //!
    //! Get positive real roots.
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of positive real roots, 0, 1, 2 or 3
    //!
    integer get_positive_roots( T_real r[] ) const;

    //! \deprecated Use `get_positive_roots()`.
    //!
    //! \param[out] r  array filled with the positive real roots
    //! \return number of positive real roots written to \p r
    [[deprecated( "use get_positive_roots" )]] integer getPositiveRoots( T_real r[] ) const
    { return get_positive_roots( r ); }

    //!
    //! Get negative real roots.
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of negative real roots, 0, 1, 2 or 3
    //!
    integer get_negative_roots( T_real r[] ) const;

    //! \deprecated Use `get_negative_roots()`.
    //!
    //! \param[out] r  array filled with the negative real roots
    //! \return number of negative real roots written to \p r
    [[deprecated( "use get_negative_roots" )]] integer getNegativeRoots( T_real r[] ) const
    { return get_negative_roots( r ); }

    //!
    //! Get real roots in a closed range.
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the range [a,b]
    //!
    integer get_roots_in_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ [a,b] \f$ written to \p r
    [[deprecated( "use get_roots_in_range" )]] integer getRootsInRange( T_real const & a, T_real const & b, T_real r[] )
      const
    { return get_roots_in_range( a, b, r ); }

    //!
    //! Get real roots in an open range.
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the open range (a,b)
    //!
    integer get_roots_in_open_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_open_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ (a,b) \f$ written to \p r
    [[deprecated( "use get_roots_in_open_range" )]] integer getRootsInOpenRange(
      T_real const & a,
      T_real const & b,
      T_real         r[] ) const
    { return get_roots_in_open_range( a, b, r ); }

    //!
    //! Return the first stored real component.
    //!
    //! When `complex_root()` is true, this is the common real part of the
    //! conjugate pair returned by `root0()` and `root1()`.
    //!
    //! \return first stored real component
    //!
    T_real real_root0() const { return m_r0; }

    //! Return the second stored real component.
    //!
    //! When `complex_root()` is true, this is the positive imaginary part of
    //! the conjugate pair. Otherwise it is the second real root.
    //!
    //! \return second stored real component
    T_real real_root1() const { return m_r1; }

    //! Return the third stored real root.
    //!
    //! \return third stored real component
    T_real real_root2() const { return m_r2; }

    //!
    //! First complex or real root.
    //!
    //! \return first root
    //!
    T_complex root0() const { return m_cplx ? T_complex( m_r0, m_r1 ) : T_complex( m_r0, 0 ); }

    //!
    //! Second complex or real root.
    //!
    //! \return second root
    //!
    T_complex root1() const { return m_cplx ? T_complex( m_r0, -m_r1 ) : T_complex( m_r1, 0 ); }

    //!
    //! Third complex or real root.
    //!
    //! \return third root
    //!
    T_complex root2() const { return T_complex( m_r2, 0 ); }

    //!
    //! First complex or real root.
    //!
    //! \param[out] re  real part of the first root
    //! \param[out] im  imaginary part of the first root
    //!
    void get_root0( T_real & re, T_real & im ) const
    {
      if ( m_cplx )
      {
        re = m_r0;
        im = m_r1;
      }
      else
      {
        re = m_r0;
        im = 0;
      }
    }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] re  real part of the first root
    //! \param[out] im  imaginary part of the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_real & re, T_real & im ) const { get_root0( re, im ); }

    //!
    //! First complex or real root.
    //!
    //! \param[out] r  the first root
    //!
    void get_root0( T_complex & r ) const { r = m_cplx ? T_complex( m_r0, m_r1 ) : T_complex( m_r0, 0 ); }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] r  the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_complex & r ) const { get_root0( r ); }

    //!
    //! Second complex or real root.
    //!
    //! \param[out] re  real part of the second root
    //! \param[out] im  imaginary part of the second root
    //!
    void get_root1( T_real & re, T_real & im ) const
    {
      if ( m_cplx )
      {
        re = m_r0;
        im = -m_r1;
      }
      else
      {
        re = m_r1;
        im = 0;
      }
    }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] re  real part of the second root
    //! \param[out] im  imaginary part of the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_real & re, T_real & im ) const { get_root1( re, im ); }

    //!
    //! Second complex or real root.
    //!
    //! \param[out] r  the second root
    //!
    void get_root1( T_complex & r ) const { r = m_cplx ? T_complex( m_r0, -m_r1 ) : T_complex( m_r1, 0 ); }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] r  the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_complex & r ) const { get_root1( r ); }

    //!
    //! Third complex or real root.
    //!
    //! \param[out] re  real part of the third root
    //! \param[out] im  imaginary part of the third root
    //!
    void get_root2( T_real & re, T_real & im ) const
    {
      re = m_r2;
      im = 0;
    }

    //! \deprecated Use `get_root2()`.
    //!
    //! \param[out] re  real part of the third root
    //! \param[out] im  imaginary part of the third root
    [[deprecated( "use get_root2" )]] void getRoot2( T_real & re, T_real & im ) const { get_root2( re, im ); }

    //!
    //! Third complex or real root.
    //!
    //! \param[out] r  the third root
    //!
    void get_root2( T_complex & r ) const { r = T_complex( m_r2, 0 ); }

    //! \deprecated Use `get_root2()`.
    //!
    //! \param[out] r  the third root
    [[deprecated( "use get_root2" )]] void getRoot2( T_complex & r ) const { get_root2( r ); }

    //! Return the \p i-th root as a complex value.
    //!
    //! \param[in] i root index in `[0,2]`
    //! \return      requested root, or zero for an invalid index
    T_complex root( integer const i ) const
    {
      switch ( i )
      {
        case 0: return root0();
        case 1: return root1();
        case 2: return root2();
        default: break;
      }
      root_assert( false, "CubicT::root( i={} ): index out of range [0,2]", i );
      return T_complex( 0, 0 );
    }

    //! Store the \p i-th root in split real/imaginary form.
    //!
    //! Throws `std::runtime_error` when \p i is outside `[0,2]`.
    //!
    //! \param[in]  i   root index in `[0,2]`
    //! \param[out] re  real part of the selected root
    //! \param[out] im  imaginary part of the selected root
    void get_root( integer const i, T_real & re, T_real & im ) const
    {
      switch ( i )
      {
        case 0: return get_root0( re, im );
        case 1: return get_root1( re, im );
        case 2: return get_root2( re, im );
        default: break;
      }
      root_assert( false, "CubicT::get_root( i={} ): index out of range [0,2]", i );
    }

    //!
    //! Evaluate the cubic polynomial at a real point.
    //!
    //! \param[in] x  value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    //!
    T_real eval( T_real const & x ) const { return eval_poly<T_real>( m_ABCD, 3, x ); }

    //! Evaluate the cubic polynomial at a complex point.
    //!
    //! \param[in] x  complex value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    T_complex eval( T_complex const & x ) const { return eval_poly_complex<T_real, T_complex>( m_ABCD, 3, x ); }

    //! Evaluate the cubic polynomial and its derivative at a real point.
    //!
    //! \param[in]  x   value where compute \f$ p(x) \f$
    //! \param[out] p   value \f$ p(x) \f$
    //! \param[out] dp  value \f$ p'(x) \f$
    void eval( T_real const & x, T_real & p, T_real & dp ) const { eval_poly_Dpoly<T_real>( m_ABCD, 3, x, p, dp ); }

    //!
    //! Print info of the roots of the polynomial.
    //!
    //! \param[out] s  stream where the report is written
    //!
    void info( ostream_type & s ) const;

    //!
    //! Maximum relative backward error over the computed roots.
    //!
    //! \return 0 when no root has been computed
    //!
    [[nodiscard]] T_real backward_error() const;

    //!
    //! Check tolerance and quality of the computed roots, printing a report.
    //!
    //! \param[out] s  stream where the report is written
    //! \return `true` when every computed root has a relative backward error below `residual_tolerance<T_real>()`
    //!
    [[nodiscard]] bool check( ostream_type & s ) const;

    //!
    //! Silent version of `check()`: `true` when every computed root has a
    //! relative backward error below `residual_tolerance<T_real>()`.
    //!
    //! \return `true` when all the computed roots pass the check
    //!
    [[nodiscard]] bool check() const { return backward_error() <= residual_tolerance<T_real>(); }
  };

  //! Cubic solver in standard precision (`real_type`).
  using Cubic = CubicT<real_type, real_complex>;
#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Cubic solver in high precision (`quad_real`).
  using CubicHQ = CubicT<quad_real, quad_complex>;
#endif

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  /*\
   |    ___                   _   _
   |   / _ \ _   _  __ _ _ __| |_(_) ___
   |  | | | | | | |/ _` | '__| __| |/ __|
   |  | |_| | |_| | (_| | |  | |_| | (__
   |   \__\_\\__,_|\__,_|_|   \__|_|\___|
   |
   |  A * x^4 + B * x^3 + C * x^2 + D * x + E
  \*/
  //! Quartic polynomial class
  //!
  //! **Constructor**
  //!
  //! ```{cpp}
  //!   double a = 1;
  //!   double b = 2;
  //!   double c = 3;
  //!   double d = 3;
  //!   double e = 3;
  //!   Quartic p(a,b,c,d,e); // build an solve a x^4 + b x^3 + c x^2 + d x + e = 0
  //!
  //!   Quartic p;
  //!   p.setup(a,b,c,d,e); // build an solve a x^4 + b x^3 + c x^2 + d x + e = 0
  //! ```
  //!
  //! **Get kind of solution**
  //!
  //! ```{cpp}
  //!   int nroots = p.num_roots();
  //!   int nroots = p.num_real_roots();
  //!   int nroots = p.num_complex_root();
  //! ```
  //!
  //! **Get real roots**
  //!
  //! ```{cpp}
  //!   double r_min = 0;
  //!   double r_max = 2;
  //!   double r[4];
  //!   int nroots;
  //!   nroots = p.getRealRoots( r );
  //!   nroots = p.getPositiveRoots( r );
  //!   nroots = p.getNegativeRoots( r );
  //!   nroots = p.getRootsInRange( r_min, r_max, r );
  //!   nroots = p.getRootsInOpenRange( r_min, r_max, r );
  //! ```
  //!
  //! **Get roots**
  //!
  //! ```{cpp}
  //!   real_type    r0 = p.real_root0();
  //!   real_type    r1 = p.real_root1();
  //!   real_type    r2 = p.real_root2();
  //!   real_type    r3 = p.real_root3();
  //!   real_complex r0 = p.root0();
  //!   real_complex r1 = p.root1();
  //!   real_complex r2 = p.root2();
  //!   real_complex r3 = p.root3();
  //!
  //!   real_complex r;
  //!   real_type    re, im;
  //!   p.getRoot0( re, im );
  //!   p.getRoot0( r );
  //!   p.getRoot1( re, im );
  //!   p.getRoot1( r );
  //!   p.getRoot2( re, im );
  //!   p.getRoot2( r );
  //!   p.getRoot3( re, im );
  //!   p.getRoot3( r );
  //! ```
  //!
  //! **Evaluate polynomial**
  //!
  //! ```{cpp}
  //!   {double or complex} v, x;
  //!   v = p.eval( x );
  //!
  //!   p.eval( x, p, dp );
  //! ```
  //!
  //! **Information**
  //!
  //! ```{cpp}
  //!   p.info( cout );
  //!   bool ok = p.check( cout );
  //! ```
  //!
  template <typename T_real, typename T_complex> class QuarticT
  {
    T_real  m_ABCDE[5]{ 0, 0, 0, 0, 0 };
    T_real  m_r0    = 0;
    T_real  m_r1    = 0;
    T_real  m_r2    = 0;
    T_real  m_r3    = 0;
    integer m_iter  = 0;
    integer m_nreal = 0;
    integer m_ncplx = 0;
    void    find_roots();

    //!
    //! Multiplicity of every computed root.  Evaluated on demand rather than
    //! stored: the solvers are used in inner loops where most callers never ask
    //! for it, and computing it eagerly costs more than finding the roots.
    //!
    //! \param[out] mult  multiplicities, `mult[i]` refers to `root(i)`
    //! \return           number of entries written
    //!
    integer multiplicities( integer mult[] ) const
    {
      integer const n{ m_nreal + m_ncplx };
      T_complex     r[4];
      for ( integer i{ 0 }; i < n; ++i ) r[i] = root( i );
      root_multiplicities<T_real, T_complex>( m_ABCDE, 4, r, n, mult );
      return n;
    }

    bool has_multiplicity( integer const m ) const
    {
      integer       mult[4];
      integer const n{ multiplicities( mult ) };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] == m ) return true;
      return false;
    }

    bool cplx0() const { return m_ncplx > 0; }
    bool cplx1() const { return m_ncplx > 0; }
    bool cplx2() const { return m_ncplx > 2; }
    bool cplx3() const { return m_ncplx > 2; }

  public:
    //! Scalar type of the coefficients and of the real roots.
    using value_type   = T_real;
    //! Complex type used for the roots.
    using complex_type = T_complex;

    //! Build an empty quartic solver instance.
    QuarticT() = default;

    //! Build the instance and immediately compute the quartic roots.
    //!
    //! \param[in] a coefficient of \f$ x^4 \f$
    //! \param[in] b coefficient of \f$ x^3 \f$
    //! \param[in] c coefficient of \f$ x^2 \f$
    //! \param[in] d coefficient of \f$ x \f$
    //! \param[in] e coefficient of \f$ x^0 \f$
    QuarticT( T_real const & a, T_real const & b, T_real const & c, T_real const & d, T_real const & e )
    {
      m_ABCDE[0] = a;
      m_ABCDE[1] = b;
      m_ABCDE[2] = c;
      m_ABCDE[3] = d;
      m_ABCDE[4] = e;
      // find roots only on finite values
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ) && isfinite( d ) && isfinite( e ),
        "QuarticT( a={}, b={}, c={}, d={}, e={} ) arguments must be finite!",
        a,
        b,
        c,
        d,
        e );
      find_roots();
    }

    //!
    //! Compute the roots of quartic polynomial
    //! \f$ a x^4 + b x^3 + c x^2 + d x + e \f$
    //!
    //! \param[in] a coefficient of \f$ x^4 \f$
    //! \param[in] b coefficient of \f$ x^3 \f$
    //! \param[in] c coefficient of \f$ x^2  \f$
    //! \param[in] d coefficient of \f$ x   \f$
    //! \param[in] e coefficient of \f$ x^0 \f$
    //!
    void setup( T_real const & a, T_real const & b, T_real const & c, T_real const & d, T_real const & e )
    {
      m_ABCDE[0] = a;
      m_ABCDE[1] = b;
      m_ABCDE[2] = c;
      m_ABCDE[3] = d;
      m_ABCDE[4] = e;
      m_iter     = 0;
      m_nreal    = 0;
      m_ncplx    = 0;
      // find roots only on finite values
      root_assert(
        isfinite( a ) && isfinite( b ) && isfinite( c ) && isfinite( d ) && isfinite( e ),
        "QuarticT::setup( a={}, b={}, c={}, d={}, e={} ) arguments must be finite!",
        a,
        b,
        c,
        d,
        e );
      find_roots();
    }

    //!
    //! Number of roots found.
    //!
    //! \return number of computed roots
    //!
    integer num_roots() const { return m_nreal + m_ncplx; }

    //! \deprecated Use `num_roots()`.
    //!
    //! \return number of computed roots
    [[deprecated( "use num_roots" )]] integer numRoots() const { return m_nreal + m_ncplx; }

    //!
    //! Number of real roots.
    //!
    //! \return number of real roots
    //!
    integer num_real_roots() const { return m_nreal; }

    //! \deprecated Use `num_real_roots()`.
    //!
    //! \return number of real roots
    [[deprecated( "use num_real_roots" )]] integer numRealRoots() const { return m_nreal; }

    //!
    //! Number of complex roots.
    //!
    //! \return number of complex roots
    //!
    integer num_complex_roots() const { return m_ncplx; }

    //! \deprecated Use `num_complex_roots()`.
    //!
    //! \return number of complex roots
    [[deprecated( "use num_complex_roots" )]] integer numComplexRoots() const { return m_ncplx; }

    //!
    //! Has a root of multiplicity exactly 2?
    //!
    //! \return `true` when a root of multiplicity exactly 2 exists
    //!
    bool double_root() const { return has_multiplicity( 2 ); }

    //!
    //! Has a root of multiplicity exactly 3?
    //!
    //! \return `true` when a root of multiplicity exactly 3 exists
    //!
    bool triple_root() const { return has_multiplicity( 3 ); }

    //!
    //! Has a root of multiplicity 4, that is \f$ p(x) = a (x-r)^4 \f$?
    //!
    //! \return `true` when a root of multiplicity 4 exists
    //!
    bool quadruple_root() const { return has_multiplicity( 4 ); }

    //!
    //! Multiplicity of the \p i-th root, as resolvable in the working precision.
    //!
    //! \param[in] i root index in `[0,num_roots()-1]`
    //! \return multiplicity of the \p i-th root
    //!
    integer root_multiplicity( integer const i ) const
    {
      root_assert(
        i >= 0 && i < m_nreal + m_ncplx,
        "QuarticT::root_multiplicity( i={} ): index out of range [0,{}]",
        i,
        m_nreal + m_ncplx - 1 );
      integer mult[4];
      (void) multiplicities( mult );
      return mult[i];
    }

    //!
    //! Largest multiplicity among the computed roots, 0 when there is none.
    //!
    //! \return largest root multiplicity
    //!
    integer max_root_multiplicity() const
    {
      integer       mult[4];
      integer const n{ multiplicities( mult ) };
      integer       m{ 0 };
      for ( integer i{ 0 }; i < n; ++i )
        if ( mult[i] > m ) m = mult[i];
      return m;
    }

    //!
    //! Get the real roots.
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots, 0, 1, 2, 3 or 4
    //!
    integer get_real_roots( T_real r[] ) const;

    //! \deprecated Use `get_real_roots()`.
    //!
    //! \param[out] r  array filled with the real roots
    //! \return number of real roots written to \p r
    [[deprecated( "use get_real_roots" )]] integer getRealRoots( T_real r[] ) const { return get_real_roots( r ); }

    //!
    //! Get positive real roots
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of positive real roots, 0, 1, 2, 3 or 4
    //!
    integer get_positive_roots( T_real r[] ) const;

    //! \deprecated Use `get_positive_roots()`.
    //!
    //! \param[out] r  array filled with the positive real roots
    //! \return number of positive real roots written to \p r
    [[deprecated( "use get_positive_roots" )]] integer getPositiveRoots( T_real r[] ) const
    { return get_positive_roots( r ); }

    //!
    //! Get negative real roots.
    //!
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of negative real roots, 0, 1, 2, 3 or 4
    //!
    integer get_negative_roots( T_real r[] ) const;

    //! \deprecated Use `get_negative_roots()`.
    //!
    //! \param[out] r  array filled with the negative real roots
    //! \return number of negative real roots written to \p r
    [[deprecated( "use get_negative_roots" )]] integer getNegativeRoots( T_real r[] ) const
    { return get_negative_roots( r ); }

    //!
    //! Get real roots in a closed range.
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the range [a,b]
    //!
    integer get_roots_in_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ [a,b] \f$ written to \p r
    [[deprecated( "use get_roots_in_range" )]] integer getRootsInRange( T_real const & a, T_real const & b, T_real r[] )
      const
    { return get_roots_in_range( a, b, r ); }

    //!
    //! Get real roots in an open range.
    //!
    //! \param[in]  a left side of the range
    //! \param[in]  b right side of the range
    //! \param[out] r vector that will be filled with the real roots
    //! \return the total number of real roots in the open range (a,b)
    //!
    integer get_roots_in_open_range( T_real const & a, T_real const & b, T_real r[] ) const;

    //! \deprecated Use `get_roots_in_open_range()`.
    //!
    //! \param[in]  a  left end of the range
    //! \param[in]  b  right end of the range
    //! \param[out] r  array filled with the real roots in the range
    //! \return number of real roots in \f$ (a,b) \f$ written to \p r
    [[deprecated( "use get_roots_in_open_range" )]] integer getRootsInOpenRange(
      T_real const & a,
      T_real const & b,
      T_real         r[] ) const
    { return get_roots_in_open_range( a, b, r ); }

    //!
    //! Return the first stored real component.
    //!
    //! When `num_complex_roots() > 0`, this is the real part of the first
    //! conjugate pair returned by `root0()` and `root1()`.
    //!
    //! \return first stored real component
    //!
    T_real real_root0() const { return m_r0; }

    //! Return the second stored real component.
    //!
    //! When `num_complex_roots() > 0`, this is the positive imaginary part of
    //! the first conjugate pair. Otherwise it is the second real root.
    //!
    //! \return second stored real component
    T_real real_root1() const { return m_r1; }

    //! Return the third stored real component.
    //!
    //! When `num_complex_roots() > 2`, this is the real part of the second
    //! conjugate pair returned by `root2()` and `root3()`.
    //!
    //! \return third stored real component
    T_real real_root2() const { return m_r2; }

    //! Return the fourth stored real component.
    //!
    //! When `num_complex_roots() > 2`, this is the positive imaginary part of
    //! the second conjugate pair. Otherwise it is the fourth real root.
    //!
    //! \return fourth stored real component
    T_real real_root3() const { return m_r3; }

    //!
    //! Return the first root as a complex value.
    //!
    //! \return first root
    //!
    T_complex root0() const { return cplx0() ? T_complex( m_r0, m_r1 ) : T_complex( m_r0, 0 ); }

    //!
    //! Return the second root as a complex value.
    //!
    //! \return second root
    //!
    T_complex root1() const { return cplx1() ? T_complex( m_r0, -m_r1 ) : T_complex( m_r1, 0 ); }

    //!
    //! Return the third root as a complex value.
    //!
    //! \return third root
    //!
    T_complex root2() const { return cplx2() ? T_complex( m_r2, m_r3 ) : T_complex( m_r2, 0 ); }

    //!
    //! Return the fourth root as a complex value.
    //!
    //! \return fourth root
    //!
    T_complex root3() const { return cplx3() ? T_complex( m_r2, -m_r3 ) : T_complex( m_r3, 0 ); }

    //!
    //! First real or complex root.
    //!
    //! \param[out] re  real part of the first root
    //! \param[out] im  imaginary part of the first root
    //!
    void get_root0( T_real & re, T_real & im ) const
    {
      if ( cplx0() )
      {
        re = m_r0;
        im = m_r1;
      }
      else
      {
        re = m_r0;
        im = 0;
      }
    }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] re  real part of the first root
    //! \param[out] im  imaginary part of the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_real & re, T_real & im ) const { get_root0( re, im ); }

    //!
    //! First real or complex root.
    //!
    //! \param[out] r  the first root
    //!
    void get_root0( T_complex & r ) const
    {
      if ( cplx0() )
        r = T_complex( m_r0, m_r1 );
      else
        r = T_complex( m_r0, 0 );
    }

    //! \deprecated Use `get_root0()`.
    //!
    //! \param[out] r  the first root
    [[deprecated( "use get_root0" )]] void getRoot0( T_complex & r ) const { get_root0( r ); }

    //!
    //! Second real or complex root.
    //!
    //! \param[out] re  real part of the second root
    //! \param[out] im  imaginary part of the second root
    //!
    void get_root1( T_real & re, T_real & im ) const
    {
      if ( cplx1() )
      {
        re = m_r0;
        im = -m_r1;
      }
      else
      {
        re = m_r1;
        im = 0;
      }
    }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] re  real part of the second root
    //! \param[out] im  imaginary part of the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_real & re, T_real & im ) const { get_root1( re, im ); }

    //!
    //! Second real or complex root.
    //!
    //! \param[out] r  the second root
    //!
    void get_root1( T_complex & r ) const
    {
      if ( cplx1() )
        r = T_complex( m_r0, -m_r1 );
      else
        r = T_complex( m_r1, 0 );
    }

    //! \deprecated Use `get_root1()`.
    //!
    //! \param[out] r  the second root
    [[deprecated( "use get_root1" )]] void getRoot1( T_complex & r ) const { get_root1( r ); }

    //!
    //! Third real or complex root.
    //!
    //! \param[out] re  real part of the third root
    //! \param[out] im  imaginary part of the third root
    //!
    void get_root2( T_real & re, T_real & im ) const
    {
      if ( cplx2() )
      {
        re = m_r2;
        im = m_r3;
      }
      else
      {
        re = m_r2;
        im = 0;
      }
    }

    //! \deprecated Use `get_root2()`.
    //!
    //! \param[out] re  real part of the third root
    //! \param[out] im  imaginary part of the third root
    [[deprecated( "use get_root2" )]] void getRoot2( T_real & re, T_real & im ) const { get_root2( re, im ); }

    //!
    //! Third real or complex root.
    //!
    //! \param[out] r  the third root
    //!
    void get_root2( T_complex & r ) const
    {
      if ( cplx2() )
        r = T_complex( m_r2, m_r3 );
      else
        r = T_complex( m_r2, 0 );
    }

    //! \deprecated Use `get_root2()`.
    //!
    //! \param[out] r  the third root
    [[deprecated( "use get_root2" )]] void getRoot2( T_complex & r ) const { get_root2( r ); }

    //!
    //! Fourth real or complex root.
    //!
    //! \param[out] re  real part of the fourth root
    //! \param[out] im  imaginary part of the fourth root
    //!
    void get_root3( T_real & re, T_real & im ) const
    {
      if ( cplx3() )
      {
        re = m_r2;
        im = -m_r3;
      }
      else
      {
        re = m_r3;
        im = 0;
      }
    }

    //! \deprecated Use `get_root3()`.
    //!
    //! \param[out] re  real part of the fourth root
    //! \param[out] im  imaginary part of the fourth root
    [[deprecated( "use get_root3" )]] void getRoot3( T_real & re, T_real & im ) const { get_root3( re, im ); }

    //!
    //! Fourth real or complex root.
    //!
    //! \param[out] r  the fourth root
    //!
    void get_root3( T_complex & r ) const
    {
      if ( cplx3() )
        r = T_complex( m_r2, -m_r3 );
      else
        r = T_complex( m_r3, 0 );
    }

    //! \deprecated Use `get_root3()`.
    //!
    //! \param[out] r  the fourth root
    [[deprecated( "use get_root3" )]] void getRoot3( T_complex & r ) const { get_root3( r ); }

    //! Return the \p i-th root as a complex value.
    //!
    //! \param[in] i root index in `[0,3]`
    //! \return      requested root, or zero for an invalid index
    T_complex root( integer const i ) const
    {
      switch ( i )
      {
        case 0: return root0();
        case 1: return root1();
        case 2: return root2();
        case 3: return root3();
        default: break;
      }
      root_assert( false, "QuarticT::root( i={} ): index out of range [0,3]", i );
      return T_complex( 0, 0 );
    }

    //! Store the \p i-th root in split real/imaginary form.
    //!
    //! Throws `std::runtime_error` when \p i is outside `[0,3]`.
    //!
    //! \param[in]  i   root index in `[0,3]`
    //! \param[out] re  real part of the selected root
    //! \param[out] im  imaginary part of the selected root
    void get_root( integer const i, T_real & re, T_real & im ) const
    {
      switch ( i )
      {
        case 0: return get_root0( re, im );
        case 1: return get_root1( re, im );
        case 2: return get_root2( re, im );
        case 3: return get_root3( re, im );
        default: break;
      }
      root_assert( false, "QuarticT::get_root( i={} ): index out of range [0,3]", i );
    }

    //!
    //! Evaluate the quartic polynomial at a real point.
    //!
    //! \param[in] x  value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    //!
    T_real eval( T_real const & x ) const { return eval_poly<T_real>( m_ABCDE, 4, x ); }

    //! Evaluate the quartic polynomial at a complex point.
    //!
    //! \param[in] x  complex value where compute \f$ p(x) \f$
    //! \return       the value \f$ p(x) \f$
    T_complex eval( T_complex const & x ) const { return eval_poly_complex<T_real, T_complex>( m_ABCDE, 4, x ); }

    //! Evaluate the quartic polynomial and its derivative at a real point.
    //!
    //! \param[in]  x   value where compute \f$ p(x) \f$
    //! \param[out] p   value \f$ p(x) \f$
    //! \param[out] dp  value \f$ p'(x) \f$
    void eval( T_real const & x, T_real & p, T_real & dp ) const { eval_poly_Dpoly<T_real>( m_ABCDE, 4, x, p, dp ); }

    //!
    //! Print info of the roots of the polynomial.
    //!
    //! \param[out] s  stream where the report is written
    //!
    void info( ostream_type & s ) const;

    //!
    //! Maximum relative backward error over the computed roots.
    //!
    //! \return 0 when no root has been computed
    //!
    [[nodiscard]] T_real backward_error() const;

    //!
    //! Check tolerance and quality of the computed roots, printing a report.
    //!
    //! \param[out] s  stream where the report is written
    //! \return `true` when every computed root has a relative backward error below `residual_tolerance<T_real>()`
    //!
    [[nodiscard]] bool check( ostream_type & s ) const;

    //!
    //! Silent version of `check()`: `true` when every computed root has a
    //! relative backward error below `residual_tolerance<T_real>()`.
    //!
    //! \return `true` when all the computed roots pass the check
    //!
    [[nodiscard]] bool check() const { return backward_error() <= residual_tolerance<T_real>(); }
  };

  //! Quartic solver in standard precision (`real_type`).
  using Quartic = QuarticT<real_type, real_complex>;
#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Quartic solver in high precision (`quad_real`).
  using QuarticHQ = QuarticT<quad_real, quad_complex>;
#endif

  /*\
   |   _   _ _   _ _
   |  | | | | |_(_) |___
   |  | | | | __| | / __|
   |  | |_| | |_| | \__ \
   |   \___/ \__|_|_|___/
  \*/

  //! Evaluate a monic cubic polynomial.
  //!
  //! \param[in] x  evaluation point
  //! \param[in] a  coefficient of \f$ x^2 \f$
  //! \param[in] b  coefficient of \f$ x \f$
  //! \param[in] c  constant coefficient
  //! \return       value of \f$ x^3 + a x^2 + b x + c \f$
  template <typename T_real>
  inline T_real eval_monic_cubic( T_real const & x, T_real const & a, T_real const & b, T_real const & c )
  {
    T_real p;
    p = x + a;
    p = p * x + b;
    p = p * x + c;
    return p;
  }

  //! Evaluate a monic cubic polynomial and its first derivative.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^2 \f$
  //! \param[in]  b    coefficient of \f$ x \f$
  //! \param[in]  c    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  template <typename T_real> inline void eval_monic_cubic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real &       p,
    T_real &       dp )
  {
    p  = x + a;
    dp = x + p;
    p  = p * x + b;
    dp = dp * x + p;
    p  = p * x + c;
  }

  //! Evaluate a monic cubic polynomial and its first two derivatives.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^2 \f$
  //! \param[in]  b    coefficient of \f$ x \f$
  //! \param[in]  c    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  //! \param[out] ddp  second derivative at \p x
  template <typename T_real> inline void eval_monic_cubic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real &       p,
    T_real &       dp,
    T_real &       ddp )
  {
    p   = x + a;
    dp  = x + p;      // 2*x + a
    p   = p * x + b;  // x^2 + a * x + b
    ddp = 2 * ( x + dp );
    dp  = dp * x + p;
    p   = p * x + c;
  }

  //! Evaluate a monic quartic polynomial.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \return       value of \f$ x^4 + a x^3 + b x^2 + c x + d \f$
  template <typename T_real> inline T_real eval_monic_quartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d )
  {
    T_real p;
    p = x + a;      // x + a
    p = p * x + b;  // x^2+ a*x + b
    p = p * x + c;  // x^3+ a*x^2 + b*x + c
    p = p * x + d;  // x^4+ a*x^3 + b*x^2 + c*x + d
    return p;
  }

  //! Evaluate a monic quartic polynomial and its first derivative.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  template <typename T_real> inline void eval_monic_quartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d,
    T_real &       p,
    T_real &       dp )
  {
    p  = x + a;       // x + a
    dp = x + p;       // 2*x + a
    p  = p * x + b;   // x^2+ a*x + b
    dp = dp * x + p;  // 3*x^2 + 2*a*x + b
    p  = p * x + c;   // x^3+ a*x^2 + b*x + c
    dp = dp * x + p;  // 4*x^3 + 3*a*x^2 + 2*b*x + c
    p  = p * x + d;   // x^4+ a*x^3 + b*x^2 + c*x + d
  }

  //! Evaluate a monic quartic polynomial and its first two derivatives.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  //! \param[out] ddp  second derivative at \p x
  template <typename T_real> inline void eval_monic_quartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d,
    T_real &       p,
    T_real &       dp,
    T_real &       ddp )
  {
    // p_{n+1}(x)   = x * p_{n}(x) + b_{n}
    // p'_{n+1}(x)  = x * p'_{n}(x) + p_{n}(x)
    // p''_{n+1}(x) = x * p''_{n}(x) + 2*p'_{n}(x)
    // ddp = 0;
    // dp  = 1;
    p = x + a;  // x + a

    ddp = 2;
    dp  = x + p;
    p   = p * x + b;

    ddp = ddp * x + 2 * dp;
    dp  = dp * x + p;
    p   = p * x + c;

    ddp = ddp * x + 2 * dp;
    dp  = dp * x + p;
    p   = p * x + d;
  }


  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // Deprecated camelCase spellings kept for source compatibility.
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //! \deprecated Use `eval_monic_cubic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^2 \f$
  //! \param[in]  b    coefficient of \f$ x \f$
  //! \param[in]  c    constant coefficient
  //! \return       value of \f$ x^3 + a x^2 + b x + c \f$
  template <typename T_real> [[deprecated( "use eval_monic_cubic" )]] inline T_real evalMonicCubic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c )
  { return eval_monic_cubic( x, a, b, c ); }

  //! \deprecated Use `eval_monic_cubic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^2 \f$
  //! \param[in]  b    coefficient of \f$ x \f$
  //! \param[in]  c    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  template <typename T_real> [[deprecated( "use eval_monic_cubic" )]] inline void evalMonicCubic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real &       p,
    T_real &       dp )
  { eval_monic_cubic( x, a, b, c, p, dp ); }

  //! \deprecated Use `eval_monic_cubic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^2 \f$
  //! \param[in]  b    coefficient of \f$ x \f$
  //! \param[in]  c    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  //! \param[out] ddp  second derivative at \p x
  template <typename T_real> [[deprecated( "use eval_monic_cubic" )]] inline void evalMonicCubic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real &       p,
    T_real &       dp,
    T_real &       ddp )
  { eval_monic_cubic( x, a, b, c, p, dp, ddp ); }

  //! \deprecated Use `eval_monic_quartic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \return       value of \f$ x^4 + a x^3 + b x^2 + c x + d \f$
  template <typename T_real> [[deprecated( "use eval_monic_quartic" )]] inline T_real evalMonicQuartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d )
  { return eval_monic_quartic( x, a, b, c, d ); }

  //! \deprecated Use `eval_monic_quartic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  template <typename T_real> [[deprecated( "use eval_monic_quartic" )]] inline void evalMonicQuartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d,
    T_real &       p,
    T_real &       dp )
  { eval_monic_quartic( x, a, b, c, d, p, dp ); }

  //! \deprecated Use `eval_monic_quartic()`.
  //!
  //! \param[in]  x    evaluation point
  //! \param[in]  a    coefficient of \f$ x^3 \f$
  //! \param[in]  b    coefficient of \f$ x^2 \f$
  //! \param[in]  c    coefficient of \f$ x \f$
  //! \param[in]  d    constant coefficient
  //! \param[out] p    value of the polynomial at \p x
  //! \param[out] dp   first derivative at \p x
  //! \param[out] ddp  second derivative at \p x
  template <typename T_real> [[deprecated( "use eval_monic_quartic" )]] inline void evalMonicQuartic(
    T_real const & x,
    T_real const & a,
    T_real const & b,
    T_real const & c,
    T_real const & d,
    T_real &       p,
    T_real &       dp,
    T_real &       ddp )
  { eval_monic_quartic( x, a, b, c, d, p, dp, ddp ); }

}  // namespace PolynomialRoots

#endif

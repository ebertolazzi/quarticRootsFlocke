/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2017                                                      |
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

#include "PolynomialRoots.hh"

#include <ostream>

#define MAX_ITER_SAFETY 50

namespace PolynomialRoots
{

  using std::abs;
  using std::cbrt;
  using std::sqrt;

  //! Return the constant 1/3 as a `T_real`.
  //!
  //! \return 1 / 3 computed in the precision of `T_real`
  template <typename T_real> inline T_real one_third()
  { return T_real( 1 ) / T_real( 3 ); }
  //! Return the constant 1/27 as a `T_real`.
  //!
  //! \return 1 / 27 computed in the precision of `T_real`
  template <typename T_real> inline T_real one_27th()
  { return T_real( 1 ) / T_real( 27 ); }
  //! Return the constant 2/27 as a `T_real`.
  //!
  //! \return 2 / 27 computed in the precision of `T_real`
  template <typename T_real> inline T_real two_27th()
  { return T_real( 2 ) / T_real( 27 ); }

  template <typename T_real, typename T_complex> integer CubicT<T_real, T_complex>::get_real_roots( T_real r[] ) const
  {
    integer nr = 0;
    if ( m_cplx )
    {
      if ( m_nrts > 2 ) r[nr++] = m_r2;
    }
    else
    {
      if ( m_nrts > 0 ) r[nr++] = m_r0;
      if ( m_nrts > 1 ) r[nr++] = m_r1;
      if ( m_nrts > 2 ) r[nr++] = m_r2;
    }
    return nr;
  }

  template <typename T_real, typename T_complex>
  integer CubicT<T_real, T_complex>::get_positive_roots( T_real r[] ) const
  {
    integer nr = 0;
    if ( m_cplx )
    {
      if ( m_nrts > 2 && m_r2 > 0 ) r[nr++] = m_r2;
    }
    else
    {
      if ( m_nrts > 0 && m_r0 > 0 ) r[nr++] = m_r0;
      if ( m_nrts > 1 && m_r1 > 0 ) r[nr++] = m_r1;
      if ( m_nrts > 2 && m_r2 > 0 ) r[nr++] = m_r2;
    }
    return nr;
  }

  template <typename T_real, typename T_complex>
  integer CubicT<T_real, T_complex>::get_negative_roots( T_real r[] ) const
  {
    integer nr = 0;
    if ( m_cplx )
    {
      if ( m_nrts > 2 && m_r2 < 0 ) r[nr++] = m_r2;
    }
    else
    {
      if ( m_nrts > 0 && m_r0 < 0 ) r[nr++] = m_r0;
      if ( m_nrts > 1 && m_r1 < 0 ) r[nr++] = m_r1;
      if ( m_nrts > 2 && m_r2 < 0 ) r[nr++] = m_r2;
    }
    return nr;
  }

  template <typename T_real, typename T_complex>
  integer CubicT<T_real, T_complex>::get_roots_in_range( T_real const & a, T_real const & b, T_real r[] ) const
  {
    integer nr = 0;
    if ( m_cplx )
    {
      if ( m_nrts > 2 && m_r2 >= a && m_r2 <= b ) r[nr++] = m_r2;
    }
    else
    {
      if ( m_nrts > 0 && m_r0 >= a && m_r0 <= b ) r[nr++] = m_r0;
      if ( m_nrts > 1 && m_r1 >= a && m_r1 <= b ) r[nr++] = m_r1;
      if ( m_nrts > 2 && m_r2 >= a && m_r2 <= b ) r[nr++] = m_r2;
    }
    return nr;
  }

  template <typename T_real, typename T_complex>
  integer CubicT<T_real, T_complex>::get_roots_in_open_range( T_real const & a, T_real const & b, T_real r[] ) const
  {
    integer nr = 0;
    if ( m_cplx )
    {
      if ( m_nrts > 2 && m_r2 > a && m_r2 < b ) r[nr++] = m_r2;
    }
    else
    {
      if ( m_nrts > 0 && m_r0 > a && m_r0 < b ) r[nr++] = m_r0;
      if ( m_nrts > 1 && m_r1 > a && m_r1 < b ) r[nr++] = m_r1;
      if ( m_nrts > 2 && m_r2 > a && m_r2 < b ) r[nr++] = m_r2;
    }
    return nr;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  template <typename T_real> static T_real guess1( T_real const a[3] )
  {
    static T_real const p = 1.09574;
    static T_real const q = -3.239E-1;
    static T_real const r = -3.239E-1;
    static T_real const s = 9.57439E-2;
    return p + q * a[1] + r * a[2] + s * a[1] * a[2];
  }

  template <typename T_real> static T_real guess2( T_real const a[3] )
  {
    static T_real const p = -1.09574;
    static T_real const q = 3.239E-1;
    static T_real const r = -3.239E-1;
    static T_real const s = 9.57439E-2;
    return p + q * a[1] + r * a[2] + s * a[1] * a[2];
  }

  template <typename T_real> static T_real guess3( T_real const a[3] )
  {
    static T_real const p = 1.14413;
    static T_real const q = -2.75509E-1;
    static T_real const r = -4.45578E-1;
    static T_real const s = -2.59342E-2;
    if ( T_real const t = a[2] / 3; a[0] < t * ( 2 * t * t - 1 ) ) return p + q * a[0] + r * a[2] + s * a[0] * a[2];
    return -p + q * a[0] + r * a[2] - s * a[0] * a[2];
  }

  template <typename T_real> static T_real guess4( T_real const a[3] )
  {
    static T_real const q = -7.71845E-1;
    static T_real const s = -2.28155E-1;
    if ( a[0] > 0 ) return ( q + s * a[2] ) * a[0];
    return ( q - s * a[2] ) * a[0];
  }

  template <typename T_real> static T_real guess5( T_real const a[3] )
  {
    T_real       p, q, r, s;
    T_real const tmp = two_27th<T_real>() - a[1] / 3;
    if ( a[1] <= one_third<T_real>() )
    {
      if ( a[0] < tmp )
      {
        p = 8.78558E-1;
        q = -5.71888E-1;
        r = -7.11154E-1;
        s = -3.22313E-1;
      }
      else
      {
        p = -1.92823E-1;
        q = -5.66324E-1;
        r = +5.05734E-1;
        s = -2.64881E-1;
      }
    }
    else
    {
      if ( a[0] < tmp )
      {
        p = 1.19748;
        q = -2.83772E-1;
        r = -8.37476E-1;
        s = -3.56228E-1;
      }
      else
      {
        p = -3.45219E-1;
        q = -4.01231E-1;
        r = 2.07216E-1;
        s = -4.45532E-3;
      }
    }
    return p + q * a[0] + r * a[1] + s * a[0] * a[1];
  }

  template <typename T_real> static T_real guess6( T_real const a[3] )
  {
    T_real       p, q, r, s;
    T_real const tmp = a[1] / 3 - two_27th<T_real>();
    if ( a[1] <= one_third<T_real>() )
    {
      if ( a[0] > tmp )
      {
        p = -8.78558E-1;
        q = -5.71888E-1;
        r = 7.11154E-1;
        s = -3.22313E-1;
      }
      else
      {
        p = 1.92823E-1;
        q = -5.66324E-1;
        r = -5.05734E-1;
        s = -2.64881E-1;
      }
    }
    else
    {
      if ( a[0] > tmp )
      {
        p = -1.19748;
        q = -2.83772E-1;
        r = 8.37476E-1;
        s = -3.56228E-1;
      }
      else
      {
        p = 3.45219E-1;
        q = -4.01231E-1;
        r = -2.07216E-1;
        s = -4.45532E-3;
      }
    }
    return p + q * a[0] + r * a[1] + s * a[0] * a[1];
  }

  /*
  ||   _   _               _              ____  _               _   _
  ||  | \ | | _____      _| |_ ___  _ __ | __ )(_)___  ___  ___| |_(_) ___  _ __
  ||  |  \| |/ _ \ \ /\ / / __/ _ \| '_ \|  _ \| / __|/ _ \/ __| __| |/ _ \| '_ \
  ||  | |\  |  __/\ V  V /| || (_) | | | | |_) | \__ \  __/ (__| |_| | (_) | | | |
  ||  |_| \_|\___| \_/\_/  \__\___/|_| |_|____/|_|___/\___|\___|\__|_|\___/|_| |_|
  */

  // x^3 + a * x^2 + b * x + c
  template <typename T_real>
  static integer NewtonBisection( T_real const a, T_real const b, T_real const c, T_real & x )
  {
    T_real p, dp;
    eval_monic_cubic( x, a, b, c, p, dp );
    T_real t = p;  // save p(x) for sign comparison
    x -= p / dp;   // 1st improved root

    integer iter       = 1;
    integer oscillate  = 0;
    integer nconverged = 0;
    bool    bisection  = false;
    bool    converged  = false;
    T_real  s          = 0;
    T_real  u          = 0;  // to mute warning
    while ( !( nconverged > 1 || bisection ) && iter < MAX_ITER_SAFETY )
    {
      ++iter;
      eval_monic_cubic( x, a, b, c, p, dp );
      if ( p * t < 0 )
      {  // does Newton start oscillating ?
        if ( p < 0 )
        {
          ++oscillate;  // increment oscillation counter
          s = x;        // save lower bisection bound
        }
        else
        {
          u = x;  // save upper bisection bound
        }
        t = p;  // save current p(x)
      }
      dp = p / dp;                                                        // Newton correction
      x -= dp;                                                            // new Newton root
      bisection = oscillate > 2;                                          // activate bisection
      converged = abs( dp ) <= ( 1 + abs( x ) ) * machine_eps<T_real>();  // Newton convergence indicator
      if ( converged )
        ++nconverged;
      else
        nconverged = 0;
    }
    if ( bisection )
    {
      t = u - s;  // initial bisection interval
      while ( abs( t ) > ( 1 + abs( x ) ) * machine_eps<T_real>() && iter < MAX_ITER_SAFETY )
      {  // bisection iterates
        ++iter;
        p = eval_monic_cubic( x, a, b, c );
        if ( p < 0 )
          s = x;
        else
          u = x;            // keep bracket on root
        t = ( u - s ) / 2;  // new bisection interval
        x = s + t;          // new bisection root
      }
    }
    return iter;
  }

  /*\
   *  Calculate the zeros of the cubic a*z^3 + b*z^2 + c*z + d.
  \*/

  template <typename T_real, typename T_complex> void CubicT<T_real, T_complex>::find_roots()
  {
    T_real const & A = m_ABCD[0];
    T_real const & B = m_ABCD[1];
    T_real const & C = m_ABCD[2];
    T_real const & D = m_ABCD[3];
    m_nrts = m_iter = 0;
    m_cplx          = false;
    bool trpx{ false };  // local: the reported flags are recomputed afterwards
    // every degenerate branch below assigns only a subset of the roots: reset
    // them all, otherwise a second call to setup() leaks the previous result
    // through real_root1()/real_root2().
    m_r0 = m_r1 = m_r2 = 0;
    // special cases
    if ( A == 0 )
    {
      QuadraticT<T_real, T_complex> const qsolve( B, C, D );
      m_nrts = qsolve.num_roots();
      m_cplx = qsolve.complex_root();
      m_r0   = qsolve.real_root0();
      m_r1   = qsolve.real_root1();
      return;
    }
    if ( D == 0 )
    {
      QuadraticT<T_real, T_complex> const qsolve( A, B, C );
      m_nrts = qsolve.num_roots() + 1;
      m_cplx = qsolve.complex_root();
      m_r0   = qsolve.real_root0();
      m_r1   = qsolve.real_root1();
      m_r2   = 0;
      if ( !m_cplx )
      {  // reorder
        if ( m_r2 < m_r1 ) std::swap( m_r1, m_r2 );
        if ( m_r1 < m_r0 ) std::swap( m_r0, m_r1 );
        if ( m_r2 < m_r1 ) std::swap( m_r1, m_r2 );
      }
      return;
    }
    /*              _
    ||  ___ __ __ _| |___
    || (_-</ _/ _` | / -_)
    || /__/\__\__,_|_\___|
    */
    // x^3 + aa * x^2 + bb * x + cc
    T_real const aa = B / A;
    T_real const bb = C / A;
    T_real const cc = D / A;
    // scale Cubic Monic Polynomial
    T_real const absa = abs( aa );
    T_real const absb = sqrt( abs( bb ) );
    T_real const absc = cbrt( abs( cc ) );

    integer i_case = 0;  // c MAX
    if ( absa < absb )
    {
      if ( absc < absb ) i_case = 1;  // |a| < |b| and |b| < |c| --> b MAX
      // |a| < |b| <= |c| --> c MAX
    }
    else
    {
      if ( absc < absa ) i_case = 2;  // |b| <= |a| and |c| < |a| --> a MAX
      // |b| <= |a| < |c| --> c MAX
    }

    T_real scale = 0;
    T_real a[3];
    switch ( i_case )
    {
      case 0:
        scale = absc;
        a[2]  = aa / absc;
        a[1]  = ( bb / absc ) / absc;
        a[0]  = cc > 0 ? 1 : -1;
        break;
      case 1:
        scale = absb;
        a[2]  = aa / absb;
        a[1]  = bb > 0 ? 1 : -1;
        a[0]  = ( ( cc / absb ) / absb ) / absb;
        break;
      case 2:
        scale = absa;
        a[2]  = aa > 0 ? 1 : -1;
        a[1]  = ( bb / absa ) / absa;
        a[0]  = ( ( cc / absa ) / absa ) / absa;
        break;
    }

    /*
    ||   __ _ _  _ ___ ______
    ||  / _` | || / -_|_-<_-<
    ||  \__, |\_,_\___/__/__/
    ||  |___/
    */
    // Class1: a[0] = −1, −1 <= a[1],a[2] <= +1
    // Class2: a[0] = +1, −1 <= a[1],a[2] <= +1
    // Class3: a[1] = −1, −1 <= a[0],a[2] <= +1
    // Class4: a[1] = +1, −1 <= a[0],a[2] <= +1
    // Class5: a[2] = −1, −1 <= a[0],a[1] <= +1
    // Class6: a[2] = +1, −1 <= a[0],a[1] <= +1
    integer iclass = -1;
    switch ( i_case )
    {
      case 0: iclass = a[0] > 0 ? 2 : 1; break;
      case 1: iclass = a[1] > 0 ? 4 : 3; break;
      case 2: iclass = a[2] > 0 ? 6 : 5; break;
    }
    bool use_shifted = false;
    switch ( iclass )
    {
      case 1: m_r2 = guess1<T_real>( a ); break;
      case 2: m_r2 = guess2<T_real>( a ); break;
      case 3: m_r2 = guess3<T_real>( a ); break;
      case 4: m_r2 = guess4<T_real>( a ); break;
      case 5:
        m_r0 = a[1] - one_third<T_real>();
        m_r1 = a[0] + one_27th<T_real>();
        trpx = abs( m_r0 ) <= machine_eps<T_real>() && abs( m_r1 ) <= machine_eps<T_real>();  // check for triple root
        if ( trpx )
        {
          m_r0 = m_r1 = m_r2 = one_third<T_real>() * scale;
          m_nrts             = 3;
          return;
        }
        use_shifted = abs( m_r0 ) <= 0.01 && abs( m_r1 ) <= 0.01;
        m_r2        = guess5( a );
        break;
      case 6:
        m_r0 = a[1] - one_third<T_real>();
        m_r1 = a[0] - one_27th<T_real>();
        trpx = abs( m_r0 ) <= machine_eps<T_real>() && abs( m_r1 ) <= machine_eps<T_real>();  // check for triple root
        if ( trpx )
        {
          m_r0 = m_r1 = m_r2 = -one_third<T_real>() * scale;
          m_nrts             = 3;
          return;
        }
        use_shifted = abs( m_r0 ) <= 0.01 && abs( m_r1 ) <= 0.01;
        m_r2        = guess6( a );
        break;
    }

    /*
    ||          _
    ||  ___ ___| |_ _____
    || (_-</ _ \ \ V / -_)
    || /__/\___/_|\_/\___|
    */
    m_iter = 0;
    if ( use_shifted )
    {
      if ( iclass == 5 )
      {
        // a[2] == -1
        // y^3 + (a[1]-1/3)* y + (a[0]+a[1]/3-2/27), x = y+1/3
        m_r2 -= one_third<T_real>();  // shift guess
        m_iter = NewtonBisection<T_real>( 0, m_r0, a[0] + a[1] / 3 - two_27th<T_real>(), m_r2 );
        m_r2 += one_third<T_real>();  // unshift solution
      }
      else
      {
        // a[2] == 1
        // y^3 + (a[1]-1/3)* y + (a[0]-a[1]/3+2/27), x = y+1/3
        m_r2 += one_third<T_real>();  // shift guess
        m_iter = NewtonBisection<T_real>( 0, m_r0, a[0] - a[1] / 3 + two_27th<T_real>(), m_r2 );
        m_r2 -= one_third<T_real>();  // unshift solution
      }
    }
    else
    {
      m_iter = NewtonBisection<T_real>( a[2], a[1], a[0], m_r2 );
    }

    // scale root
    m_r2 *= scale;

    /*
    // deflate
    // x^3 + aa*x^2 + bb*x + cc
    //    = (x-r2)*(x^2+b1*x+b0)
    //    = x^3 + x^2 * ( b1 - r2 ) + x * ( b0 - b1*r2 ) - r2 * b0
    //
    //    aa == b1 - r2
    //    bb == b0 - b1*r2
    //    cc == -r2 * b0
    //
    //  Solve the overdetermined linear system:
    //
    //  / 0    1  \            / aa + r2 \
    //  |         |  / b0 \    |         |
    //  | 1   -r2 |  |    |  = |   bb    |
    //  |         |  \ b1 /    |         |
    //  \ -r2  0  /            \   cc    /
    //
    //  if |r2| < 1 then solve
    //
    //  / 0    1  \  / b0 \    / aa + r2 \
    //  |         |  |    | =  |         |
    //  \ -r2  0  /  \ b1 /    \   cc    /
    //
    //  otherwise solve
    //
    //  / 1   -r2 \  / b0 \   / bb \
    //  |         |  |    | = |    |
    //  \ -r2  0  /  \ b1 /   \ cc /
    */
    /*
    ..  Composite deflation, the same device `deflateQuarticPolynomial` uses for
    ..  the quartic.  Choosing between the forward and the backward formula on
    ..  the size of |r2| alone is not enough: for (x-1e30)^2 (x-1) it selects
    ..  b1 = -(cc/r2 + bb)/r2, where cc/r2 and bb cancel exactly, b1 collapses to
    ..  zero and the real double root comes back out as a purely imaginary pair.
    ..  Picking the branch from the term that dominates p at x = r2 keeps every
    ..  expression free of cancellation.
    */
    T_real b0, b1;
    if ( m_r2 == 0 )
    {
      // cc != 0 in this branch, so this can only come from an underflow
      b1 = aa + m_r2;
      b0 = bb + m_r2 * b1;
    }
    else
    {
      // the cross-over weights |a_k| |r2|^k are compared after dividing by
      // |r2|^3 when |r2| > 1, so that an extreme root cannot send them all to
      // infinity and make the comparison meaningless
      T_real const ar{ abs( m_r2 ) };
      T_real       w[4];
      if ( ar > 1 )
      {
        w[3] = 1;
        w[2] = abs( aa ) / ar;
        w[1] = ( abs( bb ) / ar ) / ar;
        w[0] = ( ( abs( cc ) / ar ) / ar ) / ar;
      }
      else
      {
        T_real const r2{ ar * ar };
        w[0] = abs( cc );
        w[1] = abs( bb ) * ar;
        w[2] = abs( aa ) * r2;
        w[3] = ar * r2;
      }
      integer i_cross{ 0 };
      for ( integer k{ 1 }; k <= 3; ++k )
        if ( w[k] > w[i_cross] ) i_cross = k;

      switch ( i_cross )
      {
        case 0:  // the constant term dominates: deflate forwards
          b1 = aa + m_r2;
          b0 = bb + m_r2 * b1;
          break;
        case 1:  // mixed: the leading pair forwards, the constant backwards
          b1 = aa + m_r2;
          b0 = -cc / m_r2;
          break;
        default:  // the leading terms dominate: deflate backwards
          b0 = -cc / m_r2;
          b1 = ( b0 - bb ) / m_r2;
          break;
      }
    }

    // solve quadratic polynomial
    QuadraticT<T_real, T_complex> const qsolve( T_real( 1 ), b1, b0 );
    m_nrts = qsolve.num_roots() + 1;
    m_cplx = qsolve.complex_root();
    m_r0   = qsolve.real_root0();
    m_r1   = qsolve.real_root1();

    if ( !m_cplx )
    {  // if real roots sort it!
      if ( m_r1 > m_r2 ) std::swap( m_r1, m_r2 );
      if ( m_r0 > m_r1 ) std::swap( m_r0, m_r1 );
      if ( m_r1 > m_r2 ) std::swap( m_r1, m_r2 );
    }
  }

  template <typename T_real, typename T_complex> void CubicT<T_real, T_complex>::info( ostream_type & s ) const
  {
    T_real const & A = m_ABCD[0];
    T_real const & B = m_ABCD[1];
    T_real const & C = m_ABCD[2];
    T_real const & D = m_ABCD[3];
    s << "poly a=" << A << " b=" << B << " c=" << C << " d=" << D << '\n'
      << "n. roots = " << m_nrts << '\n'
      << "complex  = " << ( m_cplx ? "YES" : "NO" ) << '\n'
      << "triple   = " << ( triple_root() ? "YES" : "NO" ) << '\n'
      << "double   = " << ( double_root() ? "YES" : "NO" ) << '\n';
    if ( m_cplx )
    {
      s << "x0 = (" << m_r0 << ',' << m_r1 << ")\n"
        << "x1 = (" << m_r0 << ',' << -m_r1 << ")\n";
      if ( m_nrts > 2 ) s << "x2 = " << m_r2 << '\n';
    }
    else
    {
      if ( m_nrts > 0 ) s << "x0 = " << m_r0 << '\n';
      if ( m_nrts > 1 ) s << "x1 = " << m_r1 << '\n';
      if ( m_nrts > 2 ) s << "x2 = " << m_r2 << '\n';
    }
    s << '\n';
  }

  template <typename T_real, typename T_complex> T_real CubicT<T_real, T_complex>::backward_error() const
  {
    T_real err{ 0 };
    for ( integer i{ 0 }; i < m_nrts; ++i )
    {
      T_real const e{ root_backward_error<T_real, T_complex>( m_ABCD, 3, root( i ) ) };
      if ( e > err ) err = e;
    }
    return err;
  }

  template <typename T_real, typename T_complex> bool CubicT<T_real, T_complex>::check( ostream_type & s ) const
  {
    if ( m_nrts <= 0 )
    {
      s << "no root computed\n";
      return true;
    }
    T_real const tol{ residual_tolerance<T_real>() };
    bool         ok{ true };
    for ( integer i{ 0 }; i < m_nrts; ++i )
    {
      T_complex const r{ root( i ) };
      T_real const    be{ root_backward_error<T_real, T_complex>( m_ABCD, 3, r ) };
      s << "|p(r" << i << ")| = " << abs( eval( r ) ) << ", backward error = " << be << '\n';
      ok = ok && be <= tol;
    }
    return ok;
  }

  template class CubicT<real_type, real_complex>;
#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  template class CubicT<quad_real, quad_complex>;
#endif

}  // namespace PolynomialRoots

// EOF: PolynomialRoots-2-Cubic.cc

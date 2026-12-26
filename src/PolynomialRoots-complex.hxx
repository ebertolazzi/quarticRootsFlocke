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

#pragma once

#ifndef POLYNOMIAL_ROOTS_COMPLEX_HXX
#define POLYNOMIAL_ROOTS_COMPLEX_HXX

namespace PolynomialRoots
{

  //! Lightweight complex number type used by the standard-precision solvers.
  class real_complex
  {
    real_type re = 0;
    real_type im = 0;

  public:
    //! Return the real part.
    //!
    //! \return the real part
    real_type const & real() const { return re; }
    //! Return the imaginary part.
    //!
    //! \return the imaginary part
    real_type const & imag() const { return im; }

    //! Build the zero complex number.
    real_complex() = default;

    //! Build a complex number from real and imaginary parts.
    //!
    //! \param[in] real_part  real part
    //! \param[in] imag_part  imaginary part
    real_complex( real_type real_part, real_type imag_part = 0 ) : re( real_part ), im( imag_part ) {}

    //! Return the absolute value of a real scalar.
    //!
    //! \param[in] x  input value
    //! \return absolute value of \p x
    static inline real_type abs_real( real_type x ) { return std::fabs( x ); }

    //! Add a real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator+=( real_type rhs )
    {
      re += rhs;
      return *this;
    }

    //! Add a complex number in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator+=( real_complex const & rhs )
    {
      re += rhs.re;
      im += rhs.im;
      return *this;
    }

    //! Subtract a real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator-=( real_type rhs )
    {
      re -= rhs;
      return *this;
    }

    //! Subtract a complex number in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator-=( real_complex const & rhs )
    {
      re -= rhs.re;
      im -= rhs.im;
      return *this;
    }

    //! Multiply by a real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator*=( real_type rhs )
    {
      re *= rhs;
      im *= rhs;
      return *this;
    }

    //! Multiply by a complex number in place.
    //!
    //! The arithmetic is carried out in `real_type`: routing it through
    //! `long double` used to buy extra precision only on the platforms where
    //! that type is wider than `double` (x86 Linux), making the results
    //! platform dependent at no benefit on arm64 and MSVC.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator*=( real_complex const & rhs )
    {
      real_type const a = re;
      real_type const b = im;
      real_type const c = rhs.re;
      real_type const d = rhs.im;

      re = a * c - b * d;
      im = a * d + b * c;

      return *this;
    }

    //! Divide by a real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator/=( real_type rhs )
    {
      re /= rhs;
      im /= rhs;
      return *this;
    }

    //! Divide by a complex number in place using Smith's scaled algorithm.
    //!
    //! Carried out in `real_type` for the same portability reason explained in
    //! `operator*=`.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline real_complex & operator/=( real_complex const & rhs )
    {
      real_type const a = re;
      real_type const b = im;
      real_type const c = rhs.re;
      real_type const d = rhs.im;

      real_type const abs_c = std::fabs( c );
      real_type const abs_d = std::fabs( d );

      if ( abs_c >= abs_d )
      {
        real_type const r   = d / c;
        real_type const den = c + d * r;

        re = ( a + b * r ) / den;
        im = ( b - a * r ) / den;
      }
      else
      {
        real_type const r   = c / d;
        real_type const den = d + c * r;

        re = ( a * r + b ) / den;
        im = ( b * r - a ) / den;
      }

      return *this;
    }
  };

#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Lightweight complex number type used by the high-precision solvers.
  class quad_complex
  {
    quad_real re = 0;
    quad_real im = 0;

  public:
    //! Return the real part.
    //!
    //! \return the real part
    quad_real const & real() const { return re; }
    //! Return the imaginary part.
    //!
    //! \return the imaginary part
    quad_real const & imag() const { return im; }

    //! Build the zero complex number.
    quad_complex() = default;

    //! Build a complex number from high-precision real and imaginary parts.
    //!
    //! \param[in] real_part  real part
    //! \param[in] imag_part  imaginary part
    quad_complex( quad_real const & real_part, quad_real const & imag_part ) : re( real_part ), im( imag_part ) {}

    //! Build a complex number from standard-precision parts.
    //!
    //! \param[in] real_part  real part
    //! \param[in] imag_part  imaginary part
    quad_complex( real_type real_part, real_type imag_part = 0 ) : re( real_part ), im( imag_part ) {}

    //! Promote a standard-precision complex number.
    //!
    //! \param[in] z  standard-precision complex number to promote
    explicit quad_complex( real_complex const & z ) : re( z.real() ), im( z.imag() ) {}

    //! Return the absolute value of a high-precision real scalar.
    //!
    //! \param[in] x  input value
    //! \return absolute value of \p x
    static inline quad_real abs_real( quad_real const & x ) { return x >= quad_real{ 0 } ? x : -x; }

    //! Add a high-precision real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator+=( quad_real const & rhs )
    {
      re += rhs;
      return *this;
    }

    //! Add a complex number in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator+=( quad_complex const & rhs )
    {
      re += rhs.re;
      im += rhs.im;
      return *this;
    }

    //! Subtract a high-precision real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator-=( quad_real const & rhs )
    {
      re -= rhs;
      return *this;
    }

    //! Subtract a complex number in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator-=( quad_complex const & rhs )
    {
      re -= rhs.re;
      im -= rhs.im;
      return *this;
    }

    //! Multiply by a high-precision real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator*=( quad_real const & rhs )
    {
      re *= rhs;
      im *= rhs;
      return *this;
    }

    //! Multiply by a complex number in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator*=( quad_complex const & rhs )
    {
      quad_real const a = re;
      quad_real const b = im;
      quad_real const c = rhs.re;
      quad_real const d = rhs.im;

      quad_real const real = a * c - b * d;
      quad_real const imag = a * d + b * c;

      re = real;
      im = imag;

      return *this;
    }

    //! Divide by a high-precision real scalar in place.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator/=( quad_real const & rhs )
    {
      re /= rhs;
      im /= rhs;
      return *this;
    }

    //! Divide by a complex number in place using a scaled algorithm.
    //!
    //! \param[in] rhs  right-hand side operand
    //! \return reference to `*this`
    inline quad_complex & operator/=( quad_complex const & rhs )
    {
      quad_real const a = re;
      quad_real const b = im;
      quad_real const c = rhs.re;
      quad_real const d = rhs.im;

      quad_real const abs_c = abs_real( c );
      quad_real const abs_d = abs_real( d );

      quad_real real;
      quad_real imag;

      if ( abs_c >= abs_d )
      {
        quad_real const r   = d / c;
        quad_real const den = c + d * r;

        real = ( a + b * r ) / den;
        imag = ( b - a * r ) / den;
      }
      else
      {
        quad_real const r   = c / d;
        quad_real const den = d + c * r;

        real = ( a * r + b ) / den;
        imag = ( b * r - a ) / den;
      }

      re = real;
      im = imag;

      return *this;
    }
  };
#endif

  //! Return the sum of two standard-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline real_complex operator+( real_complex const & a, real_complex const & b )
  { return { a.real() + b.real(), a.imag() + b.imag() }; }

  //! Return the sum of a standard-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline real_complex operator+( real_complex const & a, real_type b )
  { return { a.real() + b, a.imag() }; }

  //! Return the sum of a real scalar and a standard-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline real_complex operator+( real_type a, real_complex const & b )
  { return { a + b.real(), b.imag() }; }

  //! Return the difference of two standard-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline real_complex operator-( real_complex const & a, real_complex const & b )
  { return { a.real() - b.real(), a.imag() - b.imag() }; }

  //! Return the difference between a standard-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline real_complex operator-( real_complex const & a, real_type b )
  { return { a.real() - b, a.imag() }; }

  //! Return the difference between a real scalar and a standard-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline real_complex operator-( real_type a, real_complex const & b )
  { return { a - b.real(), -b.imag() }; }

  //! Return the additive inverse of a standard-precision complex value.
  //!
  //! \param[in] a  operand
  //! \return the additive inverse of \p a
  inline real_complex operator-( real_complex const & a )
  { return { -a.real(), -a.imag() }; }

  //! Return the product of two standard-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline real_complex operator*( real_complex const & a, real_complex const & b )
  {
    real_complex res{ a };
    res *= b;
    return res;
  }

  //! Return the product of a standard-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline real_complex operator*( real_complex const & a, real_type b )
  {
    real_complex res{ a };
    res *= b;
    return res;
  }

  //! Return the product of a real scalar and a standard-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline real_complex operator*( real_type a, real_complex const & b )
  { return { a * b.real(), a * b.imag() }; }

  //! Return the quotient of two standard-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline real_complex operator/( real_complex const & a, real_complex const & b )
  {
    real_complex res{ a };
    res /= b;
    return res;
  }

  //! Return the quotient of a standard-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline real_complex operator/( real_complex const & a, real_type b )
  {
    real_complex res{ a };
    res /= b;
    return res;
  }

  //! Return the quotient of a real scalar and a standard-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline real_complex operator/( real_type a, real_complex const & b )
  {
    real_complex res{ a, 0 };
    res /= b;
    return res;
  }

#if POLYNOMIAL_ROOTS_HAS_MULTIPRECISION
  //! Return the sum of two high-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline quad_complex operator+( quad_complex const & a, quad_complex const & b )
  { return { a.real() + b.real(), a.imag() + b.imag() }; }

  //! Return the sum of a high-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline quad_complex operator+( quad_complex const & a, quad_real const & b )
  { return { a.real() + b, a.imag() }; }

  //! Return the sum of a real scalar and a high-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the sum
  inline quad_complex operator+( quad_real const & a, quad_complex const & b )
  { return { a + b.real(), b.imag() }; }

  //! Return the difference of two high-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline quad_complex operator-( quad_complex const & a, quad_complex const & b )
  { return { a.real() - b.real(), a.imag() - b.imag() }; }

  //! Return the difference between a high-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline quad_complex operator-( quad_complex const & a, quad_real const & b )
  { return { a.real() - b, a.imag() }; }

  //! Return the difference between a real scalar and a high-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the difference
  inline quad_complex operator-( quad_real const & a, quad_complex const & b )
  { return { a - b.real(), -b.imag() }; }

  //! Return the additive inverse of a high-precision complex value.
  //!
  //! \param[in] a  operand
  //! \return the additive inverse of \p a
  inline quad_complex operator-( quad_complex const & a )
  { return { -a.real(), -a.imag() }; }

  //! Return the product of two high-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline quad_complex operator*( quad_complex const & a, quad_complex const & b )
  {
    quad_complex res{ a };
    res *= b;
    return res;
  }

  //! Return the product of a high-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline quad_complex operator*( quad_complex const & a, quad_real const & b )
  {
    quad_complex res{ a };
    res *= b;
    return res;
  }

  //! Return the product of a real scalar and a high-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the product
  inline quad_complex operator*( quad_real const & a, quad_complex const & b )
  { return { a * b.real(), a * b.imag() }; }

  //! Return the quotient of two high-precision complex values.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline quad_complex operator/( quad_complex const & a, quad_complex const & b )
  {
    quad_complex res{ a };
    res /= b;
    return res;
  }

  //! Return the quotient of a high-precision complex value and a real scalar.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline quad_complex operator/( quad_complex const & a, quad_real const & b )
  {
    quad_complex res{ a };
    res /= b;
    return res;
  }

  //! Return the quotient of a real scalar and a high-precision complex value.
  //!
  //! \param[in] a  left operand
  //! \param[in] b  right operand
  //! \return the quotient
  inline quad_complex operator/( quad_real const & a, quad_complex const & b )
  {
    quad_complex res{ a, quad_real{ 0 } };
    res /= b;
    return res;
  }

  //! Square root of a high-precision real number.
  //!
  //! \param[in] value  non-negative argument
  //! \return           \f$ \sqrt{value} \f$
  inline quad_real sqrt( quad_real const & value )
  {
    using boost::multiprecision::sqrt;
    return sqrt( value );
  }

  //! Cube root of a high-precision real number.
  //!
  //! \param[in] value  argument
  //! \return           \f$ \sqrt[3]{value} \f$
  inline quad_real cbrt( quad_real const & value )
  {
    using boost::multiprecision::cbrt;
    return cbrt( value );
  }

  //! Squared modulus \f$ |z|^2 \f$ of a high-precision complex number.
  //!
  //! The components are scaled by the larger of the two before squaring to
  //! avoid spurious overflow and underflow.
  //!
  //! \param[in] value  complex number \f$ z \f$
  //! \return           sum of the squares of the real and imaginary parts
  inline quad_real abs2( quad_complex const & value )
  {
    quad_real const ax = abs( value.real() );
    quad_real const ay = abs( value.imag() );

    if ( ax == quad_real{ 0 } ) return ay * ay;
    if ( ay == quad_real{ 0 } ) return ax * ax;

    quad_real const scale = ax >= ay ? ax : ay;
    quad_real const x     = value.real() / scale;
    quad_real const y     = value.imag() / scale;

    return ( x * x + y * y ) * scale * scale;
  }

  //! Euclidean norm \f$ \sqrt{x^2+y^2} \f$ of two high-precision reals,
  //! computed with scaling to avoid spurious overflow and underflow.
  //!
  //! \param[in] x  first component
  //! \param[in] y  second component
  //! \return       \f$ \sqrt{x^2+y^2} \f$
  inline quad_real hypot( quad_real const & x, quad_real const & y )
  {
    quad_real const ax = abs( x );
    quad_real const ay = abs( y );

    if ( ax == quad_real{ 0 } ) return ay;
    if ( ay == quad_real{ 0 } ) return ax;

    quad_real const scale = ax >= ay ? ax : ay;
    quad_real const X     = x / scale;
    quad_real const Y     = y / scale;

    return sqrt( X * X + Y * Y ) * scale;
  }

  //! Modulus of a high-precision complex number.
  //!
  //! \param[in] value  complex number
  //! \return           modulus of \p value
  inline quad_real abs( quad_complex const & value )
  { return boost::math::hypot( value.real(), value.imag() ); }
#endif

  //! Modulus of a standard-precision complex number.
  //!
  //! \param[in] value  complex number
  //! \return           modulus of \p value
  inline real_type abs( real_complex const & value )
  { return std::hypot( value.real(), value.imag() ); }

  //! Squared modulus of a standard-precision complex number.
  //!
  //! \param[in] value  complex number \f$ z \f$
  //! \return           sum of the squares of the real and imaginary parts
  inline real_type abs2( real_complex const & value )
  { return value.real() * value.real() + value.imag() * value.imag(); }

}  // namespace PolynomialRoots

#endif

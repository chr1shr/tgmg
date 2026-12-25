#ifndef VEC_MAT_HH
#define VEC_MAT_HH

#include <cmath>

#include "tgmg.hh"

/** \brief A vector with two components, for problems that have two unknowns at each
 * grid point. */
struct vec {
    double x,y;
    vec() {}
    vec(double a) : x(a), y(a) {}
    vec(double x_,double y_) : x(x_), y(y_) {}
    inline vec& operator+=(const vec &v) {x+=v.x;y+=v.y;return *this;}
};

inline vec operator+(const vec &u,const vec &v) {return vec(u.x+v.x,u.y+v.y);}
inline vec operator-(const vec &u,const vec &v) {return vec(u.x-v.x,u.y-v.y);}
inline vec operator*(double a,const vec &v) {return vec(a*v.x,a*v.y);}

/** Returns the square of the size of a vector, which TGMG uses to measure the
 * residual. */
inline double mod_sq(const vec &v) {return v.x*v.x+v.y*v.y;}

/** Returns the magnitude of a vector, which TGMG uses when saving a field to a
 * file. */
inline float float_output(const vec &v) {return sqrt(mod_sq(v));}

/** \brief A two by two matrix, which contains the terms that connect the unknowns at
 * one grid point to those at another. The entries are a and b on the first row, and c
 * and d on the second row.
 * \tparam T the data type of the entries. */
template<class T>
struct mat_type {
    T a,b,c,d;
    mat_type() {}
    mat_type(double e) : a(e), b(0), c(0), d(e) {}
    mat_type(double a_,double b_,double c_,double d_) : a(a_), b(b_), c(c_), d(d_) {}
    /** Converts from a matrix with a different precision. */
    template<class U>
    explicit mat_type(const mat_type<U> &p) : a(p.a), b(p.b), c(p.c), d(p.d) {}
    inline mat_type& operator+=(const mat_type &p) {
        a+=p.a;b+=p.b;c+=p.c;d+=p.d;
        return *this;
    }
};

// The usual matrix type, and a single-precision version that can be used to make
// V-cycles faster
typedef mat_type<double> mat;
typedef mat_type<float> matf;

template<class T>
inline mat_type<T> operator+(const mat_type<T> &p,const mat_type<T> &q) {
    return mat_type<T>(p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d);
}
template<class T>
inline mat_type<T> operator*(double e,const mat_type<T> &p) {
    return mat_type<T>(e*p.a,e*p.b,e*p.c,e*p.d);
}
template<class T>
inline vec operator*(const mat_type<T> &p,const vec &v) {
    return vec(p.a*v.x+p.b*v.y,p.c*v.x+p.d*v.y);
}

/** Returns a number multiplied by the inverse of a matrix. */
template<class T>
inline mat_type<T> operator/(double e,const mat_type<T> &p) {
    const double f=e/(double(p.a)*p.d-double(p.b)*p.c);
    return mat_type<T>(f*p.d,-f*p.b,-f*p.c,f*p.a);
}

// Descriptions of how to access the components of the data types. These are only needed
// for solving exactly on the coarsest grid, and for the functions in tgmg_debug.cc that
// check a problem class.
template<> struct tgmg_lapack_type<vec> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const vec &v,int i,int j) {return i==0?v.x:v.y;}
    static inline void set(vec &v,int i,double e) {(i==0?v.x:v.y)=e;}
};
template<class T> struct tgmg_lapack_type<mat_type<T> > {
    typedef T scalar;
    static const int size=2;
    static inline T get(const mat_type<T> &p,int i,int j) {
        return i==0?(j==0?p.a:p.b):(j==0?p.c:p.d);
    }
};

#endif

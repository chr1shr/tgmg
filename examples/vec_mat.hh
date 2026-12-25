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
 * and d on the second row. */
struct mat {
    double a,b,c,d;
    mat() {}
    mat(double e) : a(e), b(0), c(0), d(e) {}
    mat(double a_,double b_,double c_,double d_) : a(a_), b(b_), c(c_), d(d_) {}
    inline mat& operator+=(const mat &p) {a+=p.a;b+=p.b;c+=p.c;d+=p.d;return *this;}
};

inline mat operator+(const mat &p,const mat &q) {
    return mat(p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d);
}
inline mat operator*(double e,const mat &p) {return mat(e*p.a,e*p.b,e*p.c,e*p.d);}
inline vec operator*(const mat &p,const vec &v) {
    return vec(p.a*v.x+p.b*v.y,p.c*v.x+p.d*v.y);
}

/** Returns a number multiplied by the inverse of a matrix. */
inline mat operator/(double e,const mat &p) {
    const double f=e/(p.a*p.d-p.b*p.c);
    return mat(f*p.d,-f*p.b,-f*p.c,f*p.a);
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
template<> struct tgmg_lapack_type<mat> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const mat &p,int i,int j) {
        return i==0?(j==0?p.a:p.b):(j==0?p.c:p.d);
    }
};

#endif

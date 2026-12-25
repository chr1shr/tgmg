#ifndef MULTI_VEC_HH
#define MULTI_VEC_HH

#include <cmath>

/** \brief A data type for solving several linear systems that have the same matrix.
 *
 * It contains one number for each of the systems. By using this for the source term
 * and the solution, TGMG will solve all of the systems at the same time.
 * \tparam N the number of systems. */
template<int N>
struct multi_vec {
    double v[N];
    multi_vec() {}
    multi_vec(double a) {for(int k=0;k<N;k++) v[k]=a;}
    /** Returns a reference to the number for one of the systems. */
    inline double& operator[](int k) {return v[k];}
    inline const double& operator[](int k) const {return v[k];}
    inline multi_vec& operator+=(const multi_vec &a) {
        for(int k=0;k<N;k++) v[k]+=a.v[k];
        return *this;
    }
};

template<int N>
inline multi_vec<N> operator+(const multi_vec<N> &a,const multi_vec<N> &b) {
    multi_vec<N> c;
    for(int k=0;k<N;k++) c.v[k]=a.v[k]+b.v[k];
    return c;
}

template<int N>
inline multi_vec<N> operator-(const multi_vec<N> &a,const multi_vec<N> &b) {
    multi_vec<N> c;
    for(int k=0;k<N;k++) c.v[k]=a.v[k]-b.v[k];
    return c;
}

template<int N>
inline multi_vec<N> operator*(double a,const multi_vec<N> &b) {
    multi_vec<N> c;
    for(int k=0;k<N;k++) c.v[k]=a*b.v[k];
    return c;
}

/** Returns the sum of the squares of the numbers. TGMG uses this to measure the size
 * of the residual, and so it will iterate until all of the systems have
 * converged. */
template<int N>
inline double mod_sq(const multi_vec<N> &a) {
    double s=0;
    for(int k=0;k<N;k++) s+=a.v[k]*a.v[k];
    return s;
}

#endif

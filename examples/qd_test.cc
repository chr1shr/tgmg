// This is an example that uses numbers with more precision than the double data type.
// It makes use of the QD library by Y. Hida, X. S. Li, and D. H. Bailey, which has the
// dd_real and qd_real data types with approximately 32 and 64 digits of precision.
//
// It solves the Poisson equation -grad^2 u=f on the unit square with u=0 on the
// boundary. The finite-difference method has an error that is proportional to h^2,
// where h is the grid spacing, and so on its own it would need an enormous grid to make
// use of the extra digits. However, for a smooth solution the error is a series of
// h^2, h^4, h^6, and so on. By solving on a sequence of grids, Richardson
// extrapolation can remove these terms one at a time. The accuracy is then limited by
// the precision of the numbers.

#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include <qd/qd_real.h>
#include "tgmg.cc"

// TGMG needs to measure the size of a number. This only has to be approximate, and so it
// can be done in double precision.
inline double mod_sq(const dd_real &a) {const double d=to_double(a);return d*d;}
inline double mod_sq(const qd_real &a) {const double d=to_double(a);return d*d;}

// Functions to convert a double, and to set a value of pi
inline double to_double(double a) {return a;}
inline void set_pi(double &a) {a=3.14159265358979323846;}
inline void set_pi(dd_real &a) {a=dd_real::_pi;}
inline void set_pi(qd_real &a) {a=qd_real::_pi;}

/** \brief The linear system for the Poisson equation, multiplied by h^2.
 *
 * The matrix entries are then 4 and -1, and since these and the reciprocal of 4 are
 * exact in double precision, there is no need for the entries to use the same data type
 * as the solution. The matrices on the coarse grids are rounded to double precision,
 * but this has no effect on the accuracy, since they only provide corrections.
 * \tparam V the data type of the source and solution. */
template<class V>
struct poisson : public tgmg_five_point<poisson<V>,V,double> {
    poisson(int m) : tgmg_five_point<poisson<V>,V,double>(m,m,false,false) {}
    inline double a_cc(int i,int ij) {return 4;}
    inline double a_cl(int i,int ij) {return -1;}
    inline double a_cr(int i,int ij) {return -1;}
    inline double a_dc(int i,int ij) {return -1;}
    inline double a_uc(int i,int ij) {return -1;}
};

/** Solves the Poisson equation, and finds the solution at the center of the square.
 * \param[in] n the number of grid cells in each direction.
 * \return The solution at the center. */
template<class V>
V solve(int n) {
    const int m=n-1;
    poisson<V> p(m);
    V pi;
    set_pi(pi);

    // Set the source term to sin(pi*x)*sin(pi*y)*exp(cos(pi*x)*cos(pi*y))
    std::vector<V> s(m),c(m);
    for(int i=0;i<m;i++) {
        const V x=V(i+1.)*pi/V(double(n));
        s[i]=sin(x);c[i]=cos(x);
    }
    const V hh=V(1.)/(V(double(n))*V(double(n)));
#pragma omp parallel for
    for(int j=0;j<m;j++) for(int i=0;i<m;i++)
        p.b[i+m*j]=hh*s[i]*s[j]*exp(c[i]*c[j]);

    // Solve until the residual is close to the precision of the data type
    const double eps=to_double(std::numeric_limits<V>::epsilon());
    p.acc=eps*eps;
    tgmg<poisson<V> > mg(p,p.b,p.z);
    mg.verbose=0;
    mg.setup();
    if(!mg.solve_v_cycle()) puts("Did not converge");
    return p.z[(m/2)*(m+1)];
}

/** Solves the Poisson equation on a sequence of grids, using Richardson extrapolation
 * to combine the results.
 * \param[in] g the number of grid cells in each direction for each grid.
 * \param[out] sol the solution at the center on each grid.
 * \param[out] ext the extrapolated value from each grid and the ones before it. */
template<class V>
void extrapolate(const std::vector<int> &g,std::vector<V> &sol,std::vector<V> &ext) {
    std::vector<V> t;
    for(int k=0;k<int(g.size());k++) {
        sol.push_back(solve<V>(g[k]));
        t.push_back(sol[k]);

        // Use the results from the previous grids to remove successive terms in the
        // error
        for(int j=k-1;j>=0;j--) {
            const V a=V(double(g[k]))/V(double(g[j]));
            t[j]=t[j+1]+(t[j+1]-t[j])/(a*a-V(1.));
        }
        ext.push_back(t[0]);
    }
}

int main() {

    // Use grids with 4, 6, 8, 12, 16, 24, ..., 512 cells in each direction
    std::vector<int> g(1,4);
    for(int k=4;k<512;k*=2) {
        g.push_back(k+k/2);
        g.push_back(2*k);
    }
    const int l=g.size();

    // Solve using each data type
    std::vector<double> u,ue;
    std::vector<dd_real> v,ve;
    std::vector<qd_real> w,we;
    extrapolate(g,u,ue);
    extrapolate(g,v,ve);
    extrapolate(g,w,we);

    // Print the differences from the most accurate value
    const qd_real &ex=we[l-1];
    puts("         Error without  Error with extrapolation\n"
         "  Grid   extrapolation  double    dd_real   qd_real");
    for(int k=0;k<l-1;k++)
        printf("%3d^2  %-15.1e%-10.1e%-10.1e%.1e\n",g[k],fabs(to_double(w[k]-ex)),
               fabs(to_double(ue[k]-ex)),fabs(to_double(ve[k]-ex)),
               fabs(to_double(we[k]-ex)));

    // Print the solution, using the digits that the extrapolation has converged to
    char buf[64];
    ex.write(buf,64,34);
    printf("\nSolution at the center:\n%s\n",buf);
}

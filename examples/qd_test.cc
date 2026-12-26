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
// the precision of the numbers. The results are compared to a series for the exact
// solution.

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

/** Calculates the exact solution at the center of the square. Expanding the exponential
 * as a power series gives terms sin(pi*x)*cos(pi*x)^k*sin(pi*y)*cos(pi*y)^k/k!. The part
 * that depends on x is a sum of s[p]*sin(p*pi*x), and similarly for y. For the source
 * term sin(p*pi*x)*sin(q*pi*y), the solution is the same function divided by
 * pi^2*(p^2+q^2).
 * \return The solution at the center. */
qd_real exact() {

    // This many terms are enough for the precision of the qd_real data type
    const int kmax=60;
    std::vector<qd_real> s(kmax+3,qd_real(0.)),t;
    qd_real u=0.,fac=1.;
    s[1]=1.;
    for(int k=0;k<kmax;k++) {

        // Only the odd values of p and q contribute at the center, where the sine
        // functions are either 1 or -1
        for(int p=1;p<=k+1;p+=2) for(int q=1;q<=k+1;q+=2) {
            const qd_real v=s[p]*s[q]/(fac*double(p*p+q*q));
            if((p/2+q/2)%2==0) u+=v;else u-=v;
        }

        // Multiply by cos(pi*x)/(k+1) to get the next term
        t=s;
        for(int p=1;p<=k+2;p++) s[p]=0.5*(t[p-1]+t[p+1]);
        fac*=k+1.;
    }
    return u/(qd_real::_pi*qd_real::_pi);
}

int main() {

    // Use grids with 8, 10, 12, 14, 16, 20, 24, 28, ..., 512 cells in each direction
    std::vector<int> g;
    for(int k=8;k<512;k*=2) for(int l=4;l<8;l++) g.push_back(k*l/4);
    g.push_back(512);
    const int l=g.size();

    // Solve using each data type
    std::vector<double> u,ue;
    std::vector<dd_real> v,ve;
    std::vector<qd_real> w,we;
    extrapolate(g,u,ue);
    extrapolate(g,v,ve);
    extrapolate(g,w,we);

    // Print the differences from the exact solution
    const qd_real ex=exact();
    puts("         Error without  Error with extrapolation\n"
         "  Grid   extrapolation  double    dd_real   qd_real");
    for(int k=0;k<l;k++)
        printf("%3d^2  %-15.1e%-10.1e%-10.1e%.1e\n",g[k],fabs(to_double(w[k]-ex)),
               fabs(to_double(ue[k]-ex)),fabs(to_double(ve[k]-ex)),
               fabs(to_double(we[k]-ex)));

    // Print the best result from each data type, and the exact solution
    char buf[80];
    puts("\nSolution at the center:");
    printf("double   %.16e\n",ue[l-1]);
    ve[l-1].write(buf,80,32);printf("dd_real  %s\n",buf);
    we[l-1].write(buf,80,64);printf("qd_real  %s\n",buf);
    ex.write(buf,80,64);printf("exact    %s\n",buf);
}

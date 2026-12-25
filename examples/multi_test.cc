// This is an example that solves several linear systems that have the same matrix but
// different source terms. All of the systems are solved at the same time, by using a
// data type that contains one number for each system. This is faster than solving them
// one after another, since the matrix entries are only calculated or read once, and the
// processor can work on several systems with a single instruction.

#include <cmath>
#include <cstdio>
#include <ctime>
#ifdef _OPENMP
#include "omp.h"
#endif

#include "tgmg.cc"
#include "multi_vec.hh"

// The number of systems
const int N=8;

// Grid dimensions. The points on the boundary are not included, since the solution is
// known there.
const int m=1023,n=1023;

/** \brief The linear system for the Poisson equation -grad^2 u=f on the unit square,
 * with u=0 on the boundary. The matrix entries are numbers in all cases.
 * \tparam V the data type of the source and solution. */
template<class V>
struct poisson : public tgmg_five_point<poisson<V>,V,double> {
    const double hxx,hyy;
    poisson() : tgmg_five_point<poisson<V>,V,double>(m,n,false,false), hxx((m+1.)*(m+1.)),
        hyy((n+1.)*(n+1.)) {}
    inline double a_cc(int i,int ij) {return 2*(hxx+hyy);}
    inline double a_cl(int i,int ij) {return -hxx;}
    inline double a_cr(int i,int ij) {return -hxx;}
    inline double a_dc(int i,int ij) {return -hyy;}
    inline double a_uc(int i,int ij) {return -hyy;}
};

/** The source terms, which are Gaussians that are centered at different positions on a
 * circle.
 * \param[in] k the system to consider.
 * \param[in] (i,j) the grid point. */
double source(int k,int i,int j) {
    const double t=k*2*3.14159265358979323846/N,
                 x=(i+1.)/(m+1)-0.5-0.3*cos(t),y=(j+1.)/(n+1)-0.5-0.3*sin(t);
    return exp(-200*(x*x+y*y));
}

/** Returns the wall clock time in seconds. */
double wtime() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return double(clock())/CLOCKS_PER_SEC;
#endif
}

int main() {
    int k,l;

    // Set up a solver for all of the systems together, and another for a single system
    poisson<multi_vec<N> > pa;
    poisson<double> p;
    tgmg<poisson<multi_vec<N> > > mga(pa,pa.b,pa.z);
    tgmg<poisson<double> > mg(p,p.b,p.z);
    mga.verbose=2;
    mg.verbose=0;
    mga.setup();
    mg.setup();

    // Solve all of the systems together
#pragma omp parallel for private(k)
    for(int j=0;j<n;j++) for(int i=0;i<m;i++)
        for(k=0;k<N;k++) pa.b[i+m*j][k]=source(k,i,j);
    double t0=wtime();
    mga.solve_v_cycle();
    const double ta=wtime()-t0;

    // Solve the systems one at a time, and find the maximum difference from the
    // previous solutions
    double ts=0,e=0;
    for(l=0;l<N;l++) {
#pragma omp parallel for
        for(int j=0;j<n;j++) for(int i=0;i<m;i++) p.b[i+m*j]=source(l,i,j);
        mg.clear_z();
        t0=wtime();
        mg.solve_v_cycle();
        ts+=wtime()-t0;
        for(k=0;k<m*n;k++) {
            const double d=fabs(p.z[k]-pa.z[k][l]);
            if(d>e) e=d;
        }
    }
    printf("Maximum difference between the solutions: %.3g\n"
           "Time to solve all together: %.1f ms\n"
           "Time to solve one at a time: %.1f ms\n",e,1e3*ta,1e3*ts);
}

// This is an example that solves the Poisson equation on square grids with a range of
// different sizes. It shows that the V-cycles work well for any size, and not only for
// those related to powers of two, by printing the digits of convergence per V-cycle for
// three types of boundary condition. The first and last sizes can be given as command
// line arguments.

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "tgmg.hh"
#include "poisson_fd.hh"
#include "poisson_fem.hh"

/** The source term, which is a Gaussian.
 * \param[in] (x,y) the position. */
inline double source(double x,double y) {
    x-=0.4;y-=0.65;
    return exp(-50*(x*x+y*y));
}

/** Applies V-cycles until the residual is 10^8 times smaller, starting from zero.
 * \param[in] mg the multigrid solver.
 * \return The average number of digits of convergence per V-cycle. */
template<class T>
double digits(T &mg) {
    mg.verbose=0;
    mg.setup();
    mg.clear_z();
    const double r0=mg.l2_error();
    double r=r0;
    int k=0;
    while(r>1e-16*r0&&k<100) {
        mg.v_cycle();
        r=mg.l2_error();
        k++;
    }

    // The l2_error function returns a mean square, so this is for its square root
    return 0.5*log10(r0/r)/k;
}

/** Solves the Poisson equation on the unit square using finite differences, where the
 * solution is zero on the boundary.
 * \param[in] m the number of grid points in each direction.
 * \return The average number of digits of convergence per V-cycle. */
double fixed_value(int m) {
    const double h=1./(m-1);
    poisson_fd p(m,m,0,1,0,1);
    for(int j=0,ij=0;j<m;j++) for(int i=0;i<m;i++,ij++)
        p.b[ij]=p.edge(i,ij)?0:source(i*h,j*h);
    tgmg<poisson_fd,double,double> mg(p,p.b,p.z);
    return digits(mg);
}

/** Solves the Poisson equation on the unit square using finite elements, where the
 * solution either has zero slope at the boundary, or is periodic.
 * \param[in] m the number of grid points in each direction.
 * \param[in] prd whether to use periodic boundaries.
 * \return The average number of digits of convergence per V-cycle. */
double finite_element(int m,bool prd) {
    const double h=1./(prd?m:m-1);
    double s=0,w=0;
    poisson_fem p(m,m,prd,prd,true,h,h);

    // The equations at the edges are scaled by the same factor as the central matrix
    // entry
    for(int j=0,ij=0;j<m;j++) for(int i=0;i<m;i++,ij++) {
        p.b[ij]=p.a_cc(i,ij)*source(i*h,j*h);
        s+=p.b[ij];
        w+=p.a_cc(i,ij);
    }

    // There is only a solution if the source terms sum to zero, so subtract a constant
    for(int j=0,ij=0;j<m;j++) for(int i=0;i<m;i++,ij++) p.b[ij]-=s/w*p.a_cc(i,ij);
    tgmg<poisson_fem,double,double> mg(p,p.b,p.z);
    return digits(mg);
}

int main(int argc,char **argv) {
    const int l=argc>1?atoi(argv[1]):128,u=argc>2?atoi(argv[2]):l+16;
    if(l<4||u<l) {
        fputs("Syntax: ./size_test [<first size> [<last size>]]\nThe sizes must be four or more\n",stderr);
        return 1;
    }

    // Solve the three problems on each grid, and find the lowest and highest rates
    double lo[3]={1e9,1e9,1e9},hi[3]={0,0,0};
    puts("       Digits of convergence per V-cycle\n"
         " Size  Fixed value  Zero slope  Periodic");
    for(int m=l;m<=u;m++) {
        const double d[3]={fixed_value(m),finite_element(m,false),finite_element(m,true)};
        printf("%5d  %8.3f  %11.3f  %9.3f\n",m,d[0],d[1],d[2]);
        for(int k=0;k<3;k++) {
            if(d[k]<lo[k]) lo[k]=d[k];
            if(d[k]>hi[k]) hi[k]=d[k];
        }
    }
    printf("\nLowest %8.3f  %11.3f  %9.3f\nHighest%8.3f  %11.3f  %9.3f\n",
           lo[0],lo[1],lo[2],hi[0],hi[1],hi[2]);
}

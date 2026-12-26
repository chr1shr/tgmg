// This is an example that compares V-cycles to two alternatives: W-cycles, which visit
// the coarse grids more often, and full multigrid, which solves the problem on
// successively finer grids. The first part tests the convergence for the equation
// -div(c grad u)=f, where the coefficient c is larger inside several circles. The second
// part tests how many cycles are needed for the Poisson equation until the error is only
// due to the grid.

#include <cmath>
#include <cstdio>
#include <ctime>
#include <vector>
#ifdef _OPENMP
#include "omp.h"
#endif

#include "tgmg.cc"
#include "poisson_fd.hh"

const double pi=3.14159265358979323846;

/** Returns the wall clock time in seconds. */
double wtime() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return double(clock())/CLOCKS_PER_SEC;
#endif
}

/** Calculates the coefficient.
 * \param[in] (x,y) the position in the unit square.
 * \param[in] cc the value inside the circles. It is one outside them. */
double coefficient(double x,double y,double cc) {
    const int num=8;
    const double c[num][3]={{0.25,0.72,0.13},{0.62,0.78,0.09},{0.83,0.6,0.07},
                            {0.52,0.5,0.1},{0.2,0.38,0.08},{0.36,0.18,0.07},
                            {0.72,0.26,0.14},{0.82,0.86,0.05}};
    for(int k=0;k<num;k++) {
        const double dx=x-c[k][0],dy=y-c[k][1];
        if(dx*dx+dy*dy<c[k][2]*c[k][2]) return cc;
    }
    return 1;
}

/** Fills in the matrix and the source term, using bilinear finite elements in the same
 * way as in the mat_test example. The source term is f=1, and u=0 on the boundary.
 * \param[in] p the matrix.
 * \param[in] cc the coefficient inside the circles. */
void fill(tgmg_matrix<> &p,double cc) {
    const int m=p.m,n=p.n;
    const double h=1./(m+1);
    for(int j=0;j<=n;j++) for(int i=0;i<=m;i++) {
        const double c=coefficient((i+0.5)*h,(j+0.5)*h,cc);
        for(int k=0;k<4;k++) {
            const int ki=i-1+(k&1),kj=j-1+(k>>1);
            if(ki<0||ki>=m||kj<0||kj>=n) continue;
            for(int l=0;l<4;l++) {
                const int di=(l&1)-(k&1),dj=(l>>1)-(k>>1);
                p.a(ki,kj,di,dj)+=c/6.*((di==0?1:-1)*(dj==0?2:1)
                                       +(di==0?2:1)*(dj==0?1:-1));
            }
            p.b[ki+m*kj]+=0.25*h*h;
        }
    }
}

/** Measures how quickly the residual decreases, until it is reduced by a factor of 10^8.
 * \param[in] mg the solver.
 * \param[in] type the type of cycle (0: V-cycle, 1: W-cycle, 2: full multigrid followed
 *                 by a V-cycle, as in the solve_full_multigrid function). */
void convergence(tgmg<tgmg_matrix<> > &mg,int type) {
    mg.use_w_cycle(type==1);
    mg.clear_z();
    const double r0=mg.l2_error();
    double r=r0,t=0;
    int k=0;
    while(k<100&&r>1e-16*r0) {
        const double t0=wtime();
        if(type==2) mg.fmg_pre();
        mg.v_cycle();
        t+=wtime()-t0;
        r=mg.l2_error();
        k++;
    }
    const double d=0.5*log10(r0/r);
    printf("  %6.3f %6.2f %6.1f",d/k,1e3*t/k,d/t);
}

/** Finds the maximum error.
 * \param[in] p the linear system.
 * \param[in] u the exact solution. */
double max_error(poisson_fd &p,const std::vector<double> &u) {
    double e=0;
    for(int ij=0;ij<p.mn;ij++) e=fmax(e,fabs(p.z[ij]-u[ij]));
    return e;
}

int main() {
    puts("Digits per cycle, time per cycle in ms, and digits per second\n"
         "Coefficient  V-cycle                 W-cycle                 "
         "Full multigrid + V-cycle");
    for(double cc=1;cc<2000;cc*=10) {
        tgmg_matrix<> p(1023,1023);
        fill(p,cc);
        tgmg<tgmg_matrix<> > mg(p,p.b,p.z);
        mg.verbose=0;
        mg.setup();
        printf("%-10g",cc);
        for(int type=0;type<3;type++) convergence(mg,type);
        putchar('\n');
    }

    // Solve the Poisson equation grad^2 u=f when the exact solution is
    // u=sin(pi*x)*sin(pi*y)*exp(x*y), starting from zero. Print the maximum error
    // after each cycle, compared to the error in the exact solution of the linear system.
    puts("\nError after each cycle relative to the error due to the grid\n"
         "Grid     Starting with      1st      2nd      3rd      4th      5th      6th");
    for(int m=129;m<=2049;m=2*m-1) {
        const double h=1./(m-1);
        poisson_fd p(m,m,0,1,0,1);
        std::vector<double> u(p.mn);
        for(int ij=0;ij<p.mn;ij++) {
            const int i=ij%m,j=ij/m;
            const double x=i*h,y=j*h,sx=sin(pi*x),sy=sin(pi*y),
                         cx=pi*cos(pi*x),cy=pi*cos(pi*y),e=exp(x*y);
            u[ij]=p.edge(i,ij)?0:sx*sy*e;
            p.b[ij]=p.edge(i,ij)?0:e*((x*x+y*y-2*pi*pi)*sx*sy+2*y*cx*sy+2*x*sx*cy);
        }

        // Do plenty of V-cycles to find the error due to the grid
        tgmg<poisson_fd> mg(p,p.b,p.z);
        mg.verbose=0;
        mg.setup();
        mg.clear_z();
        for(int k=0;k<12;k++) mg.v_cycle();
        const double e0=max_error(p,u);

        // Compare V-cycles to one use of full multigrid followed by V-cycles
        for(int type=0;type<2;type++) {
            if(type==0) printf("%4d^2   V-cycle         ",m);
            else printf("         Full multigrid  ");
            mg.clear_z();
            for(int k=0;k<6;k++) {
                if(type==1&&k==0) mg.fmg_pre();
                else mg.v_cycle();
                printf("%9.3g",max_error(p,u)/e0);
            }
            putchar('\n');
        }
    }
}

// This is an example that compares multigrid to three simpler iterative methods: the
// Jacobi method, the Gauss-Seidel method, and successive over-relaxation (SOR). It solves
// the Poisson equation -grad^2 u=f on the square -1<x<1, -1<y<1 with u=0 on the boundary.
// The source term f is 1 if |x|<0.5 and |y|<0.5, and is 0 otherwise.

#include <cmath>
#include <cstdio>
#include <ctime>
#include <vector>
#ifdef _OPENMP
#include "omp.h"
#endif

#include "tgmg.cc"

const double pi=3.14159265358979323846;

/** \brief The linear system for the Poisson equation, multiplied by h^2. The points on
 * the boundary are not part of the grid. */
struct poisson : public tgmg_five_point<poisson> {
    poisson(int N) : tgmg_five_point<poisson>(N-1,N-1,false,false) {
        const double h=2./N;
        for(int j=0;j<n;j++) for(int i=0;i<m;i++) {
            const double x=-1+h*(i+1),y=-1+h*(j+1);
            b[i+m*j]=fabs(x)<0.5&&fabs(y)<0.5?h*h:0;
        }
    }
    inline double a_cc(int i,int ij) {return 4;}
    inline double a_cl(int i,int ij) {return -1;}
    inline double a_cr(int i,int ij) {return -1;}
    inline double a_dc(int i,int ij) {return -1;}
    inline double a_uc(int i,int ij) {return -1;}
};

/** The spectral radius of the Jacobi method, which is the factor that it reduces the
 * error by in each iteration.
 * \param[in] N the number of grid cells in each direction. */
inline double rho_jacobi(int N) {return cos(pi/N);}

/** The value of the relaxation parameter for which SOR converges the fastest.
 * \param[in] N the number of grid cells in each direction. */
inline double best_omega(int N) {
    const double rho=rho_jacobi(N);
    return 2/(1+sqrt(1-rho*rho));
}

/** Returns the wall clock time in seconds. */
double wtime() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return double(clock())/CLOCKS_PER_SEC;
#endif
}

/** Applies a number of iterations of a method.
 * \param[in] mg the solver.
 * \param[in] type the method (0: Jacobi, 1: Gauss-Seidel, 2: SOR, 3: V-cycles).
 * \param[in] k the number of iterations.
 * \param[in] omega the relaxation parameter for SOR. */
void iterate(tgmg<poisson> &mg,int type,int k,double omega) {
    for(int l=0;l<k;l++) switch(type) {
        case 0: mg.jacobi();break;
        case 1: mg.gauss_seidel();break;
        case 2: mg.sor(omega);break;
        case 3: mg.v_cycle();
    }
}

/** Finds the maximum difference between the solution and a reference solution.
 * \param[in] p the linear system.
 * \param[in] s the reference solution. */
double max_error(poisson &p,const std::vector<double> &s) {
    double e=0;
    for(int ij=0;ij<p.mn;ij++) e=fmax(e,fabs(p.z[ij]-s[ij]));
    return e;
}

int main() {
    const char *name[4]={"Jacobi","Gauss-Seidel","SOR","V-cycles"};

    // Solve on a 65 by 65 grid, using the library functions that do iterations until the
    // residual is small enough. By setting the "verbose" variable to 2, each function
    // prints a message. The "acc" variable is for the mean square residual, so the
    // residual is reduced by a factor of 10^6.
    {
        const int N=64;
        poisson p(N);
        tgmg<poisson> mg(p,p.b,p.z);
        mg.verbose=2;
        mg.setup();
        mg.clear_z();
        p.acc=1e-12*mg.l2_error();

        printf("Solving on a %d by %d grid\n",N+1,N+1);
        for(int type=0;type<4;type++) {
            printf("%-13s: ",name[type]);
            mg.clear_z();
            switch(type) {
                case 0: mg.solve_jacobi();break;
                case 1: mg.solve_gauss_seidel();break;
                case 2: mg.solve_sor(best_omega(N));break;
                case 3: mg.solve_v_cycle();
            }
        }
    }

    // Test a sequence of grids, and find the number of iterations that are needed to
    // reduce the error by a factor of 10^6. The predictions for the first three methods
    // use the spectral radius. The first two methods are only used up to a 129 by 129
    // grid, since they are slow.
    puts("\nIterations and time to reduce the error by a factor of 10^6\n"
         "Grid    Method        Iterations  Predicted   Time (ms)");
    for(int N=32;N<=1024;N*=2) {
        poisson p(N);
        tgmg<poisson> mg(p,p.b,p.z);
        mg.verbose=0;
        mg.setup();
        const double omega=best_omega(N),rho=rho_jacobi(N);

        // Find the exact solution of the linear system, using plenty of V-cycles
        mg.clear_z();
        iterate(mg,3,16,0);
        const std::vector<double> s(p.z,p.z+p.mn);

        for(int type=N>128?2:0;type<4;type++) {

            // Find the number of iterations. For large numbers, save time by not checking
            // after every iteration, so that the result is within one percent.
            mg.clear_z();
            const double e=1e-6*max_error(p,s);
            int k=0;
            while(max_error(p,s)>e) {
                const int l=1+k/100;
                iterate(mg,type,l,omega);
                k+=l;
            }

            // Repeat the iterations without any checks, and time them
            mg.clear_z();
            const double t=wtime();
            iterate(mg,type,k,omega);
            printf("%4d^2  %-13s %-12d",N+1,name[type],k);
            if(type<3) {
                const double r=type==0?rho:type==1?rho*rho:omega-1;
                printf("%-12.0f",log(1e-6)/log(r));
            } else printf("%-12s","");
            printf("%.3g\n",1e3*(wtime()-t));
        }
    }
}

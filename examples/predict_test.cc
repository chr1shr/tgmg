// This is an example that solves the Poisson equation many times, for a source term that
// moves. Such a sequence of similar problems is common in simulations. Each solution is
// used as the starting point for the next one, so that fewer V-cycles are needed if the
// source term only moves by a small distance. The tgmg_predict class uses the previous
// solutions to predict how many V-cycles are needed, so that the residual does not have to
// be calculated as often to test for convergence.

#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#ifdef _OPENMP
#include "omp.h"
#endif

#include "tgmg.cc"
#include "poisson_fd.hh"

typedef tgmg<poisson_fd,double,float> solver;

/** The number of problems to solve. */
const int num=400;

/** The angle that the source term moves by before each solution. It slows down, as if a
 * simulation was approaching a steady state, and then it suddenly starts again.
 * \param[in] k the solution to consider. */
inline double step(int k) {return 0.02*exp(-0.05*(k%200));}

/** Returns the wall clock time in seconds. */
double wtime() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return double(clock())/CLOCKS_PER_SEC;
#endif
}

/** Solves all of the problems, and prints the averages for each solution.
 * \param[in] p the problem class.
 * \param[in] mg the solver.
 * \param[in] per the number of V-cycles to do before each calculation of the residual.
 *                This is not used if there is a prediction.
 * \param[in] tp a pointer to the class for predicting the number of V-cycles, or NULL
 *               for no prediction.
 * \param[in] list whether to print the number of V-cycles for each solution. */
void solve_all(poisson_fd &p,solver &mg,int per,tgmg_predict *tp,bool list) {
    double a=0,t=0;
    int v=0,r=0;

    // Start from the exact solution
    p.gaussian_source_term(0.5,0,0.1,1);
    mg.clear_z();
    for(int k=0;k<12;k++) mg.v_cycle();

    for(int k=0;k<num;k++) {
        a+=step(k);
        p.gaussian_source_term(0.5*cos(a),0.5*sin(a),0.1,1);
        const int v0=v;
        const double t0=wtime();
        if(tp!=NULL) {
            if(!mg.solve_v_cycle(*tp)) puts("Did not converge");

            // Get the totals from the counters in the tgmg_predict class
            v=tp->vcount_extra();
            r=tp->rcount;
        } else {

            // This does the same as the solve_v_cycle function, but it counts the V-cycles
            do {
                for(int l=0;l<per;l++) mg.v_cycle();
                v+=per;r++;
            } while(mg.l2_error()>p.acc);
        }
        t+=wtime()-t0;
        if(list) printf("%d %d\n",k,v-v0);
    }
    if(!list) printf("%8.2f%12.2f%12.2f\n",double(v)/num,double(r)/num,1e3*t/num);
}

int main(int argc,char **argv) {
    poisson_fd p(1025,1025,-1,1,-1,1);
    solver mg(p,p.b,p.z);
    mg.verbose=0;
    mg.setup();

    // Set the tolerance, so that the residual is 10^8 times smaller than the source term
    p.gaussian_source_term(0.5,0,0.1,1);
    mg.clear_z();
    p.acc=1e-16*mg.l2_error();

    // If "list" is given on the command line, then print the number of V-cycles that are
    // needed for each solution, and the number that are done when using the prediction
    if(argc==2&&strcmp(argv[1],"list")==0) {
        tgmg_predict tp(0);
        solve_all(p,mg,1,NULL,true);
        putchar('\n');
        solve_all(p,mg,0,&tp,true);
        return 0;
    }

    puts("Averages for each solution   V-cycles   Residuals   Time (ms)");
    for(int per=1;per<=4;per*=2) {
        printf("Check every %d            ",per);
        solve_all(p,mg,per,NULL,false);
    }

    // Try several choices of the parameters. By default, the predictor does an extra
    // V-cycle after reaching the tolerance, but this is switched off to make a fair
    // comparison.
    const int mult[3]={4,16,64},decay[3]={8,32,128};
    for(int l=0;l<3;l++) {
        tgmg_predict tp(mult[l],decay[l],2048,8,0);
        printf("Predict, mult=%d, decay=%-4d",mult[l],decay[l]);
        if(mult[l]<10) putchar(' ');
        solve_all(p,mg,0,&tp,false);
    }
}

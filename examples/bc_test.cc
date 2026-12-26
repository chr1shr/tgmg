// This is an example that solves the Poisson equation -grad^2 u=f on the unit square with
// different types of boundary condition. It fills in a tgmg_matrix, and compares the
// results to an exact solution. It then shows how the equations at the boundary affect
// the convergence of the V-cycles.

#include <cmath>
#include <cstdio>

#include "tgmg.cc"

// The types of boundary condition
const int value_out=0;      // Known value, where the boundary is not part of the grid
const int value_in=1;       // Known value, where the boundary is part of the grid
const int slope=2;          // Known normal derivative du/dn
const int robin=3;          // Known value of du/dn+alpha*u

/** The multiple of the solution in the Robin condition. */
const double alpha=2;

/** The exact solution, for which f=3*u. */
inline double exact(double x,double y) {return exp(x)*cos(2*y);}

/** The derivative of the exact solution in the direction that points out of the square.
 * \param[in] k the side (0: left, 1: right, 2: lower, 3: upper).
 * \param[in] (x,y) the position. */
inline double exact_slope(int k,double x,double y) {
    const double d=k<2?exp(x)*cos(2*y):-2*exp(x)*sin(2*y);
    return k==1||k==3?d:-d;
}

/** \brief The Poisson equation on the unit square. */
struct poisson : public tgmg_matrix<> {
    /** The grid spacing. */
    const double h;
    /** The position of the first grid point. */
    const double ax,ay;
    /** Whether the slope is given on all sides, so that any constant can be added to the
     * solution. */
    const bool singular;
    poisson(int N,const int *side_,double known_cc=4,bool move=false,bool half=true);
    double error();
    /** Determines whether the solution is known at a grid point.
     * \param[in] (i,j) the grid point. */
    inline bool known(int i,int j) {
        return (i==0&&side[0]==value_in)||(i==m-1&&side[1]==value_in)
             ||(j==0&&side[2]==value_in)||(j==n-1&&side[3]==value_in);
    }
    private:
        /** The type of boundary condition on each side. */
        const int* const side;
};

/** Fills in the matrix and the source term.
 * \param[in] N the number of grid cells in each direction.
 * \param[in] side_ the type of boundary condition on each side.
 * \param[in] known_cc the diagonal entry to use for grid points where the solution is
 *                     known, multiplied by h^2.
 * \param[in] move whether to remove these points from the equations for their neighbors,
 *                 by moving the known values to the source term.
 * \param[in] half whether to multiply an equation by a half on a side where the
 *                 derivative is used. */
poisson::poisson(int N,const int *side_,double known_cc,bool move,bool half)
    : tgmg_matrix<>(N+1-(side_[0]==value_out)-(side_[1]==value_out),
                    N+1-(side_[2]==value_out)-(side_[3]==value_out)),
    h(1./N), ax(side_[0]==value_out?h:0), ay(side_[2]==value_out?h:0),
    singular(side_[0]==slope&&side_[1]==slope&&side_[2]==slope&&side_[3]==slope),
    side(side_) {

    // The steps in the grid to the four neighbors
    const int di[4]={-1,1,0,0},dj[4]={0,0,-1,1};
    const double hh=1/(h*h);
    double sb=0,sc=0;

    for(int j=0;j<n;j++) for(int i=0;i<m;i++) {
        const double x=ax+i*h,y=ay+j*h;
        const bool edge[4]={i==0,i==m-1,j==0,j==n-1};

        // If the solution is known at this point, then the equation only has a diagonal
        // entry
        if(known(i,j)) {
            a(i,j,0,0)=known_cc*hh;
            b[i+m*j]=known_cc*hh*exact(x,y);
            continue;
        }

        // Start with the equation for a point away from the boundary
        double cc=4*hh,nb[4]={-hh,-hh,-hh,-hh},src=3*exact(x,y),area=1;

        for(int k=0;k<4;k++) {
            if(edge[k]?side[k]==value_out:move&&known(i+di[k],j+dj[k])) {

                // The value at the neighbor is known, so move this term to the source
                src-=nb[k]*exact(x+di[k]*h,y+dj[k]*h);
                nb[k]=0;
            } else if(edge[k]) {

                // The neighbor is outside the domain. The condition is
                // (u_out-u_in)/(2*h)+al*u=g, where u_in is the opposite neighbor. Use
                // this to remove u_out from the equation.
                const double al=side[k]==robin?alpha:0,
                             g=exact_slope(k,x,y)+al*exact(x,y);
                nb[k]=0;
                nb[k^1]-=hh;
                cc+=2*h*al*hh;
                src+=2*h*g*hh;

                // The grid cell for this point is half as wide as the others
                area*=0.5;
            }
        }

        // Store the equation
        const double scale=half?area:1;
        a(i,j,0,0)=scale*cc;
        for(int k=0;k<4;k++) if(!edge[k]) a(i,j,di[k],dj[k])=scale*nb[k];
        b[i+m*j]=scale*src;
        sb+=area*src;sc+=area*cc;
    }

    // If the slope is given on all sides, then there is only a solution if the sum of
    // the source terms, each multiplied by the relative size of the grid cell, is zero.
    // This is not exactly true because of the finite-difference approximation, so make
    // a small correction.
    if(singular) for(int ij=0;ij<mn;ij++) b[ij]-=sb/sc*a_cc(ij%m,ij);
}

/** Finds the maximum error in the solution. If any constant can be added to the solution,
 * then this chooses the constant that makes the error as small as possible. */
double poisson::error() {
    double lo=0,hi=0;
    for(int j=0;j<n;j++) for(int i=0;i<m;i++) {
        const double e=z[i+m*j]-exact(ax+i*h,ay+j*h);
        if((i==0&&j==0)||e<lo) lo=e;
        if((i==0&&j==0)||e>hi) hi=e;
    }
    return singular?0.5*(hi-lo):fmax(hi,-lo);
}

/** Solves a problem.
 * \param[in] p the problem.
 * \return The average digits of convergence per V-cycle, as the residual is reduced by a
 *         factor of 10^8, or zero if the V-cycles diverge. */
double solve(poisson &p) {
    tgmg<poisson> mg(p,p.b,p.z);
    mg.verbose=0;
    mg.setup();
    mg.clear_z();

    // Start measuring after one V-cycle, since the first one can be different
    mg.v_cycle();
    const double r0=mg.l2_error();
    double r=r0;
    int k;
    for(k=0;r>1e-16*r0;k++) {
        mg.v_cycle();
        r=mg.l2_error();
        if(k==1000||r>1e10*r0) return 0;
    }

    // Do some extra V-cycles, so that any error is due to the grid spacing
    for(int l=0;l<4;l++) mg.v_cycle();
    return 0.5*log10(r0/r)/k;
}

/** Prints the digits of convergence per V-cycle for a problem.
 * \param[in] p the problem. */
void print_rate(poisson &p) {
    const double d=solve(p);
    if(d>0) printf("%-12.2f",d);
    else printf("%-12s","diverges");
}

int main() {
    const int num=5,side[num][4]={
        {value_out,value_out,value_out,value_out},
        {value_in,value_in,value_in,value_in},
        {slope,slope,slope,slope},
        {robin,robin,robin,robin},
        {value_out,value_in,slope,robin}};
    const char *name[num]={"Value, not in grid","Value, in grid","Slope","Robin",
                           "One of each"};

    // Test each type on a sequence of grids. The error should be reduced by a factor of
    // four each time that the grid spacing is halved.
    puts("Maximum error, and digits of convergence per V-cycle\n"
         "Boundary              32 cells       64 cells       128 cells      256 cells");
    for(int k=0;k<num;k++) {
        printf("%-19s",name[k]);
        for(int N=32;N<=256;N*=2) {
            poisson p(N,side[k]);
            const double d=solve(p);
            printf("  %8.2e %.2f",p.error(),d);
        }
        putchar('\n');
    }

    // Test the diagonal entry for the points where the solution is known
    puts("\nDigits per V-cycle when the solution is known at the edge, with 256 cells\n"
         "Diagonal    Known values in the equations for the neighbors\n"
         "entry*h^2   Kept        Moved to the source");
    const double cc[7]={400,40,4,1,0.4,0.04,1./65536};
    for(int l=0;l<7;l++) {
        printf("%-12.3g",cc[l]);
        for(int q=0;q<2;q++) {
            poisson p(256,side[1],cc[l],q==1);
            print_rate(p);
        }
        putchar('\n');
    }

    // Test the factor of a half for the other conditions
    puts("\nDigits per V-cycle for the other conditions, with 256 cells\n"
         "Boundary           With 1/2    Without");
    for(int k=2;k<num;k++) {
        printf("%-19s",name[k]);
        for(int q=0;q<2;q++) {
            poisson p(256,side[k],4,false,q==0);
            print_rate(p);
        }
        putchar('\n');
    }
}

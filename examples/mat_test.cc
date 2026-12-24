// This is an example that uses the tgmg_matrix class to solve a problem by filling
// in a matrix, without writing a problem class. It solves the equation
// -div(c grad u)=f on the unit square with u=0 on the boundary, using bilinear
// finite elements. The coefficient c is ten times larger inside a circle.

#include <cmath>

#include "tgmg.cc"

// Grid dimensions. The points on the boundary are not included, since the solution
// is known there.
const int m=255,n=255;

// Grid spacings
const double dx=1./(m+1),dy=1./(n+1);

int main() {
    tgmg_matrix<> p(m,n);

    // Loop over the elements, including those that touch the boundary. The
    // corners of element (i,j) are the grid points (i-1,j-1) to (i,j).
    for(int j=0;j<=n;j++) for(int i=0;i<=m;i++) {
        const double x=(i+0.5)*dx-0.5,y=(j+0.5)*dy-0.5,c=x*x+y*y<0.09?10:1;

        // Loop over the pairs of corners, and add their contributions to the
        // matrix and the source term
        for(int k=0;k<4;k++) {
            const int ki=i-1+(k&1),kj=j-1+(k>>1);
            if(ki<0||ki>=m||kj<0||kj>=n) continue;
            for(int l=0;l<4;l++) {
                const int di=(l&1)-(k&1),dj=(l>>1)-(k>>1);
                p.a(ki,kj,di,dj)+=c/6.*((di==0?1:-1)*(dj==0?2:1)*dy/dx
                                       +(di==0?2:1)*(dj==0?1:-1)*dx/dy);
            }
            p.b[ki+m*kj]+=0.25*dx*dy;
        }
    }

    // Set up the multigrid solver, and solve using V-cycles. The solution array is
    // initially zero.
    tgmg<tgmg_matrix<> > mg(p,p.b,p.z);
    mg.verbose=2;
    mg.setup();
    mg.solve_v_cycle();

    // Output the source term and the solution in a format that can be read by
    // Gnuplot
    mg.output_b("src.0",dx,dx,dy,dy);
    mg.output_z("sol.0",dx,dx,dy,dy);
}

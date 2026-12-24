// This is an example file for testing the multigrid code. It solves the Helmholtz
// equation using the Bi-CGSTAB method, with multigrid as a preconditioner.

#include "helmholtz.hh"

int main() {
    const double pi=3.1415926535897932384626433832795;
    const int m=128,n=129;
    const double ax=-8,bx=8,ay=ax,by=bx,h=(bx-ax)/m;
    const double k=2*pi/(44*h);

    // Solve using the shifted Laplacian preconditioner
    helmholtz he(m,n,ax,bx,ay,by,k);
    he.setup_test_problem();
    he.mg.setup();
    puts("Shifted Laplacian preconditioner:");
    if(he.solve()<0) puts("Did not converge");
    he.output("x.real",he.x,2);
    he.output("x.imag",he.x,3);

    // If LAPACK is available, then solve the same problem without the shift, using
    // an exact solve on the coarsest grid
#ifdef TGMG_LAPACK
    helmholtz he2(m,n,ax,bx,ay,by,k,1.);
    he2.setup_test_problem();
    he2.mg.use_direct_solver();
    he2.mg.setup();
    puts("\nNo shift, with an exact solve on the coarsest grid:");
    if(he2.solve()<0) puts("Did not converge");
#endif
}

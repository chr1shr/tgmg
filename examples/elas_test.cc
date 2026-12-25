// This is an example that solves the equations of linear elasticity. It has a vector
// of two unknowns at each grid point, which are the components of the displacement,
// and the matrix entries are two by two matrices.
//
// A block of material is held between two fixed plates, and is periodic in the x
// direction. A small circular region in the center undergoes a transformation, where
// it tries to change its shape by a shear strain. Since it is surrounded by the rest
// of the material, it can only partly do this, and it creates a stress field around
// it. This was first studied by Eshelby, who showed that the stress inside the region
// is uniform if the surrounding material is infinite.

#include <cmath>

#include "elasticity.hh"

int main() {

    // Grid dimensions, and the physical dimensions of the block
    const int m=512,n=513;
    const double ax=-1,bx=1,ay=ax,by=bx;

    // Elastic constants for a metallic glass (Young's modulus in GPa, and Poisson's
    // ratio), and the corresponding Lame parameters
    const double E=101,nu=0.35,mu=0.5*E/(1+nu),lambda=2*mu*nu/(1-2*nu);

    // The radius of the inclusion, and the transformation strain
    const double r=0.1,exy=0.01;

    // Create the initial stress, which is not in equilibrium, and use it to set up the
    // source term
    elasticity el(m,n,ax,bx,ay,by,lambda,mu);
    el.add_inclusion(0,0,r,0,exy,0);
    el.set_source();

    // Solve for the displacement
    tgmg<elasticity> mg(el,el.b,el.z);
    mg.verbose=3;
    mg.setup();
    mg.solve_v_cycle();

    // Add the stress due to the displacement, and compare the stress at the center of
    // the inclusion with the exact solution for an infinite material
    el.update_stress();
    printf("Shear stress in the inclusion: %.5f GPa (infinite material: %.5f GPa)\n",
           el.s[m/2+m*(n/2)].xy,-mu*exy/(2*(1-nu)));

    // Output the displacement and the shear stress in a format that can be read by
    // Gnuplot
    el.output("sol.u",0);
    el.output("sol.v",1);
    el.output("sol.sxy",3);
}

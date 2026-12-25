#ifndef ELASTICITY_HH
#define ELASTICITY_HH

#include "tgmg.hh"
#include "vec_mat.hh"

/** \brief The components of a stress tensor in two dimensions. */
struct stress {
    double xx,xy,yy;
};

/** \brief The linear system for the displacement in an elastic material, in a state
 * of plane strain.
 *
 * The total stress is s+C:e, where s is an initial stress that does not need to be
 * in equilibrium, C is the stiffness tensor of an isotropic material, and e is the
 * strain due to the displacement w=(u,v). The displacement is found from the condition
 * that the total stress is in equilibrium, -div(C:e)=div(s). In components, the left
 * hand side is
 *
 * -(lambda+2*mu)*u_xx-mu*u_yy-(lambda+mu)*v_xy
 * -mu*v_xx-(lambda+2*mu)*v_yy-(lambda+mu)*u_xy.
 *
 * The fields are staggered, with the displacement at the grid points, and the stress
 * at the centers of the cells between them. The displacement is periodic in the x
 * direction, and is zero on the lower and upper edges. The discretization is from
 * C. H. Rycroft et al., J. Comput. Phys. 300, 136-166 (2015). */
class elasticity : public tgmg_nine_point<elasticity,vec,mat> {
    public:
        /** The minimum x and y coordinates of the grid. */
        const double ax,ay;
        /** Grid spacings in the x and y directions. */
        const double dx,dy;
        /** The Lame parameters. */
        const double lambda,mu;
        /** The stress at the centers of the cells. Cell (i,j) has grid point (i,j) at
         * its lower left corner. There are m cells in the x direction due to the
         * periodicity, and n-1 in the y direction. */
        stress* const s;
        elasticity(int m_,int n_,double ax_,double bx_,double ay_,double by_,
                   double lambda_,double mu_);
        ~elasticity() {delete [] s;}
        void clear_stress();
        void add_inclusion(double x,double y,double r,double exx,double exy,double eyy);
        void set_source();
        void update_stress();
        void output(const char *filename,int mode);
        /** Whether a grid point is on the lower or upper edge, where the
         * displacement is zero. */
        inline bool wall(int ij) {return ij<m||ij>=mn-m;}
        /** Functions to specify the corner stencil entries, which come from the mixed
         * derivatives. */
        inline mat a_dl(int i,int ij) {return wall(ij)?mat(0):mat(0,-q,-q,0);}
        inline mat a_dr(int i,int ij) {return wall(ij)?mat(0):mat(0,q,q,0);}
        inline mat a_ul(int i,int ij) {return wall(ij)?mat(0):mat(0,q,q,0);}
        inline mat a_ur(int i,int ij) {return wall(ij)?mat(0):mat(0,-q,-q,0);}
        /** Functions to specify the vertical stencil entries. */
        inline mat a_dc(int i,int ij) {return wall(ij)?mat(0):mat(-sy,0,0,-py);}
        inline mat a_uc(int i,int ij) {return wall(ij)?mat(0):mat(-sy,0,0,-py);}
        /** Functions to specify the horizontal stencil entries. */
        inline mat a_cl(int i,int ij) {return wall(ij)?mat(0):mat(-px,0,0,-sx);}
        inline mat a_cr(int i,int ij) {return wall(ij)?mat(0):mat(-px,0,0,-sx);}
        /** Function to specify the central stencil entry. */
        inline mat a_cc(int i,int ij) {return mat(ccx,0,0,ccy);}
        // The functions above are all that is needed. The two below replace the ones
        // in the base class, to make use of the matrices having many zeros.
        /** Multiplies by the inverse of the central stencil entry. */
        inline vec inv_cc(int i,int ij,vec v) {return vec(cix*v.x,ciy*v.y);}
        /** Calculates the terms from the rows above and below a grid point. */
        inline vec mul_a_rows(int i,int ij) {
            const vec *d=z+ij-m,*u=z+ij+m;
            return vec(q*(d[1].y+u[-1].y-d[-1].y-u[1].y)-sy*(d->x+u->x),
                       q*(d[1].x+u[-1].x-d[-1].x-u[1].x)-py*(d->y+u->y));
        }
    private:
        /** Stencil entries for the second derivatives parallel to the
         * displacement. */
        const double px,py;
        /** Stencil entries for the second derivatives perpendicular to the
         * displacement. */
        const double sx,sy;
        /** The stencil entry for the mixed derivatives. */
        const double q;
        /** The central stencil entries, and their reciprocals. */
        const double ccx,ccy,cix,ciy;
};

#endif

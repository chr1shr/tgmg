#ifndef TGMG_HELMHOLTZ_HH
#define TGMG_HELMHOLTZ_HH

#include <complex>
#include "tgmg.hh"

typedef std::complex<double> cpx;

/** \brief Class for solving the Helmholtz equation using multigrid as a
 * preconditioner.
 *
 * The equation is (grad^2+k^2)u=f on a rectangle, using a finite-difference
 * discretization. The solution is periodic in the x direction, and is specified on
 * the lower and upper edges. The linear system is indefinite, and V-cycles do not
 * usually converge if they are applied to it directly. Instead, it is solved with
 * the Bi-CGSTAB method, using a V-cycle as the preconditioner.
 *
 * The matrix entries in this class are for the preconditioner, which is for the
 * equation (grad^2+s*k^2)u=f, where the shift s is a complex number. A shift with
 * an imaginary part makes the multigrid method converge. A shift of one gives the
 * original equation, and is much more efficient, but it needs the coarsest grid to
 * be solved exactly using LAPACK. That grid must have more points if k is larger,
 * since it needs to represent the waves. */
class helmholtz : public tgmg_five_point<helmholtz,cpx> {
    public:
        /** Lower and upper limits in the x direction. */
        const double ax,bx;
        /** Lower and upper limits in the y direction. */
        const double ay,by;
        /** Grid spacings in the x and y directions. */
        const double dx,dy;
        /** The orthogonal stencil entries. */
        const double fex,fey;
        /** The central stencil entry for the Helmholtz equation. */
        const double fm_full;
        /** The central stencil entry for the preconditioner, and its reciprocal. */
        const cpx fm,fm_inv;
        /** A pointer to the solution vector. */
        cpx *x;
        /** The multigrid solver for the preconditioner. */
        tgmg<helmholtz> mg;
        helmholtz(int m_,int n_,double ax_,double bx_,double ay_,double by_,
                  double k,cpx shift=cpx(0,1));
        ~helmholtz();
        /** Determines whether a grid point is on the lower or upper edge, where
         * the solution is specified. */
        inline bool edge(int i,int ij) {return ij>=mn-m||ij<m;}
        /** Functions to specify the vertical stencil entries. */
        inline double a_dc(int i,int ij) {return edge(i,ij)?0:fey;}
        inline double a_uc(int i,int ij) {return edge(i,ij)?0:fey;}
        /** Functions to specify the horizontal stencil entries. */
        inline double a_cl(int i,int ij) {return edge(i,ij)?0:fex;}
        inline double a_cr(int i,int ij) {return edge(i,ij)?0:fex;}
        /** Function to specify the central stencil entry (on the diagonal of
         * the linear system). */
        inline cpx a_cc(int i,int ij) {return fm;}
        /** Function to multiply by the reciprocal of the central stencil entry. */
        inline cpx inv_cc(int i,int ij,cpx v) {return fm_inv*v;}
        int solve(double tol=1e-10,int max_iters=400,bool verbose=true);
        void setup_test_problem();
        void output(const char* filename,cpx *ff,int mode);
    private:
        /** The memory for the source, solution, and Bi-CGSTAB vectors. */
        cpx* const mem;
        /** Sets the fields that the multigrid solver works on.
         * \param[in] b_ a pointer to the source term.
         * \param[in] z_ a pointer to the solution. */
        inline void set_pointers(cpx *b_,cpx *z_) {
            mg.b=b=b_;
            mg.z=mg.mg[0]->y=z=z_;
        }
        cpx iprod(cpx *u,cpx *v);
        void pc_solve(cpx *u,cpx *v);
        void mul_fa(cpx *u,cpx *v);
        double l2_norm(cpx *u);
};

#endif

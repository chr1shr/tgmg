#ifndef POISSON_FEM_HH
#define POISSON_FEM_HH

#include "tgmg.hh"

/** \brief The linear system for the Poisson equation on a rectangle, using a
 * finite-element discretization with bilinear elements. The linear system is
 * scaled so that the central matrix entry is one in the interior. */
struct poisson_fem : public tgmg_nine_point<poisson_fem> {
    /** The ratio of the vertical to horizontal grid spacings. */
    const double dydx;
    /** The ratio of the horizontal to vertical grid spacings. */
    const double dxdy;
    /** The central term in the finite element stencil. */
    const double fm;
    /** The reciprocal of the central term. */
    const double fm_inv;
    /** The stencil term connecting to a vertical neighbor. */
    const double fey;
    /** Half the stencil term connecting to a vertical neighbor. */
    const double hey;
    /** The stencil term connecting to a horizontal neighbor. */
    const double fex;
    /** Half the stencil term connecting to a horizontal neighbor. */
    const double hex;
    /** The stencil term connecting to a diagonal neighbor. */
    const double fc;
    poisson_fem(int m_,int n_,bool x_prd_,bool y_prd_,bool alloc_,double dx,double dy);
    /** Whether a grid point is not on the left or right edge. */
    inline bool not_lr(int i) {return x_prd||(i>0&&i<m-1);}
    /** Whether a grid point is not on the bottom or top edge. */
    inline bool not_du(int ij) {return y_prd||(ij>=m&&ij<mn-m);}
    /** Functions to specify the corner stencil entries. */
    inline double a_dl(int i,int ij) {return fc;}
    inline double a_dr(int i,int ij) {return fc;}
    inline double a_ul(int i,int ij) {return fc;}
    inline double a_ur(int i,int ij) {return fc;}
    /** Functions to specify the vertical stencil entries. */
    inline double a_dc(int i,int ij) {return not_lr(i)?fey:hey;}
    inline double a_uc(int i,int ij) {return not_lr(i)?fey:hey;}
    /** Functions to specify the horizontal stencil entries. */
    inline double a_cl(int i,int ij) {return not_du(ij)?fex:hex;}
    inline double a_cr(int i,int ij) {return not_du(ij)?fex:hex;}
    /** Function to specify the central stencil entry. */
    inline double a_cc(int i,int ij) {return (not_lr(i)?1:0.5)*(not_du(ij)?1:0.5);}
};

#endif

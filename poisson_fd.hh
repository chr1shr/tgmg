#ifndef POISSON_FD_HH
#define POISSON_FD_HH

#include "tgmg.hh"

/** \brief The linear system for the Poisson equation on a rectangle, using a
 * finite-difference discretization. The solution is zero at the edges of the
 * grid. */
struct poisson_fd : public tgmg_five_point<poisson_fd> {
    /** The minimum x coordinate of the grid. */
    const double ax;
    /** The minimum y coordinate of the grid. */
    const double ay;
    /** Grid spacings in the x and y directions. */
    const double dx,dy;
    /** Stencil entries. */
    const double hcc,hxx,hyy;
    poisson_fd(int m_,int n_,double ax_,double bx_,double ay_,double by_);
    void gaussian_source_term(double gx,double gy,double r,double amp);
    /** Functions to specify the vertical stencil entries. */
    inline double a_dc(int i,int ij) {return edge(i,ij)?0:hyy;}
    inline double a_uc(int i,int ij) {return edge(i,ij)?0:hyy;}
    /** Functions to specify the horizontal stencil entries. */
    inline double a_cl(int i,int ij) {return edge(i,ij)?0:hxx;}
    inline double a_cr(int i,int ij) {return edge(i,ij)?0:hxx;}
    /** Function to specify the central stencil entry (on the diagonal of
     * the linear system). */
    inline double a_cc(int i,int ij) {return hcc;}
};

#endif

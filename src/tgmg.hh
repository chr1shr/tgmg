#ifndef TGMGPP_HH
#define TGMGPP_HH

#include <cstdio>
#include <cstdlib>
#include <climits>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include "omp.h"
#endif

#include "tgmg_config.hh"
#include "tgmg_predict.hh"

// Conversion and output routines for standard types
inline double mod_sq(float c) {return c*c;}
inline float float_output(float c) {return c;}
inline double mod_sq(double c) {return c*c;}
inline float float_output(double c) {return float(c);}
inline double mod_sq(std::complex<double> c) {return std::norm(c);}
inline float float_output(std::complex<double> c) {return float(std::abs(c));}

/** \brief Function for printing fatal error messages and exiting.
 *
 * Function for printing fatal error messages and exiting.
 * \param[in] p a pointer to the message to print.
 * \param[in] status the status code to return with. */
inline void tgmg_fatal_error(const char *p,int status) {
    fprintf(stderr,"tgmg: %s\n",p);
    exit(status);
}

/** \brief Computes the total number of points in a grid, checking that the grid
 * indices can be represented.
 *
 * The grid is indexed using integers, and loops over the rows can step up to two
 * rows past the end, so (n+2)*m must be representable.
 * \param[in] (m,n) the grid dimensions.
 * \return The total number of grid points. */
inline int tgmg_grid_points(int m,int n) {
    if(m<1||n<1) tgmg_fatal_error("Grid dimensions must be positive",TGMGPP_ERROR);
    if(n>INT_MAX-2||m>INT_MAX/(n+2)) tgmg_fatal_error("Grid is too large to index with integers",TGMGPP_ERROR);
    return m*n;
}

/** \brief A general function for setting the accuracy threshold on the squared
 * L2 norm of a multigrid problem, based on a typical scale in the linear
 * system (e.g. the size of a diagonal entry), plus a multiplier (e.g. 1e4)
 * applied to the machine epsilon.
 * \param[in] typical a typical scale.
 * \param[in] mult the multiplier.
 * \return The squared L2 error threshold. */
template<class F>
inline F tgmg_accuracy(F typical,F mult=1e4) {
    F acc=std::numeric_limits<F>::epsilon()*mult*typical;
    return acc*acc;
}

#include "tgmg_problem.hh"
#include "tgmg_update.hh"

/** \brief Describes how the grid points in one direction are coarsened.
 *
 * The points on a level are evenly spaced, apart from an end cell that can have
 * a different width. In a non-periodic direction this is the cell before the
 * last point, and in a periodic direction it is the cell that wraps around to
 * the first point. The coarse grid keeps every other point, starting from the
 * first, up to its own end cell, which contains zero, one, or two points of this
 * level. The solution at these points is linearly interpolated according to
 * their positions. */
struct tgmg_coarsen {
    /** The number of points. */
    const int m;
    /** The periodicity. */
    const bool prd;
    /** The width of the end cell relative to the other cells. */
    const double r;
    /** The index of the last point in the regular section, where the coarse grid
     * keeps every other point and the rest are midway between their neighbors. */
    int mr;
    /** Whether there is an end cell after the regular section. */
    bool end;
    /** The number of points inside the end cell of the coarse grid. */
    int k;
    /** The interpolation weights of the points inside the end cell, for the
     * coarse point at the far side of it. */
    double w[2];
    /** The number of points on the coarse grid. */
    int sm;
    /** Chooses how to coarsen the points.
     * \param[in] m_ the number of points.
     * \param[in] prd_ the periodicity.
     * \param[in] r_ the relative width of the end cell. */
    tgmg_coarsen(int m_,bool prd_,double r_=1.) : m(m_), prd(prd_), r(r_), end(true) {

        // With an even number of cells, the end cell of the coarse grid is made
        // from two cells. Otherwise it is made from one cell, unless this would
        // be too narrow, in which case it is made from three.
        const int cells=prd?m:m-1;
        k=(cells&1)==0?1:(0.5*r<tgmg_merge_threshold&&cells>=3?2:0);
        mr=cells-1-k;
        w[0]=1./(k+r);w[1]=2./(k+r);

        // If the end cell is the same as the others, or if there are no cells,
        // then treat all of the points as being in the regular section
        if(!prd&&(cells==0||(k==1&&r==1.))) {mr=m-1;k=0;end=false;}
        sm=(mr>>1)+(end&&!prd?2:1);
    }
    /** Returns the description of the coarse points. */
    inline tgmg_coarsen next() const {
        return tgmg_coarsen(sm,prd,end?0.5*(k+r):1.);
    }
    /** Returns the index on this level of a coarse point.
     * \param[in] c the index of the coarse point. */
    inline int fine(int c) const {return 2*c<=mr?2*c:m-1;}
    /** Finds the types of the cells on either side of a coarse point, for use in
     * computing the coarse matrix.
     * \param[in] c the index of the coarse point.
     * \return A mask for use with the compute_rat_bdry function, or -1 if one of
     *         the cells has unequal interpolation weights. */
    inline int mask(int c) const {
        const bool mid=k==1&&w[0]==0.5;
        if(k>0&&!mid&&(2*c>=mr||(prd&&c==0))) return -1;
        return (c==0?(prd?(mid?3:1):0):(2*c<=mr?2:1))
              |(2*c<mr?8:(2*c==mr&&end?(mid?8:4):0));
    }
    void stencil(int c,struct tgmg_stencil &s) const;
};

/** \brief The points that are interpolated from a coarse point in one direction,
 * along with the interpolation weights of their neighbors. */
struct tgmg_stencil {
    /** The number of points. */
    int n;
    /** The indices of the points. */
    int p[5];
    /** The interpolation weights of the points. */
    double w[5];
    /** Whether each point's left neighbor, the point itself, and its right
     * neighbor are present. */
    bool on[5][3];
    /** The weights with which each neighbor is interpolated from the coarse
     * points to the left, at the center, and to the right. */
    double v[5][3][3];
    /** Adds a point to the list. */
    inline void add(int p_,double w_) {p[n]=p_;w[n++]=w_;}
};

/** Finds the points that are interpolated from a coarse point, along with the
 * interpolation weights of their neighbors.
 * \param[in] c the index of the coarse point.
 * \param[out] s the structure to store the information in. */
inline void tgmg_coarsen::stencil(int c,tgmg_stencil &s) const {
    int q;

    // Find the points that are interpolated from the coarse point
    s.n=0;
    s.add(fine(c),1.);
    if(c>0&&2*c<=mr) s.add(2*c-1,0.5);
    if(2*c<mr) s.add(2*c+1,0.5);
    if(2*c==mr) for(q=0;q<k;q++) s.add(mr+1+q,1.-w[q]);
    if(prd?c==0:2*c>mr) for(q=0;q<k;q++) {
        if(prd&&mr==0) s.w[1+q]+=w[q];
        else s.add(mr+1+q,w[q]);
    }

    // Find the interpolation weights of the neighbors of each point
    for(int l=0;l<s.n;l++) for(int e=0;e<3;e++) {
        int p=s.p[l]+e-1,o[2];double u[2];
        s.v[l][e][0]=s.v[l][e][1]=s.v[l][e][2]=0.;
        if(prd) p=p<0?p+m:(p>=m?p-m:p);
        if(!(s.on[l][e]=p>=0&&p<m)) continue;
        if(p<=mr) {
            o[0]=p>>1;o[1]=o[0]+1;u[1]=p&1?0.5:0.;
        } else {
            o[0]=mr>>1;o[1]=prd?0:o[0]+1;u[1]=p-mr<=k?w[p-mr-1]:1.;
        }
        u[0]=1.-u[1];
        for(q=0;q<2;q++) if(u[q]!=0.) {
            int d=o[q]-c;
            if(prd) d=d>1?d-sm:(d<-1?d+sm:d);
            s.v[l][e][d+1]+=u[q];
        }
    }
}

template<class V,class M> class tgmg_level;

/** \brief Template representing a level of a multigrid hierarchy. */
template<class S,class V,class M>
class tgmg_base {
    public:
        /** The coarsening in the horizontal direction. */
        const tgmg_coarsen cx;
        /** The coarsening in the vertical direction. */
        const tgmg_coarsen cy;
        /** The number of grid points in the horizontal direction. */
        const int m;
        /** The number of grid points in the vertical direction. */
        const int n;
        /** The total number of grid points. */
        const int mn;
        /** The horizontal grid points of the child grid (if it
         * exists). */
        const int sm;
        /** The vertical grid points of the child grid (if it exists).
         */
        const int sn;
        /** The periodicity in the x direction. */
        const bool x_prd;
        /** The periodicity in the y direction. */
        const bool y_prd;
        /** The Gauss--Seidel mode used on this level: below 2 for the
         * red-black ordering by rows, 2 or above for strips coordinated by
         * OpenMP locks. Set from the setup class on the top level, and
         * passed down to every coarser level. */
        const char gs_mode;
        /** The reciprocal of the total number of gridpoints, used in error
         * calculations. */
        const double mn_inv;
        /** A pointer to the source term array. */
        V* b;
        /** A pointer to the solution array. */
        V* z;
        /** A pointer to the source term array for the child grid (if it
         * exists). */
        V* c;
        /** The maximum number of threads used for computations on this level.
         * It will usually be given by the total threads available, but on small
         * grids it may be restricted to ensure each thread has at least two lines
         * to work with. */
        int nthr_max;
        /** The number of threads for smoothing routines. */
        int nthr_smooth;
        /** The number of threads for simple tasks such as clearing the solution. */
        int nthr_simp;
        /** The number of threads for restriction. */
        int nthr_r;
        /** The number of threads for interpolation. */
        int nthr_t;
        /** The number of OpenMP locks: one per thread for the strip-based
         * Gauss--Seidel routines (gs_mode>=2), and none otherwise. */
        int num_l;
#ifdef _OPENMP
        /** Locks that let the strip-based Gauss--Seidel routines wait for a
         * neighboring strip. Each is only ever set and unset by one thread
         * within one parallel region, as OpenMP requires. */
        omp_lock_t* ol;
        inline void lock(int t) {omp_set_lock(ol+t);}
        inline void unlock(int t) {omp_unset_lock(ol+t);}
#else
        inline void lock(int t) {}
        inline void unlock(int t) {}
#endif
        /** The class destructor frees the memory for the rows that each thread
         * works on, and destroys the OpenMP locks. */
        ~tgmg_base() {
            delete [] w;
#ifdef _OPENMP
            if(ol!=NULL) {
                for(int k=0;k<num_l;k++) omp_destroy_lock(ol+k);
                delete [] ol;
            }
#endif
        }
        tgmg_base(S &q_,const tgmg_coarsen &cx_,const tgmg_coarsen &cy_,const char gs_mode_,V* b_,V* z_)
            : cx(cx_), cy(cy_), m(cx.m), n(cy.m), mn(tgmg_grid_points(m,n)), sm(cx.sm), sn(cy.sm),
            x_prd(cx.prd), y_prd(cy.prd), gs_mode(gs_mode_), mn_inv(1./mn),
            b(b_), z(z_), c(NULL), q(q_), t(NULL) {
#ifdef _OPENMP

            // If OpenMP is available, then guess whether to use all of the
            // threads on this level, or one. Intermediate numbers are avoided,
            // since if the number of threads changes from one parallel region
            // to the next, then the OpenMP library may destroy threads and
            // create new ones. This is slow, and the new threads can initially
            // share the same processors.
            nthr_max=omp_get_max_threads();
            if(nthr_max>(n>>1)) nthr_max=n>1?n>>1:1;
            nthr_smooth=mn/tgmg_points_per_thread>=nthr_max?nthr_max:1;
            nthr_r=nthr_t=nthr_simp=nthr_smooth;

            // If the strip-based Gauss-Seidel routines are being used, then
            // create one OpenMP lock per thread. They are left unset here:
            // each is set and unset by its own thread inside the smoothing
            // routines.
            num_l=gs_mode<2?0:nthr_max;
            if(num_l>0) {
                ol=new omp_lock_t[num_l];
                for(int k=0;k<num_l;k++) omp_init_lock(ol+k);
            } else ol=NULL;
#else
            // If OpenMP is not available, set the number of threads to 1
            nthr_max=nthr_smooth=nthr_r=nthr_t=nthr_simp=1;
            num_l=0;
#endif
            nthr_w=nthr_max;
            w=new V[static_cast<size_t>(9)*nthr_w*m];
        }
        void jacobi();
        void zero_jacobi();
        void gauss_seidel();
        void gauss_seidel_reverse();
        void gauss_seidel_from_zero();
        template<bool zero> void down_pass(int cyc);
        void up_pass(tgmg_level<V,M> *h,int cyc,bool symmetric);
        void sor(double omega);
        inline double l2_error() {return mds()*mn_inv;}
        double mds();
        void apply_r();
        void rat();
        void b_to_z();
        void clear_z();
        void clear_arrays();
        /** Outputs the solution field to a file.
         * \param[in] filename the name of the file to write to. */
        inline void output_z(const char *filename) {
            output(filename,z,0,1,0,1);
        }
        /** Outputs the source field to a file.
         * \param[in] filename the name of the file to write to. */
        inline void output_b(const char *filename) {
            output(filename,b,0,1,0,1);
        }
        inline void output_res(const char *filename) {
            output_res(filename,0,1,0,1);
        }
        /** Outputs the solution field to a file.
         * \param[in] filename the name of the file to write to. */
        inline void output_z(const char *filename,double ax,double dx,double ay,double dy) {
            output(filename,z,ax,dx,ay,dy);
        }
        /** Outputs the source field to a file.
         * \param[in] filename the name of the file to write to. */
        inline void output_b(const char *filename,double ax,double dx,double ay,double dy) {
            output(filename,b,ax,dx,ay,dy);
        }
        void output_res(const char *filename,double ax,double dx,double ay,double dy);
        void rat_collapse_x();
        void rat_collapse_y();
        /** Applies Gauss--Seidel sweeps during the second part of the V-cycle.
         * If a symmetric V-cycle is being used, then these sweeps are
         * reversed.
         * \param[in] cyc the number of sweeps to apply.
         * \param[in] symmetric whether a symmetric V-cycle is being used. */
        inline void up_gs_iterations(const int cyc,bool symmetric) {
            if(symmetric) for(int i=0;i<cyc;i++) gauss_seidel_reverse();
            else for(int i=0;i<cyc;i++) gauss_seidel();
        }
        /** Returns a matrix entry for a grid point, using the numbering of the
         * stored matrix entries.
         * \param[in] k the entry to consider.
         * \param[in] i the horizontal co-ordinate of the grid point.
         * \param[in] ij the grid point index. */
        inline M a_entry(int k,int i,int ij) {
            switch(k) {
                case 0: return q.a_dl(i,ij);
                case 1: return q.a_dc(i,ij);
                case 2: return q.a_dr(i,ij);
                case 3: return q.a_cl(i,ij);
                case 4: return q.a_cc(i,ij);
                case 5: return q.a_cr(i,ij);
                case 6: return q.a_ul(i,ij);
                case 7: return q.a_uc(i,ij);
                default: return q.a_ur(i,ij);
            }
        }
    protected:
        /** A reference to the multigrid setup class. */
        S &q;
        /** A pointer to the matrix storage on the child grid (if it
         * exists). */
        M* t;
        /** Calculates the residual at a given grid point.
         * \param[in] i the horizontal co-ordinate of the grid point.
         * \param[in] ij the grid point index.
         * \return The residual. */
        inline V res(int i,int ij) {
            return b[ij]-q.mul_a(i,ij)-q.a_cc(i,ij)*z[ij];
        }
    private:
        /** Copying is disabled, since the class owns dynamically allocated
         * memory and OpenMP locks. These functions are not defined. */
        tgmg_base(const tgmg_base &);
        tgmg_base& operator=(const tgmg_base &);
        /** Returns the number of threads to request for the strip-based
         * Gauss--Seidel routines, which need one lock per thread. */
        inline int strip_threads() {
            int k=nthr_smooth<num_l?nthr_smooth:num_l;
            return k<1?1:k;
        }
        /** Returns the grid index of the first point in a strip.
         * \param[in] t the strip number.
         * \param[in] nt the total number of strips. */
        inline int strip_start(int t,int nt) {
            return static_cast<int>(static_cast<size_t>(t)*n/nt)*m;
        }
        void output(const char *filename,V *ff,double ax,double dx,double ay,double dy);
        /** The formulas for updating the points away from the edge of the grid. */
        typedef tgmg_update_type<S,V,M> upd;
        /** The number of threads that there is working memory for. */
        int nthr_w;
        /** Working memory that holds nine rows for each thread. */
        V* w;
        /** Updates a grid point using the general formula.
         * \param[in] i the horizontal co-ordinate of the grid point.
         * \param[in] ij the grid point index. */
        inline void gs_point(int i,int ij) {
            z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
        }
        bool row_range(int ne,int &t,int &js,int &je);
        template<bool zero> void sweep(tgmg_level<V,M> *h,bool down);
        void sweep_reverse(tgmg_level<V,M> *h);
        template<int kind> void gs_pair(int j,int ne);
        template<int kind> void gs_edge_row(int j);
        template<int kind,int K> TGMG_FLATTEN void gs_rows(int j);
        template<bool zero> void gs_pair_res(int j,int ne,V *e);
        TGMG_FLATTEN void res_row(int j,V *r);
        void r_row(V *r,V *u);
        void r_add(V *cp,V *u,double f,bool set);
        void r_pair(int j,V *re,V *wp,bool set0,bool set1);
        void r_tail(V *wp);
        void rat_line(M* tp,int j);
        void rat_point(M*& tp,int i,int j,int wy);
        void rat_general(M*& tp,int i,int j);
        TGMG_FLATTEN void compute_rat(M*& tp,int i,int ij);
        void compute_rat_bdry(M*& tp,unsigned int w,int i,int ij);
};

/** \brief Template representing the lower levels of a multigrid hierarchy. */
template<class V,class M>
class tgmg_level : public tgmg_base<tgmg_level<V,M>,V,M> {
    public:
        using tgmg_base<tgmg_level<V,M>,V,M>::m;
        using tgmg_base<tgmg_level<V,M>,V,M>::n;
        using tgmg_base<tgmg_level<V,M>,V,M>::mn;
        using tgmg_base<tgmg_level<V,M>,V,M>::z;
        using tgmg_base<tgmg_level<V,M>,V,M>::b;
        using tgmg_base<tgmg_level<V,M>,V,M>::x_prd;
        using tgmg_base<tgmg_level<V,M>,V,M>::y_prd;
        using tgmg_base<tgmg_level<V,M>,V,M>::q;
        using tgmg_base<tgmg_level<V,M>,V,M>::t;
        using tgmg_base<tgmg_level<V,M>,V,M>::nthr_max;
        using tgmg_base<tgmg_level<V,M>,V,M>::nthr_t;
        using tgmg_base<tgmg_level<V,M>,V,M>::clear_z;
        using tgmg_base<tgmg_level<V,M>,V,M>::gauss_seidel;
        using tgmg_base<tgmg_level<V,M>,V,M>::gauss_seidel_reverse;
        using tgmg_base<tgmg_level<V,M>,V,M>::gauss_seidel_from_zero;
        /** The calculated matrix entries for the grid. */
        M* const s;
        /** A pointer to the solution array on the parent grid. */
        V* y;
        /** The horizontal coarsening of the parent grid. */
        const tgmg_coarsen ux;
        /** The vertical coarsening of the parent grid. */
        const tgmg_coarsen uy;
        /** The number of horizontal grid points of the parent grid. */
        const int um;
        /** The number of vertical grid points of the parent grid. */
        const int un;
        using tgmg_base<tgmg_level<V,M>,V,M>::gs_mode;
        tgmg_level(const tgmg_coarsen &ux_,const tgmg_coarsen &uy_,char gs_mode_,V* y_)
            : tgmg_base<tgmg_level<V,M>,V,M>(*this,ux_.next(),uy_.next(),gs_mode_,new V[ux_.sm*uy_.sm],new V[ux_.sm*uy_.sm]),
            s(new M[static_cast<size_t>(10)*ux_.sm*uy_.sm]), y(y_), ux(ux_), uy(uy_), um(ux.m), un(uy.m) {}
        /** The class destructor clears the dynamically allocated
         * arrays for the solution, source terms, and matrix entries on
         * this level. */
        ~tgmg_level() {
            delete [] s;
            delete [] z;
            delete [] b;
        }
        void apply_t();
        /** Interpolates a pair of rows to the parent grid.
         * \param[in] j the first row on the parent grid. */
        inline void t_pair(int j) {t_double_line(y+j*um,z+(j>>1)*m);}
        void t_tail();
        /** Returns a pointer to the ten stored matrix entries for a grid
         * point. The index can exceed the range of an integer. */
        inline M* sp(int ij) {return s+static_cast<size_t>(10)*ij;}
        inline M a_dl(int i,int ij) {return *sp(ij);}
        inline M a_dc(int i,int ij) {return sp(ij)[1];}
        inline M a_dr(int i,int ij) {return sp(ij)[2];}
        inline M a_cl(int i,int ij) {return sp(ij)[3];}
        inline M a_cc(int i,int ij) {return sp(ij)[4];}
        inline M a_cr(int i,int ij) {return sp(ij)[5];}
        inline M a_ul(int i,int ij) {return sp(ij)[6];}
        inline M a_uc(int i,int ij) {return sp(ij)[7];}
        inline M a_ur(int i,int ij) {return sp(ij)[8];}
        inline V inv_cc(int i,int ij,V v) {return sp(ij)[9]*v;}
        V mul_a(int i,int ij);
        V mul_a_narrow(int i,int ij);
        /** Calculates the part of the product of the matrix and the solution that
         * comes from the rows above and below a grid point that is not on the edge
         * of the grid.
         * \param[in] i the horizontal index of the grid point.
         * \param[in] ij the overall index of the grid point. */
        inline V mul_a_rows(int i,int ij) {
            M *e=sp(ij);
            V *f=z+ij;
            return *e*f[-m-1]+e[1]*f[-m]+e[2]*f[1-m]+e[6]*f[m-1]+e[7]*f[m]+e[8]*f[m+1];
        }
        void print_rat();
        /** Applies Gauss--Seidel sweeps during the first part of the V-cycle,
         * when it is necessary to also set the solution array to zero. If the
         * number of sweeps is non-zero, the optimized gauss_seidel_from_zero
         * routine is applied in place of the first sweep.
         * \param[in] cyc the number of sweeps to apply. */
        inline void down_gs_iterations(const int cyc) {
            if(cyc==0) clear_z();
            else {
                gauss_seidel_from_zero();
                for(int i=1;i<cyc;i++) gauss_seidel();
            }
        }
    private:
        void t_double_line(V *yp,V *zp);
        void t_line(V *yp,V *zp);
        void t_line_blend(V *yp,V *zp,V *zq,double w);
};

/** \brief Describes how a data type is represented by the scalar types that are
 * used by LAPACK, for use in the direct solver, and in the routines that check a
 * problem class.
 *
 * The standard types are supported already. To use these features with a custom
 * type, define a specialization of this template that contains
 *
 * - scalar, one of float, double, std::complex<float>, std::complex<double>,
 * - size, the number of rows for a matrix type, or the number of components for
 *   a vector type,
 * - get(a,i,j), which returns the entry in row i and column j of a matrix, or
 *   component i of a vector with j equal to zero,
 * - set(a,i,v), which sets component i of a vector. This is not needed for
 *   matrix types.
 *
 * If the vector type has more components than there are rows in the matrix type,
 * then it is treated as several source terms for the same linear system. */
template<class T>
struct tgmg_lapack_type {
    typedef double scalar;
    static const int size=0;
    static inline double get(const T &a,int i,int j) {return 0.;}
    static inline void set(T &a,int i,double v) {}
};

/** \brief The description for types that are the same as a LAPACK scalar. */
template<class T>
struct tgmg_lapack_scalar {
    typedef T scalar;
    static const int size=1;
    static inline T get(const T &a,int i,int j) {return a;}
    static inline void set(T &a,int i,T v) {a=v;}
};
template<> struct tgmg_lapack_type<float> : public tgmg_lapack_scalar<float> {};
template<> struct tgmg_lapack_type<double> : public tgmg_lapack_scalar<double> {};
template<> struct tgmg_lapack_type<std::complex<float> > : public tgmg_lapack_scalar<std::complex<float> > {};
template<> struct tgmg_lapack_type<std::complex<double> > : public tgmg_lapack_scalar<std::complex<double> > {};

/** \brief Finds the real type that corresponds to a scalar type. */
template<class F> struct tgmg_real {typedef F type;};
template<class R> struct tgmg_real<std::complex<R> > {typedef R type;};

/** \brief Solves the linear system on the coarsest grid exactly.
 *
 * This uses the banded LU factorization in LAPACK. The linear system can be
 * singular, such as for the Poisson equation with Neumann boundary conditions,
 * where any constant can be added to the solution. The class finds the null
 * space of the matrix automatically. Any part of the source term that prevents
 * there from being a solution is removed, and the solution that is computed has
 * no component in the null space. */
template<class V,class M>
class tgmg_direct {
    public:
        /** The LAPACK scalar type. */
        typedef typename tgmg_lapack_type<V>::scalar F;
        /** The corresponding real type. */
        typedef typename tgmg_real<F>::type R;
        /** The number of rows in the matrix data type. */
        const int ms;
        /** The number of source terms that are represented by the vector data
         * type. */
        const int nrhs;
        /** The total number of unknowns. */
        int N;
        /** The number of null vectors of the matrix. */
        int nnull;
        tgmg_direct(int ms_,int nrhs_) : ms(ms_), nrhs(nrhs_), N(0), nnull(0),
            kl(0), lda(0), tol(0), ready(false) {}
        template<class G> void factor(G &g,double ratio);
        template<class G> void solve(G &g);
    private:
        /** The number of diagonals above and below the main diagonal. */
        int kl;
        /** The number of rows in the banded matrix storage. */
        int lda;
        /** The size of a matrix product that is treated as zero when looking
         * for null vectors. */
        R tol;
        /** Whether the factorization has been computed. */
        bool ready;
        /** The position of the first unknown at each grid point. */
        std::vector<int> pos;
        /** The pivot information. */
        std::vector<int> ip;
        /** The factorization, in the LAPACK banded format. */
        std::vector<F> ab;
        /** The scaling factors for the rows and columns. */
        std::vector<R> sc;
        /** The null vectors of the scaled matrix. */
        std::vector<F> nr;
        /** The null vectors of the conjugate transpose of the scaled matrix. */
        std::vector<F> nl;
        /** Work space for the source terms and the solutions. */
        std::vector<F> w;
        template<class G> int neighbor(G &g,int i,int j,int k);
        template<class G> int find_null(G &g,int p);
        void orthonormalize(std::vector<F> &x,int p);
        void project(const F *x,int p,F *y);
};

/** \brief The steps for applying a V-cycle to arrays that have a different data type
 * from the one that the V-cycle uses. The values are converted. */
template<class W,class V>
struct tgmg_redirect {
    template<class T,class S>
    static void apply(T &mg,S &q,const W *in,W *out,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
        const int m=mg.m,mn=mg.mn;
        V *const qz=q.z;
        q.z=mg.z;
#pragma omp parallel for num_threads(mg.nthr_smooth)
        for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++) mg.b[ij]=V(in[ij]);
        mg.v_cycle_from_zero(cyc_down,cyc_up,hcyc_bottom,symmetric);
#pragma omp parallel for num_threads(mg.nthr_smooth)
        for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++) out[ij]=W(mg.z[ij]);
        q.z=qz;
    }
};

/** \brief The steps for applying a V-cycle to arrays of the same data type. The
 * pointers to the source and solution are changed, so that nothing is copied. */
template<class V>
struct tgmg_redirect<V,V> {
    template<class T,class S>
    static void apply(T &mg,S &q,const V *in,V *out,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
        V *const b=mg.b,*const z=mg.z,*const qz=q.z;

        // The V-cycle does not change the source term on the top level
        mg.b=const_cast<V*>(in);
        mg.z=q.z=out;
        if(mg.ml_total>0) mg.mg[0]->y=out;
        mg.v_cycle_from_zero(cyc_down,cyc_up,hcyc_bottom,symmetric);
        mg.b=b;
        mg.z=z;
        q.z=qz;
        if(mg.ml_total>0) mg.mg[0]->y=z;
    }
};

/** \brief Template representing the top level of a multigrid hierarchy.
 * \tparam S the problem class.
 * \tparam V the data type of the source and solution.
 * \tparam M the data type of the matrix entries. If the problem class is derived
 *           from one of the base classes, then V and M can be omitted. */
template<class S,class V=typename S::vector_type,class M=typename S::matrix_type>
class tgmg : public tgmg_base<S,V,M> {
    public:
        using tgmg_base<S,V,M>::m;
        using tgmg_base<S,V,M>::n;
        using tgmg_base<S,V,M>::mn;
        using tgmg_base<S,V,M>::sm;
        using tgmg_base<S,V,M>::sn;
        using tgmg_base<S,V,M>::rat;
        using tgmg_base<S,V,M>::x_prd;
        using tgmg_base<S,V,M>::y_prd;
        using tgmg_base<S,V,M>::q;
        using tgmg_base<S,V,M>::z;
        using tgmg_base<S,V,M>::b;
        using tgmg_base<S,V,M>::c;
        using tgmg_base<S,V,M>::t;
        using tgmg_base<S,V,M>::l2_error;
        using tgmg_base<S,V,M>::jacobi;
        using tgmg_base<S,V,M>::clear_z;
        using tgmg_base<S,V,M>::up_gs_iterations;
        using tgmg_base<S,V,M>::gauss_seidel;
        using tgmg_base<S,V,M>::gauss_seidel_reverse;
        using tgmg_base<S,V,M>::sor;
        using tgmg_base<S,V,M>::zero_jacobi;
        using tgmg_base<S,V,M>::up_pass;
        using tgmg_base<S,V,M>::gs_mode;
        using tgmg_base<S,V,M>::apply_r;
        using tgmg_base<S,V,M>::nthr_max;
        using tgmg_base<S,V,M>::nthr_smooth;
        using tgmg_base<S,V,M>::nthr_t;
        using tgmg_base<S,V,M>::nthr_r;
        using tgmg_base<S,V,M>::nthr_simp;
        /** The number of child grids in the multigrid hierarchy. */
        int ml;
        /** The number of child grids that have been created. This can be larger
         * than the number in the hierarchy if the direct solver is used. */
        int ml_total;
        /** The solver to use on the coarsest grid, or a null pointer to use
         * smoothing sweeps. */
        tgmg_direct<V,M> *direct;
        /** Whether to use W-cycles instead of V-cycles. */
        bool w_cycle;
        /** The verbosity level for status messages. */
        int verbose;
        /** The convergence rate of the previous solve, measured as the number of
         * decimal digits by which the root mean square residual was reduced in each
         * iteration. */
        double conv_rate;
        /** The time for the next thread tuning. */
        double next_tune_time;
        /** An array of pointers to the child grids in the multigrid hierarchy.
         */
        tgmg_level<V,M>* mg[tgmg_max_levels];
        tgmg(S &q_,V* b_,V* z_);
        ~tgmg();
        void print_hierarchy();
        /** Sets up the multigrid hierarchy, computing the matrix entries on
         * all the grids, and performing tuning of the thread numbers on each
         * grid for each operation if needed. */
        inline void setup() {
            calculate_rat();
            try_tuning();
        }
        /** Tries tuning the thread numbers. It will only perform anything if
         * this has not been done since a specified time interval ago. */
        inline void try_tuning() {
#ifdef _OPENMP
            double t0=omp_get_wtime();
            if(t0>next_tune_time) {
                next_tune_time=t0+tgmg_retune_interval;
                tune_threads();
                if(verbose>=1) print_hierarchy();
            }
#endif
        }
        void calculate_rat();
        void use_direct_solver(int max_points=tgmg_direct_points);
        /** Chooses whether to use W-cycles instead of V-cycles. This affects all
         * of the functions that apply V-cycles, including those that solve the
         * linear system, and the precondition function. A W-cycle visits the
         * coarse grids more often, so that the linear systems on them are solved
         * more accurately.
         * \param[in] w whether to use W-cycles. */
        inline void use_w_cycle(bool w=true) {w_cycle=w;}
        void tune_threads(double res_factor=tgmg_default_resource_factor);
        void thread_speed_test(int l,int type,int &nthr,double lam);
        bool solve(int type,int per_loop,int max_loops,double omega=1,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10);
        bool solve(int type,tgmg_predict &tp,double omega=1,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10);
        /** Solves the linear system using the Jacobi method. It carries out
         * batches of Jacobi iterations, and checks after each to see if the
         * specified tolerance is reached, after which it terminates.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_jacobi() {
            return solve(0,jacobi_per_loop,max_jacobi_loops);
        }
        /** Solves the linear system using the Gauss--Seidel method. It carries
         * out batches of Gauss--Seidel iterations, and checks after each to
         * see if the specified tolerance is reached, after which it
         * terminates.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_gauss_seidel() {
            return solve(1,gs_per_loop,max_gs_loops);
        }
        /** Solves the linear system using the successive over-relaxation (SOR)
         * method. It carries out batches of SOR iterations, and checks after
         * each to see if the specified tolerance is reached, after which it
         * terminates.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_sor(double omega) {
            return solve(2,sor_per_loop,max_sor_loops,omega);
        }
        /** Solves the linear system using the full multigrid method. It
         * carries out batches of FMG cycles, and checks after each to see if
         * the specified tolerance is reached, after which it terminates.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom)
         *            configuration parameters to pass to the v_cycle routine.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_full_multigrid(int cyc_down=1,int cyc_up=1,int hcyc_bottom=10) {
            return solve(3,fmg_per_loop,max_fmg_loops,1,cyc_down,cyc_up,hcyc_bottom);
        }
        /** Solves the linear system using multigrid V-cycles. It carries out
         * batches of V-cycles, and checks after each to see if the specified
         * tolerance is reached, after which it terminates.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom)
         *            configuration parameters to pass to the v_cycle routine.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_v_cycle(int cyc_down=1,int cyc_up=1,int hcyc_bottom=10) {
            return solve(4,v_cycle_per_loop,max_v_cycle_loops,1,cyc_down,cyc_up,hcyc_bottom);
        }
        /** Solves the linear system using the Jacobi method, using the
         * adaptive approach for choosing iterations.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_jacobi(tgmg_predict &tp) {
            return solve(0,tp);
        }
        /** Solves the linear system using the Gauss--Seidel method, using the
         * adaptive approach for choosing iterations.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_gauss_seidel(tgmg_predict &tp) {
            return solve(1,tp);
        }
        /** Solves the linear system using the successive over-relaxation (SOR)
         * method, using the adaptive approach for choosing iterations.
         * \param[in] omega the over-relaxation parameter.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_sor(tgmg_predict &tp,double omega) {
            return solve(2,tp,omega);
        }
        /** Solves the linear system using the full multigrid method, using
         * the adaptive approach for choosing iterations.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom,cyc_top)
         *            configuration parameters to pass to the v_cycle routine.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_full_multigrid(tgmg_predict &tp,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10) {
            return solve(3,tp,1,cyc_down,cyc_up,hcyc_bottom);
        }
        /** Solves the linear system using multigrid V-cycles, using the
         * adaptive approach for choosing iterations.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom,cyc_top)
         *            configuration parameters to pass to the v_cycle routine.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_v_cycle(tgmg_predict &tp,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10) {
            return solve(4,tp,1,cyc_down,cyc_up,hcyc_bottom);
        }
        /** Solves the linear system using symmetric multigrid V-cycles, using
         * the adaptive approach for choosing iterations.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom,cyc_top)
         *            configuration parameters to pass to the v_cycle routine.
         * \return True if the tolerance was reached before the maximum number
         * of iterations, false otherwise. */
        inline bool solve_sym_v_cycle(tgmg_predict &tp,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10) {
            return solve(5,tp,1,cyc_down,cyc_up,hcyc_bottom);
        }

        void v_cycle(int cyc_down=1,int cyc_up=1,int hcyc_bottom=10,bool symmetric=false);
        void v_cycle_from_zero(int cyc_down=1,int cyc_up=1,int hcyc_bottom=10,bool symmetric=false);
        /** Applies one V-cycle as a preconditioner, which gives an approximate
         * solution to the linear system for a source term. The V-cycle always
         * starts from zero, so that this is a linear operation. The problem class
         * must have a pointer called z that its mul_a function uses. This is
         * changed during the V-cycle, but it is restored afterward, along with the
         * pointers in this class.
         *
         * If the arrays have a different data type from the one that is used by the
         * V-cycle, then the values are converted, using the arrays that this class
         * was created with.
         * \param[in] in the source term.
         * \param[out] out the approximate solution. The values that it contains
         *                 initially are ignored. It must not overlap the source
         *                 term.
         * \param[in] (cyc_down,cyc_up,hcyc_bottom,symmetric)
         *            configuration parameters for the V-cycle. By default it is
         *            symmetric, as required for the conjugate gradient method. */
        template<class W>
        inline void precondition(const W *in,W *out,int cyc_down=1,int cyc_up=1,int hcyc_bottom=10,bool symmetric=true) {
            tgmg_redirect<W,V>::apply(*this,q,in,out,cyc_down,cyc_up,hcyc_bottom,symmetric);
        }
        void fmg_pre(int cyc_down=1,int cyc_up=1,int hcyc_bottom=10,bool symmetric=false);
        double relative_residual();
        bool check_symmetric();
        bool check_consistent();
    private:
        bool sym_check(int ij,int ij2,M a,M a2,const char* p,const char* p2);
        bool cons_check(int i,int ij,int ij2,M a,const char* p);
        void bottom_solve(int hcyc_bottom,bool symmetric);
        void direct_factor();
        void direct_solve();
        template<bool zero> void v_cycle_top(int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric);
        void v_cycle_internal(int level,bool zero,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric);
        void w_cycle_internal(int level,bool zero,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric);
        void set_threads(int l,int type,int nthr);
        void do_thread_trial(int l,int type);
        inline double iters_and_error(int type,int iters,double omega,int cyc_down,int cyc_up,int hcyc_bottom) {
            for(int i=0;i<iters;i++) switch(type) {
                case 0: jacobi();break;
                case 1: gauss_seidel();break;
                case 2: sor(omega);break;
                case 3: fmg_pre(cyc_down,cyc_up,hcyc_bottom);
                case 4: v_cycle(cyc_down,cyc_up,hcyc_bottom);break;
                case 5: v_cycle(cyc_down,cyc_up,hcyc_bottom,true);
            }
            return l2_error();
        }
        inline void iters(int type,int iters,double omega,int cyc_down,int cyc_up,int hcyc_bottom) {
            for(int i=0;i<iters;i++) switch(type) {
                case 0: jacobi();break;
                case 1: gauss_seidel();break;
                case 2: sor(omega);break;
                case 3: fmg_pre(cyc_down,cyc_up,hcyc_bottom);
                case 4: v_cycle(cyc_down,cyc_up,hcyc_bottom);break;
                case 5: v_cycle(cyc_down,cyc_up,hcyc_bottom,true);
            }
        }
        /** Calculates the convergence rate. The library uses the mean square
         * residual, and so the factor of a half gives the digits for its square
         * root, which is proportional to the size of the error.
         * \param[in] i the number of iterations.
         * \param[in] iacc the initial mean square residual.
         * \param[in] acc the final mean square residual.
         * \return The rate in digits per iteration. */
        inline double digits_per_iter(int i,double iacc,double acc) {
            return 0.5*(log10(iacc)-log10(acc))/i;
        }
        inline void iter_message(int i,double acc) {
            printf("Iteration %d, residual %g\n",i,acc);
        }
        inline void bail_message(int i,double iacc,double acc) {
            conv_rate=digits_per_iter(i,iacc,acc);
            if(verbose==1) printf("Residual=%g not reached %g threshold after %d iterations\n",acc,q.acc,i);
            else if(verbose>=2) printf("%d iters, res %g->%g, %g digits per iter (bailed)\n",i,iacc,acc,conv_rate);
        }
        inline void status_message(int i,double iacc,double acc) {
            conv_rate=digits_per_iter(i,iacc,acc);
            if(verbose>=2) printf("%d iters, res %g->%g, %g digits per iter\n",i,iacc,acc,conv_rate);
        }
};

#endif

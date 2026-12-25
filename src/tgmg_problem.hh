// Base classes that make it simpler to write a problem class for use with TGMG.
// They contain the grid dimensions and the arrays, and they provide the mul_a and
// inv_cc functions, so that only the matrix entries need to be specified. This
// file is included by tgmg.hh.

#ifndef TGMG_PROBLEM_HH
#define TGMG_PROBLEM_HH

// Marks a function to be compiled separately from the code that calls it
#ifdef __GNUC__
#define TGMG_NOINLINE __attribute__((noinline))
#else
#define TGMG_NOINLINE
#endif

// Marks a function where all of the functions that it calls should be inlined. This
// is for loops that call the functions in the problem class many times, where the
// compiler's own choice depends on how often they are used elsewhere.
#ifdef __GNUC__
#define TGMG_FLATTEN __attribute__((flatten))
#else
#define TGMG_FLATTEN
#endif

/** \brief The machine epsilon to use when choosing an accuracy threshold for a
 * data type. */
template<class V>
struct tgmg_epsilon {
    static inline double value() {return std::numeric_limits<double>::epsilon();}
};
template<> struct tgmg_epsilon<float> {
    static inline double value() {return std::numeric_limits<float>::epsilon();}
};
template<> struct tgmg_epsilon<std::complex<float> > : public tgmg_epsilon<float> {};

/** \brief The parts of a problem class that do not depend on how the matrix is
 * specified. */
template<class V>
class tgmg_problem {
    public:
        /** The number of grid points in the horizontal direction. */
        const int m;
        /** The number of grid points in the vertical direction. */
        const int n;
        /** The total number of grid points. */
        const int mn;
        /** The periodicity in the x direction. */
        const bool x_prd;
        /** The periodicity in the y direction. */
        const bool y_prd;
        /** Whether the source and solution arrays were allocated internally. */
        const bool alloc;
        /** The mode to use for the Gauss--Seidel smoothing. (0=default) */
        char gs_mode;
        /** The threshold on the mean square residual at which to terminate the
         * multigrid solve. If this is not set, then a value is chosen during the
         * setup, using the size of the diagonal matrix entries. */
        double acc;
        /** The solution vector array. */
        V *z;
        /** The source term array. */
        V *b;
        /** Whether a grid point is on the edge of the grid.
         * \param[in] i the horizontal index of the grid point.
         * \param[in] ij the overall index of the grid point. */
        inline bool edge(int i,int ij) {return i==0||i==m-1||ij<m||ij>=mn-m;}
    protected:
        tgmg_problem(int m_,int n_,bool x_prd_,bool y_prd_,bool alloc_);
        ~tgmg_problem() {
            if(alloc) {
                delete [] b;
                delete [] z;
            }
        }
        template<class P> void choose_accuracy(P &p,int nthr);
    private:
        /** The most recent threshold that was chosen automatically. */
        double acc_auto;
        // These are not defined, since the class must not be copied
        tgmg_problem(const tgmg_problem&);
        tgmg_problem& operator=(const tgmg_problem&);
};

/** Initializes the grid dimensions, and allocates the arrays if needed.
 * \param[in] (m_,n_) the dimensions of the grid.
 * \param[in] (x_prd_,y_prd_) the periodicity of the grid.
 * \param[in] alloc_ whether to allocate the source and solution arrays, and set
 *                   them to zero. If not, then the pointers b and z must be set
 *                   to existing arrays. */
template<class V>
tgmg_problem<V>::tgmg_problem(int m_,int n_,bool x_prd_,bool y_prd_,bool alloc_)
    : m(m_), n(n_), mn(tgmg_grid_points(m_,n_)), x_prd(x_prd_), y_prd(y_prd_),
    alloc(alloc_), gs_mode(0), acc(-1.), z(alloc?new V[mn]:NULL),
    b(alloc?new V[mn]:NULL), acc_auto(-1.) {

    // On computers with several processors, memory is assigned to the processor
    // that first writes to it. Use the same division of the rows between threads
    // as in the multigrid routines, so that the memory is close to where it will
    // be used.
    if(alloc) {
#pragma omp parallel for
        for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++) z[ij]=b[ij]=V(0.);
    }
}

/** Chooses the threshold on the residual, unless it has been set already.
 * \param[in] p the problem class.
 * \param[in] nthr the number of threads to use. */
template<class V>
template<class P>
void tgmg_problem<V>::choose_accuracy(P &p,int nthr) {
    if(acc!=acc_auto) return;

    // Find the largest diagonal entry
    double t=0;
#pragma omp parallel num_threads(nthr)
    {
        double u=0;
#pragma omp for
        for(int j=0;j<mn;j+=m) for(int i=0;i<m;i++) {
            const double s=mod_sq(p.a_cc(i,i+j)*V(1.));
            if(s>u) u=s;
        }
#pragma omp critical
        {if(u>t) t=u;}
    }
    acc=acc_auto=t*tgmg_epsilon<V>::value()*tgmg_epsilon<V>::value()*1e8;
}

/** \brief Base class for problems where each grid point is connected to its eight
 * orthogonal and diagonal neighbors.
 *
 * A problem class P that is derived from this must define the nine functions
 * a_dl, a_dc, a_dr, a_cl, a_cc, a_cr, a_ul, a_uc, and a_ur that return the matrix
 * entries. In a non-periodic direction, any entry that refers to a point outside
 * the grid is ignored, which is the same as setting the solution to be zero there.
 * The inv_cc, mul_a, and mul_a_rows functions that are provided here can be
 * replaced by defining them in P.
 * \tparam P the problem class.
 * \tparam V the data type of the source and solution.
 * \tparam M the data type of the matrix entries.
 * \tparam diag whether there are entries for the diagonal neighbors. */
template<class P,class V=double,class M=V,bool diag=true>
class tgmg_nine_point : public tgmg_problem<V> {
    public:
        /** The data type of the source and solution, for use by the tgmg class. */
        typedef V vector_type;
        /** The data type of the matrix entries, for use by the tgmg class. */
        typedef M matrix_type;
        using tgmg_problem<V>::m;
        using tgmg_problem<V>::mn;
        using tgmg_problem<V>::x_prd;
        using tgmg_problem<V>::y_prd;
        using tgmg_problem<V>::z;
        /** Multiplies by the reciprocal of the central matrix entry.
         * \param[in] i the horizontal index of the grid point.
         * \param[in] ij the overall index of the grid point.
         * \param[in] v the value to multiply. */
        inline V inv_cc(int i,int ij,V v) {return (1./self().a_cc(i,ij))*v;}
        /** Calculates the product of the matrix and the solution at a grid point,
         * omitting the central matrix entry.
         * \param[in] i the horizontal index of the grid point.
         * \param[in] ij the overall index of the grid point. */
        inline V mul_a(int i,int ij) {
            if(i==0||i==m-1||ij<m||ij>=mn-m) return mul_a_edge(i,ij);
            P &p=self();

            // In a Gauss--Seidel sweep, the left neighbor has only just been
            // updated. By adding it last, the processor can work on the other
            // terms before it is available.
            return p.mul_a_rows(i,ij)+p.a_cr(i,ij)*z[ij+1]+p.a_cl(i,ij)*z[ij-1];
        }
        /** Calculates the part of the product of the matrix and the solution that
         * comes from the rows above and below a grid point. This is only used for
         * points that are not on the edge of the grid. It is optional in a problem
         * class, but it can make the Gauss--Seidel sweeps faster.
         * \param[in] i the horizontal index of the grid point.
         * \param[in] ij the overall index of the grid point. */
        inline V mul_a_rows(int i,int ij) {
            P &p=self();
            V *f=z+ij;
            V s=p.a_dc(i,ij)*f[-m]+p.a_uc(i,ij)*f[m];
            if(diag) s+=p.a_dl(i,ij)*f[-m-1]+p.a_dr(i,ij)*f[1-m]
                       +p.a_ul(i,ij)*f[m-1]+p.a_ur(i,ij)*f[m+1];
            return s;
        }
        /** Prepares the class for use. This is called when the coarse matrices are
         * calculated.
         * \param[in] nthr the number of threads to use. */
        inline void prepare(int nthr) {this->choose_accuracy(self(),nthr);}
    protected:
        tgmg_nine_point(int m_,int n_,bool x_prd_,bool y_prd_,bool alloc_=true)
            : tgmg_problem<V>(m_,n_,x_prd_,y_prd_,alloc_) {}
        /** Returns a reference to the problem class. */
        inline P& self() {return *static_cast<P*>(this);}
    private:
        V mul_a_edge(int i,int ij);
};

/** Calculates the product of the matrix and the solution at a grid point on the
 * edge of the grid, omitting the central matrix entry. This is kept separate from
 * mul_a so that the common case remains small enough for the compiler to
 * optimize it well.
 * \param[in] i the horizontal index of the grid point.
 * \param[in] ij the overall index of the grid point. */
template<class P,class V,class M,bool diag>
TGMG_NOINLINE V tgmg_nine_point<P,V,M,diag>::mul_a_edge(int i,int ij) {
    P &p=self();
    V *f=z+ij;
    V s(0.);

    // Find which neighbors are present, and compute the memory shifts to them,
    // taking into account periodicity
    const bool l=x_prd||i>0,r=x_prd||i<m-1,d=y_prd||ij>=m,u=y_prd||ij<mn-m;
    const int sl=i>0?-1:m-1,sr=i<m-1?1:1-m,
              sd=ij>=m?-m:mn-m,su=ij<mn-m?m:m-mn;

    // Assemble the terms
    if(d) s+=p.a_dc(i,ij)*f[sd];
    if(u) s+=p.a_uc(i,ij)*f[su];
    if(l) s+=p.a_cl(i,ij)*f[sl];
    if(r) s+=p.a_cr(i,ij)*f[sr];
    if(diag) {
        if(d&&l) s+=p.a_dl(i,ij)*f[sd+sl];
        if(d&&r) s+=p.a_dr(i,ij)*f[sd+sr];
        if(u&&l) s+=p.a_ul(i,ij)*f[su+sl];
        if(u&&r) s+=p.a_ur(i,ij)*f[su+sr];
    }
    return s;
}

/** \brief Base class for problems where each grid point is only connected to its
 * four orthogonal neighbors.
 *
 * A problem class P that is derived from this must define the five functions
 * a_dc, a_cl, a_cc, a_cr, and a_uc. Otherwise it is the same as tgmg_nine_point. */
template<class P,class V=double,class M=V>
class tgmg_five_point : public tgmg_nine_point<P,V,M,false> {
    public:
        inline M a_dl(int i,int ij) {return M(0.);}
        inline M a_dr(int i,int ij) {return M(0.);}
        inline M a_ul(int i,int ij) {return M(0.);}
        inline M a_ur(int i,int ij) {return M(0.);}
        /** Prepares the class for use. This will not compile if P defines any of
         * the functions for the diagonal neighbors, since they would not be used
         * by mul_a.
         * \param[in] nthr the number of threads to use. */
        inline void prepare(int nthr) {
            use_tgmg_nine_point_for_diagonal_entries(&P::a_dl);
            use_tgmg_nine_point_for_diagonal_entries(&P::a_dr);
            use_tgmg_nine_point_for_diagonal_entries(&P::a_ul);
            use_tgmg_nine_point_for_diagonal_entries(&P::a_ur);
            tgmg_nine_point<P,V,M,false>::prepare(nthr);
        }
    protected:
        tgmg_five_point(int m_,int n_,bool x_prd_,bool y_prd_,bool alloc_=true)
            : tgmg_nine_point<P,V,M,false>(m_,n_,x_prd_,y_prd_,alloc_) {}
    private:
        static inline void use_tgmg_nine_point_for_diagonal_entries(M (tgmg_five_point::*)(int,int)) {}
};

/** \brief Problem class that stores all of the matrix entries.
 *
 * With this class, a problem can be solved by filling in the matrix, without
 * writing a problem class. It uses ten matrix entries of memory per grid point. */
template<class V=double,class M=V>
class tgmg_matrix : public tgmg_nine_point<tgmg_matrix<V,M>,V,M> {
    public:
        using tgmg_problem<V>::m;
        using tgmg_problem<V>::mn;
        tgmg_matrix(int m_,int n_,bool x_prd_=false,bool y_prd_=false,bool alloc_=true)
            : tgmg_nine_point<tgmg_matrix<V,M>,V,M>(m_,n_,x_prd_,y_prd_,alloc_),
            s(new M[10*static_cast<size_t>(mn)]) {clear();}
        ~tgmg_matrix() {delete [] s;}
        /** Sets all of the matrix entries to zero. */
        void clear() {
#pragma omp parallel for
            for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++)
                for(int k=0;k<10;k++) sp(ij)[k]=M(0.);
        }
        /** Returns a reference to a matrix entry, so that it can be changed. After
         * changing any entries, call the setup or calculate_rat function of the
         * tgmg class.
         * \param[in] (i,j) the grid point for the row of the matrix.
         * \param[in] (di,dj) the position of the grid point for the column of the
         *                    matrix, relative to the first grid point. Each must
         *                    be -1, 0, or 1. */
        inline M& a(int i,int j,int di,int dj) {return sp(i+m*j)[4+di+3*dj];}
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
        /** Prepares the class for use, by storing the reciprocals of the central
         * matrix entries.
         * \param[in] nthr the number of threads to use. */
        void prepare(int nthr) {
#pragma omp parallel for num_threads(nthr)
            for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++) sp(ij)[9]=1./sp(ij)[4];
            this->choose_accuracy(*this,nthr);
        }
    protected:
        /** Returns a pointer to the matrix entries for a grid point. */
        inline M* sp(int ij) {return s+10*static_cast<size_t>(ij);}
    private:
        /** The matrix entries, followed by the reciprocal of the central one, for
         * each grid point. */
        M* const s;
};

// Called before the coarse matrices are calculated. If the problem class is
// derived from one of the base classes, then this lets it prepare. Nothing is done
// for any other problem class.
inline void tgmg_prepare(void *q,int nthr) {}
template<class P,class V,class M,bool diag>
inline void tgmg_prepare(tgmg_nine_point<P,V,M,diag> *q,int nthr) {
    static_cast<P*>(q)->prepare(nthr);
}

/** \brief Problem class that stores a copy of the matrix from another problem class,
 * usually in single precision.
 *
 * This is for using V-cycles as a preconditioner. The speed of a V-cycle can be
 * limited by the time to read the matrix from memory, and so storing the entries in
 * single precision can make it faster. The preconditioner does not have to be exact,
 * and so if the iterative method uses the original problem class to multiply by the
 * matrix, then the solution is still found in double precision. The copy is updated
 * each time that the setup or calculate_rat function of the tgmg class is called.
 * \tparam S the original problem class.
 * \tparam M the data type to store the matrix entries in, which must have a
 *           constructor that converts from the original type.
 * \tparam V the data type of the source and solution. This can be omitted if the
 *           original problem class is derived from one of the base classes. */
template<class S,class M=float,class V=typename S::vector_type>
class tgmg_copy : public tgmg_matrix<V,M> {
    public:
        using tgmg_problem<V>::m;
        using tgmg_problem<V>::mn;
        /** The original problem class. */
        S &orig;
        tgmg_copy(S &orig_) : tgmg_matrix<V,M>(orig_.m,orig_.n,orig_.x_prd,orig_.y_prd),
            orig(orig_) {this->gs_mode=orig.gs_mode;}
        /** Prepares the class for use, by copying the matrix entries.
         * \param[in] nthr the number of threads to use. */
        void prepare(int nthr) {
            tgmg_prepare(&orig,nthr);
#pragma omp parallel for num_threads(nthr)
            for(int j=0;j<mn;j+=m) for(int i=0;i<m;i++) {
                const int ij=i+j;
                M *p=this->sp(ij);
                *p=M(orig.a_dl(i,ij));
                p[1]=M(orig.a_dc(i,ij));
                p[2]=M(orig.a_dr(i,ij));
                p[3]=M(orig.a_cl(i,ij));
                p[4]=M(orig.a_cc(i,ij));
                p[5]=M(orig.a_cr(i,ij));
                p[6]=M(orig.a_ul(i,ij));
                p[7]=M(orig.a_uc(i,ij));
                p[8]=M(orig.a_ur(i,ij));
            }
            tgmg_matrix<V,M>::prepare(nthr);
        }
};

template<class S,class M,class V>
inline void tgmg_prepare(tgmg_copy<S,M,V> *q,int nthr) {q->prepare(nthr);}

#endif

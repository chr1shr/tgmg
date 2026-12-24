// Direct solver for the coarsest grid, using the banded LU factorization in
// LAPACK. This file is included by tgmg.cc. The LAPACK routines are only used if
// the TGMG_LAPACK macro is defined, so that the library can be used without it.

#ifdef TGMG_LAPACK

// LAPACK routines for factorizing and solving banded linear systems
extern "C" {
    void sgbtrf_(int *m,int *n,int *kl,int *ku,float *a,int *lda,int *ipivot,int *info);
    void dgbtrf_(int *m,int *n,int *kl,int *ku,double *a,int *lda,int *ipivot,int *info);
    void cgbtrf_(int *m,int *n,int *kl,int *ku,std::complex<float> *a,int *lda,int *ipivot,int *info);
    void zgbtrf_(int *m,int *n,int *kl,int *ku,std::complex<double> *a,int *lda,int *ipivot,int *info);
    void sgbtrs_(char *trans,int *n,int *kl,int *ku,int *nrhs,float *a,int *lda,int *ipivot,float *b,int *ldb,int *info);
    void dgbtrs_(char *trans,int *n,int *kl,int *ku,int *nrhs,double *a,int *lda,int *ipivot,double *b,int *ldb,int *info);
    void cgbtrs_(char *trans,int *n,int *kl,int *ku,int *nrhs,std::complex<float> *a,int *lda,int *ipivot,std::complex<float> *b,int *ldb,int *info);
    void zgbtrs_(char *trans,int *n,int *kl,int *ku,int *nrhs,std::complex<double> *a,int *lda,int *ipivot,std::complex<double> *b,int *ldb,int *info);
}

// Overloaded versions of the LAPACK routines for the four scalar types
inline void tgmg_gbtrf(int n,int k,float *a,int lda,int *ip,int &info) {sgbtrf_(&n,&n,&k,&k,a,&lda,ip,&info);}
inline void tgmg_gbtrf(int n,int k,double *a,int lda,int *ip,int &info) {dgbtrf_(&n,&n,&k,&k,a,&lda,ip,&info);}
inline void tgmg_gbtrf(int n,int k,std::complex<float> *a,int lda,int *ip,int &info) {cgbtrf_(&n,&n,&k,&k,a,&lda,ip,&info);}
inline void tgmg_gbtrf(int n,int k,std::complex<double> *a,int lda,int *ip,int &info) {zgbtrf_(&n,&n,&k,&k,a,&lda,ip,&info);}
inline void tgmg_gbtrs(char tr,int n,int k,int r,float *a,int lda,int *ip,float *b,int &info) {sgbtrs_(&tr,&n,&k,&k,&r,a,&lda,ip,b,&n,&info);}
inline void tgmg_gbtrs(char tr,int n,int k,int r,double *a,int lda,int *ip,double *b,int &info) {dgbtrs_(&tr,&n,&k,&k,&r,a,&lda,ip,b,&n,&info);}
inline void tgmg_gbtrs(char tr,int n,int k,int r,std::complex<float> *a,int lda,int *ip,std::complex<float> *b,int &info) {cgbtrs_(&tr,&n,&k,&k,&r,a,&lda,ip,b,&n,&info);}
inline void tgmg_gbtrs(char tr,int n,int k,int r,std::complex<double> *a,int lda,int *ip,std::complex<double> *b,int &info) {zgbtrs_(&tr,&n,&k,&k,&r,a,&lda,ip,b,&n,&info);}

// Overloaded functions for the magnitude and the complex conjugate
inline float tgmg_mag(float a) {return std::fabs(a);}
inline double tgmg_mag(double a) {return std::fabs(a);}
template<class R> inline R tgmg_mag(std::complex<R> a) {return std::abs(a);}
inline float tgmg_conj(float a) {return a;}
inline double tgmg_conj(double a) {return a;}
template<class R> inline std::complex<R> tgmg_conj(std::complex<R> a) {return std::conj(a);}

/** Calculates the position of a grid index in the ordering of the unknowns. If
 * the direction is periodic, then it is folded so that neighboring points,
 * including the first and the last, are at most two positions apart.
 * \param[in] i the grid index.
 * \param[in] m the number of grid points.
 * \param[in] prd the periodicity.
 * \return The position. */
inline int tgmg_fold(int i,int m,bool prd) {
    return prd?(2*i<m?2*i:2*(m-1-i)+1):i;
}

/** Finds the neighbor of a grid point.
 * \param[in] g the grid to consider.
 * \param[in] (i,j) the co-ordinates of the grid point.
 * \param[in] k the matrix entry that couples the point to the neighbor.
 * \return The grid index of the neighbor, or -1 if there isn't one. */
template<class V,class M>
template<class G>
int tgmg_direct<V,M>::neighbor(G &g,int i,int j,int k) {
    i+=k%3-1;j+=k/3-1;
    if(g.x_prd) i=i<0?i+g.m:(i>=g.m?i-g.m:i);
    if(g.y_prd) j=j<0?j+g.n:(j>=g.n?j-g.n:j);
    return i<0||i>=g.m||j<0||j>=g.n?-1:i+g.m*j;
}

/** Factorizes the linear system on a grid. If the system is singular, then this
 * also finds the null space.
 * \param[in] g the grid to consider.
 * \param[in] ratio the number of points in the original grid for each point in
 *                  this one. */
template<class V,class M>
template<class G>
void tgmg_direct<V,M>::factor(G &g,double ratio) {
    const int m=g.m,n=g.n,mn=g.mn;
    int i,j,k,l,r,c,ij,q,info;
    N=ms*mn;

    // Set the tolerance for null vectors, which must be larger than the effect
    // of rounding error. Each matrix entry is a sum of contributions from the
    // original grid, so its rounding error is proportional to the ratio.
    tol=(16+4*ratio)*std::numeric_limits<R>::epsilon();

    // Order the unknowns along the shorter direction to minimize the bandwidth
    pos.resize(mn);
    for(ij=j=0;j<n;j++) for(i=0;i<m;i++,ij++) {
        const int fi=tgmg_fold(i,m,g.x_prd),fj=tgmg_fold(j,n,g.y_prd);
        pos[ij]=ms*(m<=n?fi+m*fj:fj+n*fi);
    }

    // Find the bandwidth, and the largest entry in each row and column
    std::vector<R> mx(N,R(0));
    kl=0;
    for(ij=j=0;j<n;j++) for(i=0;i<m;i++,ij++) for(k=0;k<9;k++) {
        if((q=neighbor(g,i,j,k))<0) continue;
        const M e=g.a_entry(k,i,ij);
        l=pos[ij]>pos[q]?pos[ij]-pos[q]:pos[q]-pos[ij];
        if(l>kl) kl=l;
        for(r=0;r<ms;r++) for(c=0;c<ms;c++) {
            const R a=tgmg_mag(F(tgmg_lapack_type<M>::get(e,r,c)));
            if(a>mx[pos[ij]+r]) mx[pos[ij]+r]=a;
            if(a>mx[pos[q]+c]) mx[pos[q]+c]=a;
        }
    }
    kl+=ms-1;
    if(kl>N-1) kl=N-1;

    // Scale the rows and columns so that the largest entries are close to one.
    // Different parts of the system can have very different sizes, such as at
    // boundaries, and this should not be mistaken for the system being singular.
    sc.resize(N);
    for(l=0;l<N;l++) sc[l]=mx[l]>0?1/std::sqrt(mx[l]):R(1);

    // Assemble the matrix in the LAPACK banded format, and factorize it
    lda=3*kl+1;
    ab.assign(static_cast<size_t>(lda)*N,F(0));
    ip.resize(N);
    for(ij=j=0;j<n;j++) for(i=0;i<m;i++,ij++) for(k=0;k<9;k++) {
        if((q=neighbor(g,i,j,k))<0) continue;
        const M e=g.a_entry(k,i,ij);
        for(r=0;r<ms;r++) for(c=0;c<ms;c++) {
            const int row=pos[ij]+r,col=pos[q]+c;
            ab[2*kl+row-col+static_cast<size_t>(lda)*col]
                +=sc[row]*F(tgmg_lapack_type<M>::get(e,r,c))*sc[col];
        }
    }
    tgmg_gbtrf(N,kl,&ab[0],lda,&ip[0],info);
    if(info<0) tgmg_fatal_error("LAPACK banded factorization failed",TGMGPP_ERROR);

    // If the matrix is singular then a pivot can be zero. Replace it by a value
    // similar to the rounding error, so that solutions can be computed. Their
    // components in the null space are removed later.
    const R eps=std::numeric_limits<R>::epsilon();
    for(l=0;l<N;l++) {
        F &u=ab[2*kl+static_cast<size_t>(lda)*l];
        if(tgmg_mag(u)<eps) u=eps;
    }

    // Look for a single null vector first, since this is a quick way to check
    // that the matrix is not singular. If there is one, then test increasing
    // numbers of vectors until some of them are not null vectors.
    nnull=find_null(g,1);
    if(nnull==1) for(l=2;;l*=2) {
        if(l>N) l=N;
        nnull=find_null(g,l);
        if(nnull<l||l==N) break;
    }
    ready=true;
}

/** Searches for null vectors, using inverse iteration on a set of random
 * vectors.
 * \param[in] g the grid to consider.
 * \param[in] p the number of vectors to use.
 * \return The number of null vectors that were found. */
template<class V,class M>
template<class G>
int tgmg_direct<V,M>::find_null(G &g,int p) {
    int i,j,k,l,r,c,ij,q,info;

    // Create random vectors, using a separate generator so that this does not
    // affect any random numbers in the rest of the program
    unsigned int s=12345;
    nr.resize(static_cast<size_t>(N)*p);
    for(size_t e=0;e<nr.size();e++) {
        s=(1103515245u*s+12345u)&0x7fffffffu;
        nr[e]=F(R(s)/R(0x40000000)-R(1));
    }

    // Each pass amplifies the components of the vectors by the inverse square of
    // the singular values, so that the null vectors dominate
    for(l=0;l<2;l++) {
        tgmg_gbtrs('C',N,kl,p,&ab[0],lda,&ip[0],&nr[0],info);
        orthonormalize(nr,p);
        nl=nr;
        tgmg_gbtrs('N',N,kl,p,&ab[0],lda,&ip[0],&nr[0],info);
        orthonormalize(nr,p);
    }

    // Count the vectors for which multiplication by the matrix only gives
    // rounding error
    std::vector<F> ax(N);
    for(l=0;l<p;l++) {
        const F *x=&nr[static_cast<size_t>(N)*l];
        std::fill(ax.begin(),ax.end(),F(0));
        for(ij=j=0;j<g.n;j++) for(i=0;i<g.m;i++,ij++) for(k=0;k<9;k++) {
            if((q=neighbor(g,i,j,k))<0) continue;
            const M e=g.a_entry(k,i,ij);
            for(r=0;r<ms;r++) for(c=0;c<ms;c++) {
                const int row=pos[ij]+r,col=pos[q]+c;
                ax[row]+=sc[row]*F(tgmg_lapack_type<M>::get(e,r,c))*sc[col]*x[col];
            }
        }
        R t=0;
        for(i=0;i<N;i++) {const R a=tgmg_mag(ax[i]);t+=a*a;}
        if(!(std::sqrt(t)<=tol)) break;
    }
    return l;
}

/** Makes a set of vectors orthonormal, using the modified Gram--Schmidt method.
 * It is applied twice to each vector, to remove the effect of rounding error
 * when the vectors are almost parallel.
 * \param[in,out] x the vectors.
 * \param[in] p the number of vectors. */
template<class V,class M>
void tgmg_direct<V,M>::orthonormalize(std::vector<F> &x,int p) {
    for(int l=0;l<p;l++) {
        F *y=&x[static_cast<size_t>(N)*l];
        for(int pass=0,u=0;pass<2;pass++) {
            if(l>0) project(&x[0],l,y);

            // Divide by the largest entry before computing the norm, to avoid
            // any possibility of overflow. If nothing remains of the vector
            // then replace it by a unit vector.
            R a=0,t=0;
            int i;
            for(i=0;i<N;i++) {const R e=tgmg_mag(y[i]);if(e>a) a=e;}
            if(!(a>0)) {
                if(u==N) return;
                std::fill(y,y+N,F(0));y[u++]=F(1);
                a=1;pass=-1;
            }
            for(i=0;i<N;i++) {y[i]/=a;const R e=tgmg_mag(y[i]);t+=e*e;}
            t=1/std::sqrt(t);
            for(i=0;i<N;i++) y[i]*=t;
        }
    }
}

/** Removes the components of a vector in the directions of a set of orthonormal
 * vectors.
 * \param[in] x the orthonormal vectors.
 * \param[in] p the number of orthonormal vectors.
 * \param[in,out] y the vector to modify. */
template<class V,class M>
void tgmg_direct<V,M>::project(const F *x,int p,F *y) {
    for(int l=0;l<p;l++,x+=N) {
        F t(0);
        int i;
        for(i=0;i<N;i++) t+=tgmg_conj(x[i])*y[i];
        for(i=0;i<N;i++) y[i]-=t*x[i];
    }
}

/** Solves the linear system on a grid. If the system is singular, then the part
 * of the source term that prevents there from being a solution is removed first,
 * and the solution has no component in the null space.
 * \param[in] g the grid to consider. */
template<class V,class M>
template<class G>
void tgmg_direct<V,M>::solve(G &g) {
    int ij,l,r,info;
    if(!ready) tgmg_fatal_error("The coarse matrices must be calculated after calling use_direct_solver",TGMGPP_ERROR);

    // Collect the source terms, which can represent several systems with the
    // same matrix
    w.resize(static_cast<size_t>(N)*nrhs);
    for(ij=0;ij<g.mn;ij++) for(l=0;l<nrhs;l++) for(r=0;r<ms;r++) {
        const int row=pos[ij]+r;
        w[row+static_cast<size_t>(N)*l]=sc[row]*F(tgmg_lapack_type<V>::get(g.b[ij],r+ms*l,0));
    }

    // Solve the systems
    if(nnull>0) for(l=0;l<nrhs;l++) project(&nl[0],nnull,&w[static_cast<size_t>(N)*l]);
    tgmg_gbtrs('N',N,kl,nrhs,&ab[0],lda,&ip[0],&w[0],info);
    if(nnull>0) for(l=0;l<nrhs;l++) project(&nr[0],nnull,&w[static_cast<size_t>(N)*l]);

    // Store the solutions
    for(ij=0;ij<g.mn;ij++) for(l=0;l<nrhs;l++) for(r=0;r<ms;r++) {
        const int row=pos[ij]+r;
        tgmg_lapack_type<V>::set(g.z[ij],r+ms*l,sc[row]*w[row+static_cast<size_t>(N)*l]);
    }
}

/** Sets the multigrid method to use an exact solve on the coarsest grid, in place
 * of smoothing sweeps. This is useful for problems where the smoothing does not
 * work on very coarse grids, such as the Helmholtz equation. The hierarchy stops
 * at the first grid that is small enough. This function must be called before
 * the coarse matrices are calculated, and it requires that the library is
 * compiled with LAPACK support.
 * \param[in] max_points the maximum number of points in the coarsest grid. */
template<class S,class V,class M>
void tgmg<S,V,M>::use_direct_solver(int max_points) {
    const int vs=tgmg_lapack_type<V>::size,ms=tgmg_lapack_type<M>::size;
    if(vs==0||ms==0||vs%ms!=0)
        tgmg_fatal_error("The direct solver needs the data types to be described using tgmg_lapack_type",TGMGPP_ERROR);
    delete direct;
    direct=new tgmg_direct<V,M>(ms,vs/ms);

    // Find the first grid that is small enough, or the coarsest if none are
    ml=0;
    if(mn>max_points) while(ml<ml_total&&mg[ml++]->mn>max_points) {}
}

/** Factorizes the linear system on the coarsest grid. */
template<class S,class V,class M>
void tgmg<S,V,M>::direct_factor() {
    if(ml==0) direct->factor(*this,1.);
    else direct->factor(*mg[ml-1],double(mn)/mg[ml-1]->mn);
}

/** Solves the linear system on the coarsest grid exactly. */
template<class S,class V,class M>
void tgmg<S,V,M>::direct_solve() {
    if(ml==0) direct->solve(*this);
    else direct->solve(*mg[ml-1]);
}

#else

// If LAPACK is not available, then any attempt to use the direct solver results
// in an error message
template<class S,class V,class M>
void tgmg<S,V,M>::use_direct_solver(int max_points) {
    tgmg_fatal_error("The direct solver requires compiling with TGMG_LAPACK defined, and linking to LAPACK",TGMGPP_ERROR);
}
template<class S,class V,class M>
void tgmg<S,V,M>::direct_factor() {use_direct_solver(0);}
template<class S,class V,class M>
void tgmg<S,V,M>::direct_solve() {use_direct_solver(0);}

#endif

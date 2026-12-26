#include <algorithm>
#include <cstring>

#include "tgmg.hh"

/** The multigrid constructor determines constants from the multigrid setup
 * class, and creates the hierarchy of coarser grids.
 * \param[in] q_ the multigrid setup class to use.
 * \param[in] b_ a pointer to the source array.
 * \param[in] z_ a pointer to the solution array. */
template<class S,class V,class M>
tgmg<S,V,M>::tgmg(S &q_,V* b_,V* z_) : tgmg_base<S,V,M>(q_,tgmg_coarsen(q_.m,q_.x_prd),tgmg_coarsen(q_.n,q_.y_prd),q_.gs_mode,b_,z_), ml(0),
    ml_total(0), direct(NULL), w_cycle(false), verbose(1), conv_rate(std::numeric_limits<double>::max()), next_tune_time(-1.) {
    int am=sm,an=sn;
    const tgmg_coarsen *ux=&this->cx,*uy=&this->cy;
    V* y=z_;

    // Set up the multigrid hierarchy
    while(am*an>tgmg_grid_min) {
        if(ml==tgmg_max_levels) {
            fputs("Maximum levels exceeded\n",stderr);
            exit(TGMGPP_ERROR);
        }
        mg[ml]=new tgmg_level<V,M>(*ux,*uy,this->gs_mode,y);

        // If the level is too small to use as many threads as this one, then
        // only use one, so that the number of threads doesn't change
        if(mg[ml]->nthr_max!=nthr_max)
            mg[ml]->nthr_smooth=mg[ml]->nthr_r=mg[ml]->nthr_t=mg[ml]->nthr_simp=1;
        ux=&mg[ml]->cx;am=ux->sm;
        uy=&mg[ml]->cy;an=uy->sm;
        (ml==0?c:mg[ml-1]->c)=mg[ml]->b;
        (ml==0?t:mg[ml-1]->t)=mg[ml]->s;
        y=mg[ml]->z;
        ml_total=++ml;
    }
}

/** The multigrid destructor frees the memory used for the grid hierarchy. */
template<class S,class V,class M>
tgmg<S,V,M>::~tgmg() {
    delete direct;
    while(ml_total>0) delete mg[--ml_total];
}

/** Prints the grid hierarchy. */
template<class S,class V,class M>
void tgmg<S,V,M>::print_hierarchy() {
    printf("# Top grid level: (%d,%d) [%s,%s] {%d,%d,-,%d}\n",
           m,n,m&1?"odd":"even",n&1?"odd":"even",nthr_smooth,nthr_r,nthr_simp);
    for(int l=0;l<ml;l++) {
        int gm=mg[l]->m,gn=mg[l]->n;
        printf("# Grid level %2d : (%d,%d) [%s,%s] {%d,",
               l,gm,gn,gm&1?"odd":"even",gn&1?"odd":"even",mg[l]->nthr_smooth);
        if(l==ml-1) printf("-,%d,%d}\n",mg[l]->nthr_t,mg[l]->nthr_simp);
        else printf("%d,%d,%d}\n",mg[l]->nthr_r,mg[l]->nthr_t,mg[l]->nthr_simp);
    }
    if(direct!=NULL) printf("# Direct solver : %d unknowns, null space dimension %d\n",
                            direct->N,direct->nnull);
}

/** Calculates the relative residual of the current solution, which is the root
 * mean square of b-Az divided by the root mean square of b. If the problem class
 * is a tgmg_copy, then this is for the copy of the matrix, and setup() must be
 * called first.
 * \return The relative residual. If b is zero, then this is zero if the residual
 * is also zero, and infinity otherwise. */
template<class S,class V,class M>
double tgmg<S,V,M>::relative_residual() {

    // Find the sum of squares of the source term, adding up the rows in order so
    // that it does not depend on the number of threads
    double *cr=new double[n],bs=0;
#pragma omp parallel for num_threads(nthr_r)
    for(int j=0;j<n;j++) {
        double cl=0;
        for(int i=0,ij=j*m;i<m;i++,ij++) cl+=mod_sq(b[ij]);
        cr[j]=cl;
    }
    for(int j=0;j<n;j++) bs+=cr[j];
    delete [] cr;

    // Take the ratio of the sums, since the number of grid points cancels
    const double rs=this->mds();
    if(bs==0) return rs==0?0:std::numeric_limits<double>::infinity();
    return sqrt(rs/bs);
}

/** Calculates the sum of squares of residuals. Each row is summed by one
 * thread and the rows are then added in order, so that the result does not
 * depend on the number of threads or the order in which they finish, as it
 * would with an OpenMP reduction clause.
 * \return The sum. */
template<class S,class V,class M>
double tgmg_base<S,V,M>::mds() {
    double *cr=new double[n],c=0;
#pragma omp parallel for num_threads(nthr_r)
    for(int j=0;j<n;j++) {
        double cl=0;
        for(int i=0,ij=j*m;i<m;i++,ij++) cl+=mod_sq(b[ij]-q.mul_a(i,ij)-q.a_cc(i,ij)*z[ij]);
        cr[j]=cl;
    }
    for(int j=0;j<n;j++) c+=cr[j];
    delete [] cr;
    return c;
}

/** Carries out a Jacobi iteration, by creating a temporary array to store the
 * improved solution, and then copying it over the main solution array. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::jacobi() {
    V *zn=new V[mn];
#pragma omp parallel num_threads(nthr_smooth)
    {
#pragma omp for
        for(int j=0;j<mn;j+=m) {
            for(int i=0,ij=j;i<m;i++,ij++) zn[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
        }
#pragma omp for
        for(int j=0;j<mn;j+=m) {
            for(V *znp=zn+j,*zp=z+j,*ze=zp+m;zp<ze;) *(zp++)=*(znp++);
        }
    }
    delete [] zn;
}

/** Finds the range of rows that a thread should work on in a sweep. The rows are
 * divided into blocks of four, and each thread is given at least two blocks. If
 * there aren't enough, then some of the threads are left without any rows. This is
 * quicker than changing the number of threads in the team.
 * \param[in] ne the total number of rows.
 * \param[out] t the thread number.
 * \param[out] (js,je) the range of rows.
 * \return Whether this thread has the last range. */
template<class S,class V,class M>
bool tgmg_base<S,V,M>::row_range(int ne,int &t,int &js,int &je) {
#ifdef _OPENMP
    int nt=omp_get_num_threads();
    t=omp_get_thread_num();
#else
    int nt=1;
    t=0;
#endif
    if(nt>nthr_w) nt=nthr_w;
    if(nt>(ne>>3)) nt=ne<8?1:ne>>3;
    if(t>=nt) {js=je=ne;return false;}
    const int nb=(ne+3)>>2;
    js=4*static_cast<int>(static_cast<size_t>(nb)*t/nt);
    if(t==nt-1) {je=ne;return true;}
    je=4*static_cast<int>(static_cast<size_t>(nb)*(t+1)/nt);
    return false;
}

/** Updates all of the grid points on several rows that are two apart, going from
 * left to right, or from right to left for a reverse sweep. Since the rows are not
 * connected to each other, the processor can work on one while it waits for the
 * previous point on the other. The rows must not be the first or last in the
 * grid, unless this is a sweep of the odd rows from zero.
 * \tparam kind the type of sweep.
 * \tparam K the number of rows, either one or two.
 * \param[in] j the first row. */
template<class S,class V,class M>
template<int kind,int K>
TGMG_NOINLINE void tgmg_base<S,V,M>::gs_rows(int j) {
    const int d=2*m;
    S &p=q;V *const zz=z,*const bb=b;
    int i,ij,k;

    if(kind==tgmg_reverse) {
        for(k=0,ij=j*m+m-1;k<K;k++,ij+=d) gs_point(m-1,ij);
        for(i=m-2,ij=j*m+i;i>0;i--,ij--) {
            upd::template point<kind>(p,zz,bb,i,ij);
            if(K==2) upd::template point<kind>(p,zz,bb,i,ij+d);
        }
        if(m>1) for(k=0,ij=j*m;k<K;k++,ij+=d) gs_point(0,ij);
        return;
    }

    // Do the first point on each row. When starting from zero, its neighbors on
    // the row must be cleared if they are used.
    for(k=0,ij=j*m;k<K;k++,ij+=d) {
        if(kind==tgmg_zero_odd) z[ij]=q.inv_cc(0,ij,b[ij]);
        else {
            if(kind==tgmg_zero_even) {
                if(x_prd) z[ij+m-1]=V(0.);
                if(m>1) z[ij+1]=V(0.);
            }
            gs_point(0,ij);
        }
    }
    for(i=1,ij=j*m+1;i<m-1;i++,ij++) {
        upd::template point<kind>(p,zz,bb,i,ij);
        if(K==2) upd::template point<kind>(p,zz,bb,i,ij+d);
    }
    if(m>1) for(k=0,ij=j*m+m-1;k<K;k++,ij+=d) {
        if(kind==tgmg_zero_odd) {
            z[ij]=q.inv_cc(m-1,ij,(x_prd?b[ij]-q.a_cr(m-1,ij)*z[ij-m+1]:b[ij])-q.a_cl(m-1,ij)*z[ij-1]);
        } else gs_point(m-1,ij);
    }
}

/** Updates all of the grid points on the first or last row of the grid.
 * \tparam kind the type of sweep.
 * \param[in] j the row. */
template<class S,class V,class M>
template<int kind>
TGMG_NOINLINE void tgmg_base<S,V,M>::gs_edge_row(int j) {
    int i,ij;
    if(kind==tgmg_reverse) {
        for(i=m-1,ij=j*m+i;i>=0;i--,ij--) gs_point(i,ij);
    } else if(kind==tgmg_zero_even) {
        ij=j*m;
        if(x_prd) z[ij+m-1]=V(0.);
        for(i=0;i<m-1;i++,ij++) {z[ij+1]=V(0.);gs_point(i,ij);}
        gs_point(m-1,ij);
    } else for(i=0,ij=j*m;i<m;i++,ij++) gs_point(i,ij);
}

/** Updates two rows of the same color. The pairs of rows are the same however many
 * threads there are, so that the results are too.
 * \tparam kind the type of sweep.
 * \param[in] j the first row. The second one is two rows after it.
 * \param[in] ne the number of rows in the sweep. The second row is skipped if it is
 *               not one of them. */
template<class S,class V,class M>
template<int kind>
void tgmg_base<S,V,M>::gs_pair(int j,int ne) {
    const bool edge=kind!=tgmg_zero_odd,two=j+2<ne,
               e0=edge&&(j==0||j==n-1),e1=edge&&j+2==n-1;
    if(two&&!e0&&!e1) {gs_rows<kind,2>(j);return;}

    // Do the rows separately. In a reverse sweep the second row is done first,
    // since with three rows and periodicity in y the two are neighbors.
    for(int k=0;k<2;k++) {
        const bool second=(k==1)!=(kind==tgmg_reverse);
        if(second&&!two) continue;
        const int l=second?j+2:j;
        if(second?e1:e0) gs_edge_row<kind>(l);else gs_rows<kind,1>(l);
    }
}

/** Updates two even rows, and calculates their residuals. These are the last rows
 * to be updated, so the residual at a grid point is only due to its right neighbor
 * having changed after it was updated.
 * \tparam zero whether the sweep started from zero.
 * \param[in] j the first row.
 * \param[in] ne the number of rows in the sweep.
 * \param[out] e the residuals for the two rows, or a null pointer if they are not
 *               needed. They are not calculated for the first or last row of the
 *               grid, or at the first and last points of each row. */
template<class S,class V,class M>
template<bool zero>
void tgmg_base<S,V,M>::gs_pair_res(int j,int ne,V *e) {
    const int kind=zero?tgmg_zero_even:tgmg_forward;
    int k,l,i,ij;
    if(e!=NULL&&!zero) for(k=0,l=j;k<2&&l<ne;k++,l+=2)
        std::copy(z+l*m,z+(l+1)*m,e+k*m);
    gs_pair<kind>(j,ne);
    if(e!=NULL) for(k=0,l=j;k<2&&l<ne;k++,l+=2) if(l>0&&l<n-1) {
        V *r=e+k*m,*zp=z+l*m;
        ij=l*m+1;
        if(zero) for(i=1;i<m-1;i++,ij++) r[i]=V(0.)-q.a_cr(i,ij)*zp[i+1];
        else for(i=1;i<m-1;i++,ij++) r[i]=q.a_cr(i,ij)*(r[i+1]-zp[i+1]);
    }
}

/** Carries out a Gauss--Seidel sweep, with the odd rows followed by the even
 * rows. It can also do the interpolation beforehand and the restriction afterward,
 * so that the arrays are only read from memory once.
 *
 * Each thread goes through a range of rows, staying as close as possible behind
 * the interpolation with the odd rows, then with the even rows, and then with the
 * restriction. The first two even rows in the range have neighbors in the previous
 * range, so they are left until all of the odd rows are complete.
 * \tparam zero whether to assume that the solution was zero beforehand.
 * \param[in] h the child level to interpolate from, or a null pointer to skip
 *              this.
 * \param[in] down whether to restrict the residuals to the child level. */
template<class S,class V,class M>
template<bool zero>
void tgmg_base<S,V,M>::sweep(tgmg_level<V,M> *h,bool down) {

    // With periodicity in y and an odd number of rows, the first and last rows
    // are both even and are neighbors across the periodic boundary. The first
    // thread therefore does the last row, straight after it does the first one.
    const bool wrap=y_prd&&(n&1);
    const int ne=wrap?n-1:n,mr=cy.mr;
#pragma omp parallel num_threads(nthr_smooth)
    {
        int t,js,je;
        const bool last=row_range(ne,t,js,je),some=js<je;
        if(zero&&wrap&&t==0) for(int ij=ne*m;ij<mn;ij++) z[ij]=V(0.);

        // The working memory has three rows for the restriction, and then the
        // residuals for the four most recent even rows, and for the first two
        V *wp=w+static_cast<size_t>(9)*m*(some?t:0),*wr=wp+3*m,*wf=wr+4*m;

        // Interpolate the rows that will be used by the neighboring threads
        int jt=js+2,jr=js+4;
        const int jm=je<mr?je:mr;
        if(h!=NULL) {
            if(js<jm) h->t_pair(js);
            if(last) h->t_tail();
#pragma omp barrier
        }

        for(int j=js;j<je;j+=4) {
            if(h!=NULL) for(;jt<jm&&jt<=j+4;jt+=2) h->t_pair(jt);
            if(j+1<ne) gs_pair<zero?tgmg_zero_odd:tgmg_forward>(j+1,ne);
            if(j==js) continue;
            gs_pair_res<zero>(j,ne,down?wr+(j&4?2:0)*m:NULL);

            // Restrict any rows that are complete, along with their neighbors
            if(down) for(;jr<=j&&jr<mr&&jr+2<je;jr+=2)
                r_pair(jr,wr+((jr>>1)&3)*m,wp,jr==js+4,true);
        }
#pragma omp barrier
        if(some) gs_pair_res<zero>(js,ne,down?wf:NULL);
        if(wrap&&t==0) gs_edge_row<zero?tgmg_zero_even:tgmg_forward>(n-1);

        // Do the restriction for the rows that were left over
        if(down) {
#pragma omp barrier
            if(some) {
                if(js>0) r_pair(js-2,wr+(((js>>1)-1)&3)*m-static_cast<size_t>(9)*m,wp,false,true);
                if(js<mr) r_pair(js,wf,wp,js==0,true);
                if(js+2<mr) r_pair(js+2,wf+m,wp,false,jr==js+4);
            }
            if(last) for(;jr<mr;jr+=2) r_pair(jr,wr+((jr>>1)&3)*m,wp,false,true);
        }
    }
    if(down) r_tail(w);
}

/** Carries out a Gauss--Seidel sweep in reverse, with the even rows followed by
 * the odd rows. It can also do the interpolation beforehand.
 *
 * Each thread goes through a range of rows. The last two odd rows in the range
 * have neighbors in the next range, so they are left until all of the even rows are
 * complete.
 * \param[in] h the child level to interpolate from, or a null pointer to skip
 *              this. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::sweep_reverse(tgmg_level<V,M> *h) {

    // With periodicity in y and an odd number of rows, the first row is done
    // after the last one. The rows next to it must also wait.
    const bool wrap=y_prd&&(n&1);
    const int mr=cy.mr;
#pragma omp parallel num_threads(nthr_smooth)
    {
        int t,js,je,j,jt;
        const bool last=row_range(n,t,js,je);
        const bool wait=wrap&&t==0;

        // Interpolate the rows that will be used by the neighboring threads
        const int jm=last?(je<mr?je:mr):je-2;
        if(h!=NULL) {
            if(js<je) {
                if(js<mr) h->t_pair(js);
                if(last) h->t_tail();else h->t_pair(je-2);
            }
#pragma omp barrier
        }

        for(j=js,jt=js+2;j<je;j+=4) {
            if(h!=NULL) for(;jt<jm&&jt<=j+2;jt+=2) h->t_pair(jt);
            if(j>0||!wait) gs_pair<tgmg_reverse>(j,n);
            if(j>js&&(j>4||!wait)) gs_pair<tgmg_reverse>(j-3,n);
        }
#pragma omp barrier
        if(wait) {
            gs_pair<tgmg_reverse>(0,n);
            if(n>1) gs_pair<tgmg_reverse>(1,n);
        }

        // The rows are divided into blocks of four, and the loop finishes with j
        // at the end of the last block
        if(js<je&&j-3<n&&(j>4||!wait)) gs_pair<tgmg_reverse>(j-3,n);
    }
}

/** Carries out Gauss--Seidel sweeps on the way down the grid hierarchy, and then
 * restricts the residuals to the child level.
 * \tparam zero whether to assume that the solution was zero beforehand.
 * \param[in] cyc the number of sweeps. */
template<class S,class V,class M>
template<bool zero>
void tgmg_base<S,V,M>::down_pass(int cyc) {
    if(gs_mode<2&&cyc>0) {
        sweep<zero>(NULL,cyc==1);
        for(int i=2;i<=cyc;i++) sweep<false>(NULL,i==cyc);
    } else {
        if(zero) {
            if(cyc==0) clear_z();else gauss_seidel_from_zero();
        }
        for(int i=zero?1:0;i<cyc;i++) gauss_seidel();
        apply_r();
    }
}

/** Interpolates from the child level, and then carries out Gauss--Seidel sweeps on
 * the way up the grid hierarchy.
 * \param[in] h the child level.
 * \param[in] cyc the number of sweeps.
 * \param[in] symmetric whether to do the sweeps in reverse, for use in a symmetric
 *                      V-cycle. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::up_pass(tgmg_level<V,M> *h,int cyc,bool symmetric) {
    if(gs_mode<2&&cyc>0) {
        if(symmetric) sweep_reverse(h);else sweep<false>(h,false);
        cyc--;
    } else h->apply_t();
    up_gs_iterations(cyc,symmetric);
}

/** Carries out a Gauss-Seidel sweep, assuming that the solution was zero beforehand. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::gauss_seidel_from_zero() {
    if(gs_mode<2) sweep<true>(NULL,false);
    else {
        clear_z();
        gauss_seidel();
    }
}

/** Carries out a Gauss-Seidel sweep. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::gauss_seidel() {
    if(gs_mode<2) sweep<false>(NULL,false);
    else {

        // Strip-based Gauss-Seidel. Each thread sweeps its own band of rows.
        // Where two bands meet, the lower band's last row must wait until the
        // upper band's first row is done. Each thread signals this with its
        // own lock, which it sets on entry and unsets once its first row is
        // complete; a thread that has to wait sets and immediately unsets its
        // neighbor's lock. Every lock is therefore set and unset by a single
        // thread within a single parallel region, as OpenMP requires. Each
        // band has at least two rows, since nthr_max is at most n/2, so a
        // thread always releases its own lock before it waits on another's.
#pragma omp parallel num_threads(strip_threads())
        {
#ifdef _OPENMP
            int t=omp_get_thread_num(),nt=omp_get_num_threads();
#else
            int t=0,nt=1;
#endif
            int js=strip_start(t,nt),je=strip_start(t+1,nt);
            const bool sync=nt>1;
            if(sync) {
                lock(t);
#pragma omp barrier
            }
            for(int j=js;j<je;j+=m) {
                if(sync&&j==je-m&&(y_prd||t<nt-1)) {
                    int u=t==nt-1?0:t+1;
                    lock(u);unlock(u);
                }
                for(int i=0,ij=j;i<m;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
                if(sync&&j==js) unlock(t);
            }
        }
    }
}

/** Carries out a Gauss-Seidel sweep in reverse on the grid */
template<class S,class V,class M>
void tgmg_base<S,V,M>::gauss_seidel_reverse() {
    if(gs_mode<2) sweep_reverse(NULL);
    else {

        // Strip-based Gauss-Seidel in reverse, synchronized as in
        // gauss_seidel(): here each thread's first row is the top of its band,
        // and its last row must wait for the band below to do its top row.
#pragma omp parallel num_threads(strip_threads())
        {
#ifdef _OPENMP
            int t=omp_get_thread_num(),nt=omp_get_num_threads();
#else
            int t=0,nt=1;
#endif
            int js=strip_start(t,nt),je=strip_start(t+1,nt);
            const bool sync=nt>1;
            if(sync) {
                lock(t);
#pragma omp barrier
            }
            for(int j=je-1;j>=js;j-=m) {
                if(sync&&j==js+m-1&&(y_prd||t!=0)) {
                    int u=t==0?nt-1:t-1;
                    lock(u);unlock(u);
                }
                for(int i=m-1,ij=j;i>=0;i--,ij--) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
                if(sync&&j==je-1) unlock(t);
            }
        }
    }
}

/** Carries out a successive over-relation (SOR) sweep, using the red-black
 * ordering by rows: the even rows, then the odd rows.
 * \param[in] omega the factor by which to relax by, usually between 0 and 2.
 */
template<class S,class V,class M>
void tgmg_base<S,V,M>::sor(double omega) {

    // With periodicity in y and an odd number of rows, the first and last
    // rows are both even and are neighbors across the periodic boundary, so
    // the last row is done on its own once the other even rows are complete
    const int je=y_prd&&(n&1)?mn-m:mn;
#pragma omp parallel num_threads(nthr_smooth)
    {
#pragma omp for
        for(int j=0;j<je;j+=2*m) {
            for(int i=0,ij=j;i<m;i++,ij++) z[ij]+=omega*(q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij))-z[ij]);
        }
        if(je<mn) {
#pragma omp single
            for(int i=0,ij=je;i<m;i++,ij++) z[ij]+=omega*(q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij))-z[ij]);
        }
#pragma omp for
        for(int j=m;j<mn;j+=2*m) {
            for(int i=0,ij=j;i<m;i++,ij++) z[ij]+=omega*(q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij))-z[ij]);
        }
    }
}

/** Solves the linear system using one of the smoothing techniques. It performs
 * batches of smoothing cycles and checks after each to see if the specified
 * tolerance is reached, after which it terminates.
 * \param[in] type the type of smoothing to perform.
 * \param[in] per_loop the number of smoothing cycles to perform in each batch.
 * \param[in] omega the over-relaxation parameter, only used with SOR smoothing.
 * \param[in] (cyc_down,cyc_up,hcyc_bottom) V-cycle configuration parameters.
 * \return True if the tolerance was reached before the maximum number of
 * iterations, false otherwise. */
template<class S,class V,class M>
bool tgmg<S,V,M>::solve(int type,int per_loop,int max_loops,double omega,int cyc_down,int cyc_up,int hcyc_bottom) {
    double iacc=1,acc=0;int n=0;
    if(verbose>=2) iacc=l2_error();
    do {
        if(++n==max_loops) {
            bail_message(n*per_loop,iacc,acc);
            return false;
        }
        acc=iters_and_error(type,per_loop,omega,cyc_down,cyc_up,hcyc_bottom);
        if(verbose==3) iter_message(n*per_loop,acc);
    } while(acc>q.acc);
    status_message(n*per_loop,iacc,acc);
    return !std::isnan(acc);
}

/** Solves the linear system using one of the smoothing techniques and the
 * adaptive approach for choosing iterations.
 * \param[in] type the type of smoothing to perform.
 * \param[in] tp a class for predicting the number of smoothing steps needed.
 * \param[in] omega the over-relaxation parameter, only used with SOR smoothing.
 * \param[in] (cyc_down,cyc_up,hcyc_bottom) V-cycle configuration parameters.
 * \return True if the tolerance was reached before the maximum number of
 * iterations, false otherwise. */
template<class S,class V,class M>
bool tgmg<S,V,M>::solve(int type,tgmg_predict &tp,double omega,int cyc_down,int cyc_up,int hcyc_bottom) {
    int n=tp.lim/tp.mult,k=0;

    // Perform the predicted number of smoothing iterations
    double iacc=verbose>=2?l2_error():1,
           acc=iters_and_error(type,n,omega,cyc_down,cyc_up,hcyc_bottom);
    if(verbose==3) iter_message(n,acc);

    // Test the L2 error against the given threshold. If it's lower, then try
    // to decrease the smoothing iterations for the solve.
    if(acc<q.acc) {
        if(tp.lim>0) tp.lim-=1+tp.lim/tp.decay;
    } else {

        // If not, then try more smoothing operations, testing the
        // accuracy after every triangular number of iterations
        do {
            tp.lim+=++k*tp.mult;
            if(tp.lim>tp.max_thresh) {
                bail_message(n,iacc,acc);
                return false;
            }
            n+=k;
            acc=iters_and_error(type,k,omega,cyc_down,cyc_up,hcyc_bottom);
            if(verbose==3) iter_message(n,acc);
        } while(acc>=q.acc);
    }

    // Record the number of iterations and perform any extra smoothing
    // steps
    status_message(n,iacc,acc);
    iters(type,tp.extra_iters,omega,cyc_down,cyc_up,hcyc_bottom);
    tp.add_iters(n,k+1);
    return !std::isnan(acc);
}

/** Carries out a V-cycle.
 * \param[in] cyc_down the number of Gauss--Seidel sweeps to apply on the way
 *                     down the grid hierarchy.
 * \param[in] cyc_up the number of Gauss--Seidel sweeps to apply on the way up
 *                   the grid hierarchy, not including the top level.
 * \param[in] hcyc_bottom half the number of Gauss--Seidel sweeps to apply on
 *                        the bottom level of the grid hierarchy.
 * \param[in] symmetric whether to enable a symmetric V-cycle by doing half of
 *                      the Gauss--Seidel sweeps in reverse order. */
template<class S,class V,class M>
void tgmg<S,V,M>::v_cycle(int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    v_cycle_top<false>(cyc_down,cyc_up,hcyc_bottom,symmetric);
}

/** Carries out a V-cycle that starts from zero, ignoring the values that are in the
 * solution array. This is faster than clearing the array and then using the v_cycle
 * function, since the first Gauss--Seidel sweep omits the terms that are zero.
 * \param[in] (cyc_down,cyc_up,hcyc_bottom,symmetric)
 *            the parameters, which are the same as for v_cycle. */
template<class S,class V,class M>
void tgmg<S,V,M>::v_cycle_from_zero(int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    v_cycle_top<true>(cyc_down,cyc_up,hcyc_bottom,symmetric);
}

/** Carries out a V-cycle.
 * \tparam zero whether to start from zero.
 * \param[in] (cyc_down,cyc_up,hcyc_bottom,symmetric)
 *            the parameters, which are the same as for v_cycle. */
template<class S,class V,class M>
template<bool zero>
void tgmg<S,V,M>::v_cycle_top(int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {

    // If the top level is small enough to solve exactly, then nothing else is
    // needed
    if(ml==0&&direct!=NULL) {
        direct_solve();
        return;
    }

    // Only do the bulk of the V-cycle if levels are actually defined
    if(ml>0) {
        this->template down_pass<zero>(cyc_down);
        v_cycle_internal(0,true,cyc_down,cyc_up,hcyc_bottom,symmetric);
        up_pass(mg[0],cyc_up,symmetric);
    } else {
        if(zero) clear_z();
        for(int j=0;j<cyc_down;j++) gauss_seidel();
        up_gs_iterations(cyc_up,symmetric);
    }
}

/** Performs a partial V-cycle from a given level in the hierarchy.
 * \param[in] level the level to start from.
 * \param[in] zero whether to assume that the solution on this level was zero
 *                 beforehand.
 * \param[in] cyc_down the number of Gauss--Seidel sweeps to apply on the way
 *                     down the grid hierarchy.
 * \param[in] cyc_up the number of Gauss--Seidel sweeps to apply on the way up
 *                   the grid hierarchy, not including the top level.
 * \param[in] hcyc_bottom half the number of Gauss--Seidel sweeps to apply on
 *                        the bottom level of the grid hierarchy.
 * \param[in] symmetric whether to enable a symmetric V-cycle by doing half of
 *                      the Gauss--Seidel sweeps in reverse order. */
template<class S,class V,class M>
void tgmg<S,V,M>::v_cycle_internal(int level,bool zero,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    int i;
    if(w_cycle) {
        w_cycle_internal(level,zero,cyc_down,cyc_up,hcyc_bottom,symmetric);
        return;
    }

    // Propagate the solution down the hierarchy, smoothing at each step
    for(i=level;i<ml-1;i++) {
        if(zero||i>level) mg[i]->template down_pass<true>(cyc_down);
        else mg[i]->template down_pass<false>(cyc_down);
    }

    // Solve on the bottom level
    bottom_solve(hcyc_bottom,symmetric);

    // Propagate the solution up the hierarchy, smoothing at each step
    for(i=ml-1;i>level;i--) mg[i-1]->up_pass(mg[i],cyc_up,symmetric);
}

/** Performs a partial W-cycle from a given level in the hierarchy. On each level it
 * does two cycles, each of which calls this function for the next level. The bottom
 * level is only solved once each time, since this is either exact or uses many sweeps.
 * \param[in] (level,zero,cyc_down,cyc_up,hcyc_bottom,symmetric)
 *            the parameters, which are the same as for v_cycle_internal. */
template<class S,class V,class M>
void tgmg<S,V,M>::w_cycle_internal(int level,bool zero,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    if(level==ml-1) {
        bottom_solve(hcyc_bottom,symmetric);
        return;
    }
    for(int k=0;k<2;k++) {
        if(zero&&k==0) mg[level]->template down_pass<true>(cyc_down);
        else mg[level]->template down_pass<false>(cyc_down);
        w_cycle_internal(level+1,true,cyc_down,cyc_up,hcyc_bottom,symmetric);
        mg[level]->up_pass(mg[level+1],cyc_up,symmetric);
    }
}

/** Solves the linear system on the bottom level of the grid hierarchy, either
 * exactly or by using Gauss--Seidel sweeps.
 * \param[in] hcyc_bottom half the number of Gauss--Seidel sweeps to apply. This
 *                        is not used for the exact solve.
 * \param[in] symmetric whether to do half of the Gauss--Seidel sweeps in
 *                      reverse order. */
template<class S,class V,class M>
void tgmg<S,V,M>::bottom_solve(int hcyc_bottom,bool symmetric) {
    if(direct!=NULL) direct_solve();
    else {
        mg[ml-1]->down_gs_iterations(hcyc_bottom);
        mg[ml-1]->up_gs_iterations(hcyc_bottom,symmetric);
    }
}

/** Carries out a full multigrid iteration, apart from the final V-cycle.
 * \param[in] cyc_down the number of Gauss--Seidel sweeps to apply on the way
 *                     down the grid hierarchy.
 * \param[in] cyc_up the number of Gauss--Seidel sweeps to apply on the way up
 *                   the grid hierarchy, not including the top level.
 * \param[in] cyc_bottom the number of Gauss--Seidel sweeps to apply on the
 *                       bottom level of the grid hierarchy. */
template<class S,class V,class M>
void tgmg<S,V,M>::fmg_pre(int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    int i;

    // Only do the bulk of the V-cycle if levels are actually defined
    if(ml>0) {

        // Propagate the solution down the hierarchy, smoothing at each step
        this->template down_pass<false>(cyc_down);
        for(i=0;i<ml-1;i++) mg[i]->template down_pass<true>(cyc_down);

        // Solve on the bottom level
        bottom_solve(hcyc_bottom,symmetric);

        // Propagate the solution up the hierarchy, applying a partial V-cycle
        // at each step
        for(i=ml-1;i>0;i--) {
            mg[i-1]->up_pass(mg[i],cyc_up,symmetric);
            v_cycle_internal(i-1,false,cyc_down,cyc_up,hcyc_bottom,symmetric);
        }

        // Interpolate to the top level, and apply a final set of Gauss--Seidel
        // sweeps
        up_pass(mg[0],cyc_up,symmetric);
    } else {
        for(i=0;i<cyc_down;i++) gauss_seidel();
        up_gs_iterations(cyc_up,symmetric);
    }
}

/** Sets up the matrix entries on all grids by recursively conjugating with the
 * restriction and interpolation operators. If the direct solver is used, then
 * the matrix on the coarsest grid is factorized. */
template<class S,class V,class M>
void tgmg<S,V,M>::calculate_rat() {
    tgmg_prepare(&q,nthr_smooth);
    if(ml>0) {
        rat();for(int l=0;l<ml-1;l++) mg[l]->rat();
    }
    if(direct!=NULL) direct_factor();
}

/** Tunes the number of threads used in the multigrid hierarchy by performing timing tests.
 * \param[in] res_factor the factor by which to weight total consumed system
 *                       resources along with wall clock time. */
template<class S,class V,class M>
void tgmg<S,V,M>::tune_threads(double res_factor) {
    int nthr[4];
    for(int type=0;type<4;type++) nthr[type]=1;

    // Save the solution and source term on the top level, which belong to the
    // user. The arrays on the coarser levels hold nothing that must be kept.
    V *temp_z=new V[mn],*temp_b=new V[mn];
    std::copy(z,z+mn,temp_z);
    std::copy(b,b+mn,temp_b);

    // Clear the arrays on every level. Tuning normally happens during setup,
    // before the coarse arrays have ever been written, and timing on
    // indeterminate values is not meaningful, since denormals are slow for
    // reasons that have nothing to do with the number of threads. All levels
    // are cleared first because interpolation reads from the level below.
    std::fill(z,z+mn,V(0.));
    std::fill(b,b+mn,V(0.));
    for(int l=0;l<ml;l++) mg[l]->clear_arrays();

    // Tune the operations that use the solution array on each level
    for(int l=ml-1;l>=-1;l--) for(int type=0;type<(l==ml-1?2:4);type++)
        thread_speed_test(l,type,nthr[type],res_factor);

    // Put back the solution and the source term
    std::copy(temp_z,temp_z+mn,z);
    std::copy(temp_b,temp_b+mn,b);
    delete [] temp_b;
    delete [] temp_z;
}

/** Selects the number of threads to use for particular operation based on speed tests.
 * \param[in] l the level to consider (with -1 being this level).
 * \param[in] type the operation to consider (0: smoothing, 1: simple, 2:
 *                 interpolation, 3:restriction).
 * \param[in,out] nthr the maximum number of threads to test; on output, this
 *                     value is set to the chosen optimal value.
 * \param[in] res_factor the factor by which to weight total consumed system
 *                       resources along with wall clock time. */
template<class S,class V,class M>
void tgmg<S,V,M>::thread_speed_test(int l,int type,int &nthr,double res_factor) {
#ifdef _OPENMP
    int max_thr=type==2?mg[l+1]->nthr_max:(l==-1?nthr_max:mg[l]->nthr_max);
    if(nthr==1&&max_thr==nthr_max) {
        const double large=std::numeric_limits<double>::max();
        double min_f=large,f;

        // From the starting point, test decreasing numbers of threads
        for(int o=0;o<2;o++) {
            int k=o==0?nthr_max:1,s;
            if(o==0) do_thread_trial(l,type);
            set_threads(l,type,k);
            double t0=omp_get_wtime(),tbase=t0,del_t,min_t=large,t1;
            do {
                s=0;

                // Run a group timing tests, up to the specified duration
                do {
                    do_thread_trial(l,type);
                    s++;t1=omp_get_wtime();del_t=t1-t0;
                } while(del_t<tgmg_time_group);

                // Store the minimum time for the group
                t0=t1;
                del_t/=s;
                if(del_t<min_t) min_t=del_t;
            } while(t0-tbase<tgmg_time_max);

            // Compute measure of efficiency, using a combination of the
            // measured time and the total consumed system resources
            f=min_t*(1+res_factor*k);
            if(f<min_f) {min_f=f;nthr=k;}

            // If the efficiency measure is way off the best seen, then bail
            // out and skip the remaining tests
            if(f>tgmg_f_bail_factor*min_f) break;
        }
    }
    set_threads(l,type,nthr);
#endif
}

/** Performs a multigrid operation that operates on the solution vector on a
 * given level, for the purpose of thread tuning.
 * \param[in] l the level to consider (with -1 being this level).
 * \param[in] type the operation to consider (0: smoothing, 1: simple, 2:
 *                 interpolation, 3:restriction). */
template<class S,class V,class M>
void tgmg<S,V,M>::do_thread_trial(int l,int type) {
    if(type==0&&l<ml-1&&gs_mode<2) {

        // In a V-cycle, the smoothing is combined with the interpolation and
        // the restriction
        if(l==-1) {
            this->template down_pass<false>(1);
            up_pass(*mg,1,false);
        } else {
            mg[l]->template down_pass<true>(1);
            mg[l]->up_pass(mg[l+1],1,false);
        }
    } else if(l==-1) {
        switch(type) {
            case 0: gauss_seidel();break;
            case 1: zero_jacobi();break;
            case 2: (*mg)->apply_t();break;
            case 3: apply_r();
        }
    } else {
        switch(type) {
            case 0: mg[l]->gauss_seidel();break;
            case 1: mg[l]->zero_jacobi();break;
            case 2: mg[l+1]->apply_t();break;
            case 3: mg[l]->apply_r();
        }
    }
}

/** Sets the threads to use when operating on the solution vector on a
 * given level, for the purpose of thread tuning.
 * \param[in] l the level to consider (with -1 being this level).
 * \param[in] type the operation to consider (0: smoothing, 1: simple, 2:
 *                 interpolation, 3:restriction).
 * \param[in] nthr the number of threads to set. */
template<class S,class V,class M>
void tgmg<S,V,M>::set_threads(int l,int type,int nthr) {
    if(l==-1) {
        switch(type) {
            case 0: nthr_smooth=nthr;break;
            case 1: nthr_simp=nthr;break;
            case 2: (*mg)->nthr_t=nthr;break;
            case 3: nthr_r=nthr;
        }
    } else {
        switch(type) {
            case 0: mg[l]->nthr_smooth=nthr;break;
            case 1: mg[l]->nthr_simp=nthr;break;
            case 2: mg[l+1]->nthr_t=nthr;break;
            case 3: mg[l]->nthr_r=nthr;
        }
    }
}

/** Calculates the matrix product f$A'z\f$ at a grid point where \f$A'\f$ is a
 * matrix of all off-diagonal entries of \f$A\f$.
 * \param[in] i the horizontal co-ordinate of the grid point to consider.
 * \param[in] ij the grid point index.
 * \return The matrix product at the grid point. */
template<class V,class M>
V tgmg_level<V,M>::mul_a(int i,int ij) {
    M *e=sp(ij);V *f=z+ij;
    return ij<m?(m==1||n==1?mul_a_narrow(i,ij):
                 i==0?tsub_contrib(0,0):
                 i==m-1?tsub_contrib(2,0):
                 tsub_contrib(1,0)):
       ij>=mn-m?(m==1?mul_a_narrow(i,ij):
                 i==0?tsub_contrib(0,2):
                 i==m-1?tsub_contrib(2,2):
                 tsub_contrib(1,2)):
                (i==0?(m==1?mul_a_narrow(i,ij):
                 tsub_contrib(0,1)):
                 i==m-1?tsub_contrib(2,1):
                 tsub_contrib(1,1));
}

/** Calculates the matrix product as in the mul_a routine, for grids that are one
 * point wide in either direction. The stencil then extends beyond the grid on both
 * sides at once, which the expressions in mul_a do not allow for.
 * \param[in] i the horizontal co-ordinate of the grid point to consider.
 * \param[in] ij the grid point index.
 * \return The matrix product at the grid point. */
template<class V,class M>
V tgmg_level<V,M>::mul_a_narrow(int i,int ij) {
    const int j=ij/m;
    M *e=sp(ij);V ans=V(0.);
    for(int k=0;k<9;k++) if(k!=4) {
        int ci=i+k%3-1,cj=j+k/3-1;
        if(ci<0||ci>=m) {if(!x_prd) continue;ci+=ci<0?m:-m;}
        if(cj<0||cj>=n) {if(!y_prd) continue;cj+=cj<0?n:-n;}
        ans+=e[k]*z[ci+m*cj];
    }
    return ans;
}

/** Applies the interpolation operation, adding the solution at the current level
 * to the solution on the parent grid. */
template<class V,class M>
void tgmg_level<V,M>::apply_t() {
#pragma omp parallel for num_threads(nthr_t)
    for(int j=0;j<uy.mr;j+=2) t_pair(j);
    t_tail();
}

/** Interpolates to the final row in the regular section of the parent grid, and to
 * any rows after it. */
template<class V,class M>
void tgmg_level<V,M>::t_tail() {
    V *zp=z+(uy.mr>>1)*m,*yp=y+uy.mr*um;
    t_line(yp,zp);
    if(uy.end) {
        V *zq=y_prd?z:zp+m;
        for(int k=0;k<uy.k;k++) t_line_blend(yp+=um,zp,zq,uy.w[k]);
        if(!y_prd) t_line(yp+um,zq);
    }
}

/** Interpolates a pair of lines from the current grid to the parent grid. The
 * first coincides with a line on the current grid, and the second is midway
 * between that line and the next.
 * \param[in] yp a pointer to the start of the first line of the parent grid.
 * \param[in] zp a pointer to the start of the line of the current grid. */
template<class V,class M>
void tgmg_level<V,M>::t_double_line(V *yp,V *zp) {
    V *ze=zp+(ux.mr>>1),zi,zi2;
    while(zp<ze) {
        *yp+=*zp;zi=*zp+zp[m];
        yp[um]+=0.5*zi;yp++;
        zi2=*(zp++);zi+=*zp+zp[m];
        zi2+=*zp;
        *yp+=0.5*zi2;yp[um]+=0.25*zi;yp++;
    }
    zi=*zp+zp[m];
    *yp+=*zp;yp[um]+=0.5*zi;
    if(ux.end) {
        V *zq=x_prd?zp+(1-m):zp+1;
        zi2=*zq+zq[m];
        for(int k=0;k<ux.k;k++) {
            const double w=ux.w[k],wc=1.-w;yp++;
            *yp+=wc*(*zp)+w*(*zq);yp[um]+=0.5*(wc*zi+w*zi2);
        }
        if(!x_prd) {yp++;*yp+=*zq;yp[um]+=0.5*zi2;}
    }
}

/** Interpolates a single line from the current grid to the parent grid.
 * \param[in] yp a pointer to the start of the line of the parent grid.
 * \param[in] zp a pointer to the start of the line of the current grid. */
template<class V,class M>
void tgmg_level<V,M>::t_line(V *yp,V *zp) {
    V *ze=zp+(ux.mr>>1),zi;
    while(zp<ze) {
        *(yp++)+=*zp;
        zi=*(zp++);
        *(yp++)+=0.5*(zi+*zp);
    }
    *yp+=*zp;
    if(ux.end) {
        V *zq=x_prd?zp+(1-m):zp+1;
        for(int k=0;k<ux.k;k++) *(++yp)+=(1.-ux.w[k])*(*zp)+ux.w[k]*(*zq);
        if(!x_prd) *(++yp)+=*zq;
    }
}

/** Interpolates a single line on the parent grid that is between two lines on
 * the current grid.
 * \param[in] yp a pointer to the start of the line of the parent grid.
 * \param[in] (zp,zq) pointers to the start of the lines of the current grid.
 * \param[in] w the interpolation weight to apply to the second line. */
template<class V,class M>
void tgmg_level<V,M>::t_line_blend(V *yp,V *zp,V *zq,double w) {
    const double wc=1.-w;
    V *ze=zp+(ux.mr>>1),u=wc*(*zp)+w*(*zq),v;
    while(zp<ze) {
        zp++;zq++;
        v=wc*(*zp)+w*(*zq);
        *(yp++)+=u;
        *(yp++)+=0.5*(u+v);
        u=v;
    }
    *yp+=u;
    if(ux.end) {
        const int d=x_prd?1-m:1;
        v=wc*zp[d]+w*zq[d];
        for(int k=0;k<ux.k;k++) *(++yp)+=(1.-ux.w[k])*u+ux.w[k]*v;
        if(!x_prd) *(++yp)+=v;
    }
}

/** Calculates the residual at the current level and restricts it to the child
 * grid. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::apply_r() {
    const int mr=cy.mr;

    // Neighboring pairs of rows contribute to the same row on the child grid.
    // Set the values using every other pair, and then add the rest.
#pragma omp parallel num_threads(nthr_r<nthr_w?nthr_r:nthr_w)
    {
#ifdef _OPENMP
        V *wp=w+static_cast<size_t>(9)*m*omp_get_thread_num();
#else
        V *wp=w;
#endif
#pragma omp for
        for(int j=0;j<mr;j+=4) r_pair(j,NULL,wp,true,true);
#pragma omp for
        for(int j=2;j<mr;j+=4) r_pair(j,NULL,wp,false,j+2>=mr);
    }
    r_tail(w);
}

/** Calculates the residuals on a row.
 * \param[in] j the row.
 * \param[out] r the residuals. */
template<class S,class V,class M>
TGMG_NOINLINE void tgmg_base<S,V,M>::res_row(int j,V *r) {
    int i=0,ij=j*m;
    if(j>0&&j<n-1&&m>1) {
        S &p=q;V *const zz=z,*const bb=b;
        r[0]=res(0,ij);
        for(i=1,ij++;i<m-1;i++,ij++)
            r[i]=bb[ij]-upd::product(p,zz,i,ij)-p.a_cc(i,ij)*zz[ij];
    }
    for(;i<m;i++,ij++) r[i]=res(i,ij);
}

/** Restricts a row in the horizontal direction.
 * \param[in] r the values on the row.
 * \param[out] u the restricted values. */
template<class S,class V,class M>
TGMG_NOINLINE void tgmg_base<S,V,M>::r_row(V *r,V *u) {
    const int k=cx.mr>>1;
    int i;

    // Deal with the regular section of the grid
    if(k==0) *u=*r;
    else {
        *u=*r+0.5*r[1];
        for(i=1;i<k;i++) u[i]=r[2*i]+0.5*(r[2*i-1]+r[2*i+1]);
        u[k]=r[2*k]+0.5*r[2*k-1];
    }

    // Deal with any points inside the end cell of the child grid
    if(cx.end) {
        const int e=x_prd?0:k+1;
        if(!x_prd) u[e]=r[m-1];
        for(i=0;i<cx.k;i++) {
            V a=r[2*k+1+i];
            u[k]+=(1.-cx.w[i])*a;u[e]+=cx.w[i]*a;
        }
    }
}

/** Adds a multiple of some values to a row on the child grid.
 * \param[in] cp the start of the row on the child grid.
 * \param[in] u the values.
 * \param[in] f the multiple.
 * \param[in] set whether to overwrite the row instead of adding to it. */
template<class S,class V,class M>
inline void tgmg_base<S,V,M>::r_add(V *cp,V *u,double f,bool set) {
    int i;
    if(set) for(i=0;i<sm;i++) cp[i]=f*u[i];
    else for(i=0;i<sm;i++) cp[i]+=f*u[i];
}

/** Restricts the residuals on a pair of rows. The first coincides with a row on the
 * child grid, and the second is midway between that row and the next.
 * \param[in] j the first row.
 * \param[in] re the residuals on the first row, or a null pointer if they have not
 *               been calculated. These only include the points away from the edge
 *               of the grid.
 * \param[in] wp working memory for three rows.
 * \param[in] (set0,set1) whether to overwrite each of the rows on the child grid
 *                        instead of adding to them. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::r_pair(int j,V *re,V *wp,bool set0,bool set1) {
    V *cp=c+(j>>1)*sm,*u=wp+m,*v=u+m;
    if(re==NULL||j==0) {
        res_row(j,wp);
        r_row(wp,u);
    } else {
        re[0]=res(0,j*m);
        if(m>1) re[m-1]=res(m-1,j*m+m-1);
        r_row(re,u);
    }
    res_row(j+1,wp);
    r_row(wp,v);
    for(int i=0;i<sm;i++) {v[i]=0.5*v[i];u[i]+=v[i];}
    r_add(cp,u,1.,set0);
    r_add(cp+sm,v,1.,set1);
}

/** Restricts the residuals on the final row in the regular section of the grid, and
 * any rows after it.
 * \param[in] wp working memory for two rows. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::r_tail(V *wp) {
    const int nr=cy.mr>>1;
    V *cp=c+nr*sm,*u=wp+m;
    int j=cy.mr;
    res_row(j,wp);r_row(wp,u);r_add(cp,u,1.,nr==0);
    if(cy.end) {
        V *ce=y_prd?c:cp+sm;
        if(!y_prd) {res_row(n-1,wp);r_row(wp,u);r_add(ce,u,1.,true);}
        for(int k=0;k<cy.k;k++) {
            res_row(++j,wp);r_row(wp,u);
            r_add(cp,u,1.-cy.w[k],false);r_add(ce,u,cy.w[k],false);
        }
    }
}

/** Calculates the matrix entries on the child grid by conjugating the matrix
 * entries on this grid by the restriction and interpolation operators. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat() {
#pragma omp parallel for num_threads(nthr_smooth)
    for(int j=0;j<sn;j++) rat_line(t+static_cast<size_t>(10)*sm*j,j);

    if(y_prd&&sn==1) rat_collapse_y();
    if(x_prd&&sm==1) rat_collapse_x();
}

/** Calculates the elements of the matrix for a horizontal line in the child
 * grid, by conjugating with the restriction and interpolation operators.
 * \param[in] tp the memory location to start storing the matrix elements at.
 * \param[in] j the index of the line in the child grid. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_line(M* tp,int j) {
    const int wy=cy.mask(j),mh=cx.mr>>1,ij=m*cy.fine(j);
    int i=1;
    rat_point(tp,0,j,wy);

    // In the regular section of the grid, use the faster routine that does not
    // need to consider the boundaries
    if(wy==10) for(;i<mh;i++) compute_rat(tp,2*i,ij+2*i);
    for(;i<sm;i++) rat_point(tp,i,j,wy);
}

/** Calculates the elements of the matrix at one grid point on the child grid,
 * choosing the routine to use based on the neighboring cells.
 * \param[in,out] tp a reference to memory in which to store the matrix
 *                   elements.
 * \param[in] (i,j) the co-ordinates of the point on the child grid.
 * \param[in] wy the types of the cells below and above the point. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_point(M*& tp,int i,int j,int wy) {
    const int wx=cx.mask(i),fi=cx.fine(i);
    if(wx<0||wy<0) rat_general(tp,i,j);
    else compute_rat_bdry(tp,(wy<<4)|wx,fi,fi+m*cy.fine(j));
}

/** Calculates the elements of the matrix at one grid point on the child grid,
 * without making any assumptions about the interpolation weights. This is slower
 * than the other routines, and is only needed next to an uneven end cell.
 * \param[in,out] tp a reference to memory in which to store the matrix
 *                   elements.
 * \param[in] (i,j) the co-ordinates of the point on the child grid. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_general(M*& tp,int i,int j) {
    tgmg_stencil sx,sy;
    int k,l;
    cx.stencil(i,sx);
    cy.stencil(j,sy);
    for(k=0;k<9;k++) tp[k]=M(0.);

    // Loop over the grid points that contribute to this point
    for(int q=0;q<sy.n;q++) for(int p=0;p<sx.n;p++) {
        const double w=sx.w[p]*sy.w[q];
        const int fi=sx.p[p],fij=fi+m*sy.p[q];

        // Apply the interpolation in the x direction and then the y direction
        for(int f=0;f<3;f++) if(sy.on[q][f]) {
            M e[3];
            for(k=0;k<3;k++) e[k]=M(0.);
            for(l=0;l<3;l++) if(sx.on[p][l]) {
                const M a=a_entry(l+3*f,fi,fij);
                for(k=0;k<3;k++) if(sx.v[p][l][k]!=0.) e[k]+=(w*sx.v[p][l][k])*a;
            }
            for(l=0;l<3;l++) if(sy.v[q][f][l]!=0.)
                for(k=0;k<3;k++) tp[k+3*l]+=sy.v[q][f][l]*e[k];
        }
    }

    // Store reciprocal of central element and update pointer
    tp[9]=1./tp[4];tp+=10;
}

/** Combines matrix entries on a child grid that is periodic in x and one point
 * wide, where the left and right neighbors of a grid point are the grid point
 * itself. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_collapse_x() {
    for(M *tp=t,*te=t+static_cast<size_t>(10)*sn;tp<te;tp+=10) {
        tp[1]+=*tp+tp[2];*tp=M(0.0);tp[2]=M(0.0);
        tp[4]+=tp[3]+tp[5];tp[9]=1./tp[4];tp[3]=M(0.0);tp[5]=M(0.0);
        tp[7]+=tp[6]+tp[8];tp[6]=M(0.0);tp[8]=M(0.0);
    }
}

/** Combines matrix entries on a child grid that is periodic in y and one point
 * high, where the lower and upper neighbors of a grid point are the grid point
 * itself. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_collapse_y() {
    for(M *tp=t,*te=t+static_cast<size_t>(10)*sm;tp<te;tp+=10) {
        tp[3]+=*tp+tp[6];*tp=M(0.0);tp[6]=M(0.0);
        tp[4]+=tp[1]+tp[7];tp[9]=1./tp[4];tp[1]=M(0.0);tp[7]=M(0.0);
        tp[5]+=tp[2]+tp[8];tp[2]=M(0.0);tp[8]=M(0.0);
    }
}

/** Calculates the elements of the matrix at one grid point on the next level
 * down the hierarchy by conjugating with the restriction and interpolation
 * operators. This routine is specifically for a grid point in the bulk where
 * boundaries do not need to be accounted for.
 * \param[in,out] tp a reference to memory in which to store the matrix
 *                   elements.
 * \param[in] i the horizontal co-ordinate of the grid point.
 * \param[in] ij the grid point index. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::compute_rat(M*& tp,int i,int ij);

/** Calculates the elements of the matrix at one grid point on the next level
 * down the hierarchy by conjugating with the restriction and interpolation
 * operators, also taking into account modifications due to boundaries.
 * \param[in,out] tp a reference to memory in which to store the matrix
 *                   elements.
 * \param[in] w encoded information about which boundaries need to be accounted
 *              for.
 * \param[in] i the horizontal co-ordinate of the grid point.
 * \param[in] ij the grid point index. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::compute_rat_bdry(M*& tp,unsigned int w,int i,int ij);

/** Copies the source array into the solution array. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::b_to_z() {
#pragma omp parallel for num_threads(nthr_simp)
    for(int j=0;j<mn;j+=m) {
        for(V *bp=b+j,*zp=z+j,*ze=zp+m;zp<ze;) *(zp++)=*(bp++);
    }
}

/** Clears the solution and source term arrays. This is done with as many threads as
 * possible, since on computers with several processors, memory is assigned to the
 * processor that first writes to it. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::clear_arrays() {
#pragma omp parallel for num_threads(nthr_max)
    for(int j=0;j<mn;j+=m) for(int ij=j;ij<j+m;ij++) z[ij]=b[ij]=V(0.);
}

/** Clears the solution array. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::clear_z() {
#pragma omp parallel for num_threads(nthr_simp)
    for(int j=0;j<mn;j+=m) {
        for(V *zp=z+j,*ze=zp+m;zp<ze;) *(zp++)=V(0.);
    }
}

/** Carries out a Jacobi iteration assuming that the current solution is zero.
 * This is a quick operation and may provide a better initial guess for the
 * Gauss--Seidel sweeps than setting the solution to zero. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::zero_jacobi() {
#pragma omp parallel for num_threads(nthr_simp)
    for(int j=0;j<mn;j+=m) {
        for(int i=0,ij=j;i<m;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]);
    }
}

/** Saves a field to a file in the gnuplot matrix binary format. This is mainly
 * used for debugging and diagnostic purposes.
 * \param[in] filename the name of the file to save to.
 * \param[in] ff a pointer to the field to save. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::output(const char *filename,V *ff,double ax,double dx,double ay,double dy) {

    // Assemble the output filename and open the output file
    float *buf=new float[m+1];
    FILE *outf=fopen(filename,"wb");
    if(outf==NULL) {
        fputs("File output error\n",stderr);
        exit(TGMGPP_ERROR);
    }

    // Output the first line of the file
    int i,j;
    *buf=m;
    float *bp=buf+1,*be=buf+m+1;
    for(i=0;i<m;i++) *(bp++)=ax+i*dx;
    fwrite(buf,sizeof(float),m+1,outf);

    // Output the field values to the file
    V *fp=ff;
    for(j=0;j<n;j++) {
        *buf=ay+j*dy;bp=buf+1;
        while(bp<be) *(bp++)=float_output(*(fp++));
        fwrite(buf,sizeof(float),m+1,outf);
    }

    // Close the file
    fclose(outf);
    delete [] buf;
}

/** Outputs the matrix residual to a file.
 * \param[in] filename the name of the file to save to. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::output_res(const char* filename,double ax,double dx,double ay,double dy) {
    V *r=new V[mn];
#pragma omp parallel for num_threads(nthr_r)
    for(int j=0;j<mn;j+=m) {
        for(int i=0,ij=j;i<m;i++,ij++) r[ij]=res(i,ij);
    }
    output(filename,r,ax,dx,ay,dy);
    delete [] r;
}

#include "tgmg_direct.cc"

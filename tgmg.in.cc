#include <cstring>

#include "tgmg.hh"

/** The multigrid constructor determines constants from the multigrid setup
 * class, and creates the hierarchy of coarser grids.
 * \param[in] q_ the multigrid setup class to use.
 * \param[in] b_ a pointer to the source array.
 * \param[in] z_ a pointer to the solution array. */
template<class S,class V,class M>
tgmg<S,V,M>::tgmg(S &q_,V* b_,V* z_) : tgmg_base<S,V,M>(q_,q_.m,q_.n,q_.x_prd,q_.y_prd,q_.gs_mode,b_,z_), ml(0),
    verbose(1), conv_rate(std::numeric_limits<double>::max()), next_tune_time(-1.) {
    int am=sm,an=sn,um=m,un=n;
    V* y=z_;

    // Set up the multigrid hierarchy
    while(am*an>tgmg_grid_min) {
        if(ml==tgmg_max_levels) {
            fputs("Maximum levels exceeded\n",stderr);
            exit(TGMGPP_ERROR);
        }
        mg[ml]=new tgmg_level<V,M>(am,an,x_prd,y_prd,this->gs_mode,y,um,un);
        um=am;am=mg[ml]->sm;
        un=an;an=mg[ml]->sn;
        (ml==0?c:mg[ml-1]->c)=mg[ml]->b;
        (ml==0?t:mg[ml-1]->t)=mg[ml]->s;
        y=mg[ml]->z;
        ml++;
    }
}

/** The multigrid destructor frees the memory used for the grid hierarchy. */
template<class S,class V,class M>
tgmg<S,V,M>::~tgmg() {
    while(ml>0) delete mg[--ml];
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

/** Carries out a Gauss-Seidel sweep, assuming that the solution was zero beforehand. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::gauss_seidel_from_zero() {
    if(gs_mode<2) {

        // With periodicity in y and an odd number of rows, the first and last
        // rows are both even and are neighbors across the periodic boundary,
        // so the last row is done on its own once the others are complete
        const bool wrap=y_prd&&(n&1);
        const int je=wrap?mn-m:mn;
#pragma omp parallel num_threads(nthr_smooth)
       {

            // The first row's periodic neighbor below is the last row, which
            // must be zero when the first row is computed. No odd row reads
            // it, so it can be cleared alongside the odd rows.
            if(wrap) {
#pragma omp single nowait
                for(V* zp=z+mn-m;zp<z+mn;zp++) *zp=V(0.);
            }
#pragma omp for
            for(int j=m;j<mn;j+=2*m) {
                z[j]=q.inv_cc(0,j,b[j]);
                int ij=j+1;
                for(int i=1;i<m-1;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]-q.a_cl(i,ij)*z[ij-1]);
                if(m>1) z[ij]=q.inv_cc(m-1,ij,(x_prd?b[ij]-q.a_cr(m-1,ij)*z[ij-m+1]:b[ij])-q.a_cl(m-1,ij)*z[ij-1]);
            }
#pragma omp for
            for(int j=0;j<je;j+=2*m) {
                int ij=j;
                if(x_prd) z[ij+m-1]=V(0.);
                for(int i=0;i<m-1;i++,ij++) {z[ij+1]=0.;z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));}
                z[ij]=q.inv_cc(m-1,ij,b[ij]-q.mul_a(m-1,ij));
            }
            if(wrap) {
#pragma omp single
                {
                    int ij=je;
                    if(x_prd) z[ij+m-1]=V(0.);
                    for(int i=0;i<m-1;i++,ij++) {z[ij+1]=0.;z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));}
                    z[ij]=q.inv_cc(m-1,ij,b[ij]-q.mul_a(m-1,ij));
                }
            }
       }
    } else {
        clear_z();
        gauss_seidel();
    }
}

/** Carries out a Gauss-Seidel sweep. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::gauss_seidel() {
    if(gs_mode<2) {

        // Red-black ordering by rows: the odd rows, then the even rows. With
        // periodicity in y and an odd number of rows, the first and last rows
        // are both even and are neighbors across the periodic boundary, so the
        // last row is done on its own once the others are complete.
        const int je=y_prd&&(n&1)?mn-m:mn;
#pragma omp parallel num_threads(nthr_smooth)
        {
#pragma omp for
            for(int j=m;j<mn;j+=2*m) {
                for(int i=0,ij=j;i<m;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
            }
#pragma omp for
            for(int j=0;j<je;j+=2*m) {
                for(int i=0,ij=j;i<m;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
            }
            if(je<mn) {
#pragma omp single
                for(int i=0,ij=je;i<m;i++,ij++) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
            }
        }
    } else {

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
    if(gs_mode<2) {

        // The even rows, then the odd rows, each in reverse. With periodicity
        // in y and an odd number of rows, the first and last rows are both
        // even and are neighbors across the periodic boundary, so the first
        // row is done on its own once the others are complete.
        const bool wrap=y_prd&&(n&1);
#pragma omp parallel num_threads(nthr_smooth)
        {
            if(wrap) {
#pragma omp for
                for(int j=mn-1;j>m-1;j-=2*m) {
                    for(int i=m-1,ij=j;i>=0;i--,ij--) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
                }
#pragma omp single
                for(int i=m-1,ij=m-1;i>=0;i--,ij--) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
            } else {
#pragma omp for
                for(int j=m-1;j<mn;j+=2*m) {
                    for(int i=m-1,ij=j;i>=0;i--,ij--) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
                }
            }
#pragma omp for
            for(int j=2*m-1;j<mn;j+=2*m) {
                for(int i=m-1,ij=j;i>=0;i--,ij--) z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
            }
        }
    } else {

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
    int n=tp.lim/tp.mult;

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
        int k=0;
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
    tp.add_iters(n);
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
    for(int j=0;j<cyc_down;j++) gauss_seidel();

    // Only do the bulk of the V-cycle if levels are actually defined
    if(ml>0) {

        // Propagate the solution down the hierarchy, smoothing at each step
        apply_r();
        mg[0]->down_gs_iterations(cyc_down);
        v_cycle_internal(0,cyc_down,cyc_up,hcyc_bottom,symmetric);
        mg[0]->apply_t();
    }

    // Apply smoothing sweeps on the top level
    up_gs_iterations(cyc_up,symmetric);
}

/** Performs a partial V-cycle from a given level in the hierarchy.
 * \param[in] level the level to start from.
 * \param[in] cyc_down the number of Gauss--Seidel sweeps to apply on the way
 *                     down the grid hierarchy.
 * \param[in] cyc_up the number of Gauss--Seidel sweeps to apply on the way up
 *                   the grid hierarchy, not including the top level.
 * \param[in] hcyc_bottom half the number of Gauss--Seidel sweeps to apply on
 *                        the bottom level of the grid hierarchy.
 * \param[in] symmetric whether to enable a symmetric V-cycle by doing half of
 *                      the Gauss--Seidel sweeps in reverse order. */
template<class S,class V,class M>
void tgmg<S,V,M>::v_cycle_internal(int level,int cyc_down,int cyc_up,int hcyc_bottom,bool symmetric) {
    int i;

    // Propagate the solution down the hierarchy, smoothing at each step
    for(i=level;i<ml-1;i++) {
        if(i>level) mg[i]->down_gs_iterations(cyc_down);
        mg[i]->apply_r();
    }

    // Carry out smoothing sweeps on the bottom level
    mg[ml-1]->down_gs_iterations(hcyc_bottom);
    mg[ml-1]->up_gs_iterations(hcyc_bottom,symmetric);

    // Propagate the solution up the hierarchy, smoothing at each step
    for(i=ml-1;i>level;i--) {
        mg[i]->apply_t();
        mg[i-1]->up_gs_iterations(cyc_up,symmetric);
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
    int i,j;
    for(j=0;j<cyc_down;j++) gauss_seidel();

    // Only do the bulk of the V-cycle if levels are actually defined
    if(ml>0) {

        // Propagate the solution down the hierarchy, smoothing at each step
        apply_r();
        for(i=0;i<ml-1;i++) {
            mg[i]->down_gs_iterations(cyc_down);
            mg[i]->apply_r();
        }

        // Carry out smoothing sweeps on the bottom level
        mg[ml-1]->down_gs_iterations(hcyc_bottom);
        mg[ml-1]->up_gs_iterations(hcyc_bottom,symmetric);

        // Propagate the solution up the hierarchy, applying a partial V-cycle
        // at each step
        for(i=ml-1;i>0;i--) {
            mg[i]->apply_t();
            mg[i-1]->up_gs_iterations(cyc_up,symmetric);
            for(j=0;j<cyc_down;j++) mg[i-1]->gauss_seidel();
            v_cycle_internal(i-1,cyc_down,cyc_up,hcyc_bottom,symmetric);
        }

        // Interpolate to the top level
        mg[0]->apply_t();
    }

    // Apply a final set of Gauss--Seidel sweeps
    up_gs_iterations(cyc_up,symmetric);
}

/** Tunes the number of threads used in the multigrid hierarchy by performing timing tests.
 * \param[in] res_factor the factor by which to weight total consumed system
 *                       resources along with wall clock time. */
template<class S,class V,class M>
void tgmg<S,V,M>::tune_threads(double res_factor) {
    V* temp_z=new V[mn];
    V* temp_b=new V[mn];
    int nthr[4];
    for(int type=0;type<4;type++) nthr[type]=1;

    for(int l=ml-1;l>=-1;l--) {

        // Move the solution and the source term to temporary space
        V* cur_z=l==-1?z:mg[l]->z;
        V* cur_b=l==-1?b:mg[l]->b;
        size_t size_z=(l==-1?mn:mg[l]->mn)*sizeof(V);
        memcpy(temp_z,cur_z,size_z);
        memcpy(temp_b,cur_b,size_z);

        // The trial sweeps read both of these arrays, and tuning normally
        // happens during setup, before either has ever been written: on the
        // coarse levels they hold whatever the allocator handed over.
        // Timing on indeterminate values is not meaningful, since denormals
        // and NaNs are slow for reasons that have nothing to do with the
        // thread count being tested, so clear them first.
        for(int k=(l==-1?mn:mg[l]->mn)-1;k>=0;k--) cur_z[k]=cur_b[k]=V(0.);

        // Tune all four operations that use this solution array
        for(int type=0;type<(l==ml-1?2:4);type++)
            thread_speed_test(l,type,nthr[type],res_factor);

        // Put back the solution and the source term
        memcpy(cur_z,temp_z,size_z);
        memcpy(cur_b,temp_b,size_z);
    }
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
    if(l==-1) {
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

/** Applies the restriction operation, computing the residual at the current
 * level and projecting it the level below. */
template<class V,class M>
void tgmg_level<V,M>::apply_t() {

    // Deal with the bulk of the grid
#pragma omp parallel for num_threads(nthr_t)
    for(int j=0;j<n-(y_prd||(un&1)?1:2);j++) {
        V *yp=y+((j*um)<<1),*zp=z+j*m,*ze=zp+(m-(x_prd||(um&1)?1:2)),zi,zi2;
        while(zp<ze) {
            *yp+=*zp;zi=*zp+zp[m];
            yp[um]+=0.5*zi;yp++;
            zi2=*(zp++);zi+=*zp+zp[m];
            zi2+=*zp;
            *yp+=0.5*zi2;yp[um]+=0.25*zi;yp++;
        }
        *yp+=*zp;yp[um]+=0.5*(*zp+zp[m]);
        if(!(um&1)) {
            yp++;
            if(x_prd) {
                zi=*zp+zp[1-m];
                *yp+=0.5*zi;yp[um]+=0.25*(zi+zp[m]+zp[1]);
            } else {
                zp++;
                *yp+=*zp;yp[um]+=0.5*(*zp+zp[m]);
            }
        }
    }

    // Deal with the final line of the grid
    if(un&1) t_line(y+um*(un-1),z+m*(n-1));
    else {
        V *yp=y+um*(un-1),*zp=z+m*(n-1);
        if(y_prd) {
            t_line(yp-um,zp);
            V *ze=zp+(m-(x_prd||(um&1)?1:2)),zi;
            while(zp<ze) {
                zi=*zp+zp[m-mn];
                *(yp++)+=0.5*zi;zp++;
                *yp+=0.25*(zi+*zp+zp[m-mn]);yp++;
            }
            *yp+=0.5*(*zp+zp[m-mn]);
            if(!(um&1)) {
                yp++;
                if(x_prd) {
                    zi=*zp+zp[1-m];
                    *yp+=0.25*(*zp+zp[1-m]+zp[m-mn]+*z);
                } else {
                    zp++;
                    *yp+=0.5*(*zp+zp[m-mn]);
                }
            }
        } else {
            t_line(yp-um,zp-m);
            t_line(yp,zp);
        }
    }
}

/** Interpolates a single line from the current grid to the parent grid.
 * \param[in] yp a pointer to the start of the line of the parent grid.
 * \param[in] zp a pointer to the start of the line of the current grid. */
template<class V,class M>
void tgmg_level<V,M>::t_line(V *yp,V* zp) {
    V *ze=zp+(m-(x_prd||(um&1)?1:2)),zi;
    while(zp<ze) {
        *(yp++)+=*zp;
        zi=*(zp++);
        *(yp++)+=0.5*(zi+*zp);
    }
    *yp+=*zp;
    if(!(um&1)) yp[1]+=x_prd?0.5*(*zp+zp[1-m]):zp[1];
}

/** Calculates the residual at the current level and restricts it to the child
 * grid. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::apply_r() {

    // Handle the first bulk pass where the residuals are set into the child
    // array
#pragma omp parallel for num_threads(nthr_r)
    for(int j=0;j<n-2;j+=4) r_double_line_set(c+sm*(j>>1),j*m);

    // Handle the boundary lines, taking into account periodicity if necessary
    V *cp=c+((n-1)>>1)*sm;
    int ij=m*((n-1)&~1);
    if((y_prd||(n&1)?sn:sn-1)&1) r_line_set(cp,ij);else r_line_add(cp,ij);
    if((n&1)==0) {
        ij+=m;
        if(y_prd) r_periodic_line_add(cp,ij);
        else r_line_set(cp+sm,ij);
    }

    // Handle the second bulk pass where the residuals are added to the
    // existing values in the child array
#pragma omp parallel for num_threads(nthr_r)
    for(int j=2;j<n-2;j+=4) r_double_line_add(c+sm*(j>>1),j*m);
}

template<class S,class V,class M>
void tgmg_base<S,V,M>::r_double_line_set(V* cp,int ij);

template<class S,class V,class M>
void tgmg_base<S,V,M>::r_double_line_add(V* cp,int ij);

template<class S,class V,class M>
void tgmg_base<S,V,M>::r_line_set(V* cp,int ij);

template<class S,class V,class M>
void tgmg_base<S,V,M>::r_line_add(V* cp,int ij);

template<class S,class V,class M>
void tgmg_base<S,V,M>::r_periodic_line_add(V* cp,int ij);

/** Calculates the matrix entries on the child grid by conjugating the matrix
 * entries on this grid by the restriction and interpolation operators. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat() {
    const size_t sm5=static_cast<size_t>(5)*sm;
    if(y_prd) {
        if((n&1)==0) {
            rat_line(t,176,0); //IR
#pragma omp parallel for num_threads(nthr_smooth)
            for(int j=2;j<n;j+=2) rat_line(t+sm5*j,160,j*m); //RR
        } else if(n==1) rat_line(t,80,0); //DD
        else {
            rat_line(t,144,0); //DR
#pragma omp parallel for num_threads(nthr_smooth)
            for(int j=2;j<n-2;j+=2) rat_line(t+sm5*j,160,j*m); //RR
            rat_line(t+sm5*(2*(sn-1)),96,(n-1)*m); //RD
        }
        if(sn==1) rat_collapse_y();
    } else {
        if(n==1) rat_line(t,0,0); //HH
        else if(n==2) {
            rat_line(t,64,0); //HD
            rat_line(t+sm5*2,16,m); //DH
        } else {
            rat_line(t,128,0); //HR
#pragma omp parallel for num_threads(nthr_smooth)
            for(int j=2;j<n-2;j+=2) rat_line(t+sm5*j,160,j*m); //RR
            if(n&1) rat_line(t+sm5*(2*(sn-1)),32,(n-1)*m); //RH
            else {
                rat_line(t+sm5*(2*(sn-2)),96,(n-2)*m); //RD
                rat_line(t+sm5*(2*(sn-1)),16,(n-1)*m); //DH
            }
        }
    }
    if(x_prd&&sm==1) rat_collapse_x();
}

/** Calculates the elements of the matrix for a horizontal line in the child
 * grid, by conjugating with the restriction and interpolation operators.
 * \param[in] tp the memory location to start storing the matrix elements at.
 * \param[in] wy a mask giving the boundary information in the y direction.
 * \param[in] ij the grid point index of the first point in the line to
 *               consider. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_line(M* tp,unsigned int wy,int ij) {
    int i;
    if(x_prd) {
        if((m&1)==0) {
            compute_rat_bdry(tp,wy|11,0,ij);ij+=2; //IR
            if(wy==160) {for(i=2;i<m;i+=2,ij+=2) compute_rat(tp,i,ij);}
            else for(i=2;i<m;i+=2,ij+=2) compute_rat_bdry(tp,wy|10,i,ij); //RR
        } else if(m==1) compute_rat_bdry(tp,wy|5,0,ij); //DD
        else {
            compute_rat_bdry(tp,wy|9,0,ij);ij+=2; //DR
            if(wy==160) {for(i=2;i<m-2;i+=2,ij+=2) compute_rat(tp,i,ij);}
            else for(i=2;i<m-2;i+=2,ij+=2) compute_rat_bdry(tp,wy|10,i,ij); //RR
            compute_rat_bdry(tp,wy|6,i,ij); //RD
        }
    } else {
        if(m==1) compute_rat_bdry(tp,wy,0,ij); //HH
        else if(m==2) {
            compute_rat_bdry(tp,wy|4,0,ij); //HD
            compute_rat_bdry(tp,wy|1,1,ij+1); //DH
        } else {
            compute_rat_bdry(tp,wy|8,0,ij);ij+=2; //HR
            if(wy==160) {for(i=2;i<m-2;i+=2,ij+=2) compute_rat(tp,i,ij);}
            else for(i=2;i<m-2;i+=2,ij+=2) compute_rat_bdry(tp,wy|10,i,ij); //RR
            if(m&1) compute_rat_bdry(tp,wy|2,i,ij); //RH
            else {
                compute_rat_bdry(tp,wy|6,i,ij); //RD
                compute_rat_bdry(tp,wy|1,i+1,ij+1); //DH
            }
        }
    }
}

/** Combines matrix entries on a child grid that is periodic in x and one point
 * wide, where the left and right neighbors of a grid point are the grid point
 * itself. */
template<class S,class V,class M>
void tgmg_base<S,V,M>::rat_collapse_x() {
    printf("X %d %d %d %d\n",m,n,sm,sn);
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
    printf("Y %d %d %d %d\n",m,n,sm,sn);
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
    output(filename,r,ax,dx,ax,dy);
    delete [] r;
}

// Regression test for the multigrid operators. For every small grid size and
// choice of periodicity, a problem with random stencil entries is created, and
// each operation on every level of the hierarchy is compared with the same
// calculation done using dense matrices. The results are also checked to be the same
// for any number of threads. This is repeated for a problem class that contains all
// of the functions, and for ones that use the base classes in tgmg_problem.hh. The
// cycles are also tested with custom data types. Run it using "make check".

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "tgmg.hh"

typedef std::vector<double> dvec;
typedef std::vector<dvec> dmat;

/** The tolerance on the difference between two results. */
const double tol=1e-10;

/** Returns a random number between -1 and 1. */
inline double rnd() {return 2.*rand()/RAND_MAX-1.;}

/** A set of random diagonally dominant stencils. */
struct rand_stencil {
    const int gm,gn,gmn;
    const bool gx_prd,gy_prd;
    /** Whether there are entries for the diagonal neighbors. */
    const bool diag;
    /** The number of times a stencil entry was requested at an invalid grid
     * point. */
    int bad;
    dvec A;
    /** Creates the stencils.
     * \param[in] outside the value for entries that refer to a point outside the
     *                    grid. */
    rand_stencil(int m,int n,bool x_prd,bool y_prd,bool diag_,double outside)
        : gm(m), gn(n), gmn(m*n), gx_prd(x_prd), gy_prd(y_prd), diag(diag_),
        bad(0), A(9*gmn) {
        for(int ij=0;ij<gmn;ij++) for(int k=0;k<9;k++) {
            int q=nbr(ij%gm,ij/gm,k);
            const bool on=diag||(k&1)||k==4;
            A[9*ij+k]=k==4?12+rnd():(!on||q==ij?0:(q<0?outside:rnd()));
        }
    }
    /** Finds the grid index of a neighbor, or -1 if there isn't one. */
    int nbr(int i,int j,int k) {
        i+=k%3-1;j+=k/3-1;
        if(gx_prd) i=(i+gm)%gm;
        if(gy_prd) j=(j+gn)%gn;
        return i<0||i>=gm||j<0||j>=gn?-1:i+gm*j;
    }
    double a(int i,int ij,int k) {
        if(ij<0||ij>=gmn||ij%gm!=i) {bad++;return 0;}
        return A[9*ij+k];
    }
    double a_dl(int i,int ij) {return a(i,ij,0);}
    double a_dc(int i,int ij) {return a(i,ij,1);}
    double a_dr(int i,int ij) {return a(i,ij,2);}
    double a_cl(int i,int ij) {return a(i,ij,3);}
    double a_cc(int i,int ij) {return a(i,ij,4);}
    double a_cr(int i,int ij) {return a(i,ij,5);}
    double a_ul(int i,int ij) {return a(i,ij,6);}
    double a_uc(int i,int ij) {return a(i,ij,7);}
    double a_ur(int i,int ij) {return a(i,ij,8);}
};

/** Problem class that contains all of the members and functions. */
struct full_prob : public rand_stencil {
    const int m,n,mn;
    const bool x_prd,y_prd;
    const char gs_mode;
    const double acc;
    dvec zv,bv;
    double *z,*b;
    full_prob(int m_,int n_,bool x_prd_,bool y_prd_,char gs_mode_)
        : rand_stencil(m_,n_,x_prd_,y_prd_,true,0.), m(m_), n(n_), mn(m*n),
        x_prd(x_prd_), y_prd(y_prd_), gs_mode(gs_mode_), acc(1e-20), zv(mn),
        bv(mn), z(&zv[0]), b(&bv[0]) {}
    static const char* name() {return "full class";}
    double inv_cc(int i,int ij,double v) {return v/a(i,ij,4);}
    double mul_a(int i,int ij) {
        double s=0;
        for(int k=0;k<9;k++) if(k!=4) {
            int q=nbr(i,ij/m,k);
            if(q>=0) s+=A[9*ij+k]*z[q];
        }
        return s;
    }
};

// Problem classes that use the base classes. Entries that refer to points outside
// the grid are set to a large value, since they should be ignored.
struct nine_prob : public rand_stencil, public tgmg_nine_point<nine_prob> {
    nine_prob(int m_,int n_,bool x_prd_,bool y_prd_,char gs_mode_)
        : rand_stencil(m_,n_,x_prd_,y_prd_,true,1e5),
        tgmg_nine_point<nine_prob>(m_,n_,x_prd_,y_prd_) {gs_mode=gs_mode_;}
    static const char* name() {return "tgmg_nine_point";}
};
struct five_prob : public tgmg_five_point<five_prob> {
    rand_stencil r;
    int &bad;
    five_prob(int m_,int n_,bool x_prd_,bool y_prd_,char gs_mode_)
        : tgmg_five_point<five_prob>(m_,n_,x_prd_,y_prd_),
        r(m_,n_,x_prd_,y_prd_,false,1e5), bad(r.bad) {gs_mode=gs_mode_;}
    static const char* name() {return "tgmg_five_point";}
    double a_dc(int i,int ij) {return r.a_dc(i,ij);}
    double a_cl(int i,int ij) {return r.a_cl(i,ij);}
    double a_cc(int i,int ij) {return r.a_cc(i,ij);}
    double a_cr(int i,int ij) {return r.a_cr(i,ij);}
    double a_uc(int i,int ij) {return r.a_uc(i,ij);}
};
struct matrix_prob : public tgmg_matrix<> {
    int bad;
    matrix_prob(int m_,int n_,bool x_prd_,bool y_prd_,char gs_mode_)
        : tgmg_matrix<>(m_,n_,x_prd_,y_prd_), bad(0) {
        rand_stencil r(m,n,x_prd,y_prd,true,1e5);
        for(int ij=0;ij<mn;ij++) for(int k=0;k<9;k++)
            a(ij%m,ij/m,k%3-1,k/3-1)=r.A[9*ij+k];
        gs_mode=gs_mode_;
    }
    static const char* name() {return "tgmg_matrix";}
};

#include "tgmg.cc"

/** Counters for the number of tests, and the number of failures. */
int tests=0,fails=0;

/** Registers the result of a test, printing a message if it fails. */
template<class P>
void check(const char *op,double err,P &p,int l) {
    tests++;
    if(err<tol) return;
    if(++fails<=20) printf("FAIL: %s on level %d of %d x %d, periodic (%d,%d), gs_mode %d, using %s, error %g\n",
                           op,l,p.m,p.n,p.x_prd,p.y_prd,p.gs_mode,P::name(),err);
}

/** Finds the maximum difference between a vector and an array. */
double diff(const dvec &u,const double *v) {
    double e=0;
    for(size_t k=0;k<u.size();k++) {
        double d=fabs(u[k]-v[k]);
        if(!(d<=e)) e=d;
    }
    return e;
}

/** Assembles the dense matrix from the stencil entries on a level. */
template<class C>
dmat dense(C &c,int m,int n,bool x_prd,bool y_prd) {
    dmat D(m*n,dvec(m*n,0.));
    for(int ij=0;ij<m*n;ij++) {
        int i=ij%m,j=ij/m;
        double e[9]={c.a_dl(i,ij),c.a_dc(i,ij),c.a_dr(i,ij),c.a_cl(i,ij),c.a_cc(i,ij),
                     c.a_cr(i,ij),c.a_ul(i,ij),c.a_uc(i,ij),c.a_ur(i,ij)};
        for(int k=0;k<9;k++) {
            int ci=i+k%3-1,cj=j+k/3-1;
            if(x_prd) ci=(ci+m)%m;
            if(y_prd) cj=(cj+n)%n;
            if(ci>=0&&ci<m&&cj>=0&&cj<n) D[ij][ci+m*cj]+=e[k];
        }
    }
    return D;
}

/** The positions of the grid points in one direction. */
struct axis {
    /** The spacing between points, apart from in the end cell. */
    double h;
    /** The position of the end of the grid. In a periodic direction this is the
     * image of the first point, and otherwise it is the last point. */
    double len;
    const bool prd;
    dvec x;
    axis(int m,bool prd_) : h(1.), len(prd_?m:m-1), prd(prd_), x(m) {
        for(int i=0;i<m;i++) x[i]=i;
    }
    /** Coarsens the points, and assembles the interpolation matrix from their
     * positions. */
    dmat coarsen() {
        dvec X;
        int i,k,m=x.size();

        // Keep every other point, and the end point if it isn't periodic. If
        // this makes the end cell too narrow, then remove the point before it.
        for(i=0;i<m;i+=2) X.push_back(x[i]);
        if(!prd&&(m&1)==0) X.push_back(x[m-1]);
        int last=X.size()-(prd?1:2);
        if(last>0&&len-X[last]<tgmg_merge_threshold*2.*h) X.erase(X.begin()+last);

        // Linearly interpolate between the coarse points on either side
        const int sm=X.size();
        dmat T(m,dvec(sm,0.));
        for(i=0;i<m;i++) {
            for(k=0;k<sm-1&&X[k+1]<=x[i];k++) {}
            if(X[k]==x[i]) {T[i][k]=1.;continue;}
            const double r=k==sm-1?len:X[k+1],w=(x[i]-X[k])/(r-X[k]);
            T[i][k]+=1-w;T[i][(k+1)%sm]+=w;
        }
        x=X;h*=2.;
        return T;
    }
};

/** Applies one Gauss-Seidel sweep with a dense matrix.
 * \param[in] D the matrix.
 * \param[in] b the source term.
 * \param[in,out] y the solution.
 * \param[in] rows the order in which to visit the rows of the grid.
 * \param[in] m the number of grid points in a row.
 * \param[in] rev whether to reverse the entire ordering. */
void dense_gs(dmat &D,dvec &b,dvec &y,std::vector<int> &rows,int m,bool rev) {
    int mn=y.size();
    for(int q=0;q<mn;q++) {
        int k=rev?mn-1-q:q,ij=rows[k/m]*m+k%m;
        double s=b[ij];
        for(int l=0;l<mn;l++) if(l!=ij) s-=D[ij][l]*y[l];
        y[ij]=s/D[ij][ij];
    }
}

/** Finds a serial ordering of the rows that is equivalent to a Gauss-Seidel sweep.
 * In strip mode, the last row of each strip waits for the first row of the next.
 * \param[in] g the level to consider.
 * \param[in] gs_mode the type of sweep. */
template<class L>
std::vector<int> row_order(L &g,char gs_mode) {
    const int n=g.n;
    std::vector<int> ord;
    int j;
    if(gs_mode<2) {
        for(j=1;j<n;j+=2) ord.push_back(j);
        for(j=0;j<n;j+=2) ord.push_back(j);
        return ord;
    }
    int nt=g.nthr_smooth<g.num_l?g.nthr_smooth:g.num_l;
    if(nt<1) nt=1;
    for(int last=0;last<2;last++) for(int t=0;t<nt;t++) for(j=t*n/nt;j<(t+1)*n/nt;j++)
        if((nt>1&&j==(t+1)*n/nt-1)==(last==1)) ord.push_back(j);
    return ord;
}

/** Tests the smoothing and residual operations on a level.
 * \param[in] g the level to consider.
 * \param[in] D the dense matrix on this level.
 * \param[in] p the top level problem.
 * \param[in] l the level number to use in messages. */
template<class L,class P>
void test_smoothers(L &g,dmat &D,P &p,int l) {
    const int m=g.m,n=g.n,mn=m*n;
    dvec z0(g.z,g.z+mn),b(g.b,g.b+mn);
    int i,j;

    // Test the residual calculation
    double s=0;
    for(i=0;i<mn;i++) {
        double r=b[i];
        for(j=0;j<mn;j++) r-=D[i][j]*z0[j];
        s+=r*r;
    }
    check("mds",fabs(g.mds()-s)/(1+s),p,l);

    // Find an equivalent serial ordering of the rows
    std::vector<int> ord=row_order(g,p.gs_mode),even_odd;
    for(j=0;j<n;j+=2) even_odd.push_back(j);
    for(j=1;j<n;j+=2) even_odd.push_back(j);

    // Test each type of sweep. When starting from zero, the initial contents
    // of the solution array should have no effect.
    dvec y(z0);
    dense_gs(D,b,y,ord,m,false);g.gauss_seidel();
    check("gauss_seidel",diff(y,g.z),p,l);
    for(i=0;i<mn;i++) y[i]=g.z[i]=z0[i];
    dense_gs(D,b,y,ord,m,true);g.gauss_seidel_reverse();
    check("gauss_seidel_reverse",diff(y,g.z),p,l);
    for(i=0;i<mn;i++) {y[i]=0;g.z[i]=1000+i;}
    dense_gs(D,b,y,ord,m,false);g.gauss_seidel_from_zero();
    check("gauss_seidel_from_zero",diff(y,g.z),p,l);
    for(i=0;i<mn;i++) y[i]=g.z[i]=z0[i];
    dense_gs(D,b,y,even_odd,m,false);g.sor(1.);
    check("sor",diff(y,g.z),p,l);
    for(i=0;i<mn;i++) g.z[i]=z0[i];
}

/** Tests the restriction to a level.
 * \param[in] g the finer level.
 * \param[in] h the coarser level.
 * \param[in] (D,T) the dense matrix on the finer level, and the dense
 *                  interpolation matrix. */
template<class L,class P>
void test_restrict(L &g,tgmg_level<double,double> &h,dmat &D,dmat &T,P &p,int l) {
    dvec r(h.mn,0.);
    for(int i=0;i<g.mn;i++) {
        double s=g.b[i];
        for(int j=0;j<g.mn;j++) s-=D[i][j]*g.z[j];
        for(int k=0;k<h.mn;k++) r[k]+=T[i][k]*s;
    }
    g.apply_r();
    check("apply_r",diff(r,h.b),p,l);
}

/** Tests the passes that combine smoothing with restriction and interpolation, for
 * different numbers of Gauss-Seidel sweeps.
 * \param[in] g the finer level.
 * \param[in] h the coarser level.
 * \param[in] (D,T) the dense matrix on the finer level, and the dense
 *                  interpolation matrix. */
template<class L,class P>
void test_passes(L &g,tgmg_level<double,double> &h,dmat &D,dmat &T,P &p,int l) {
    const int m=g.m,mn=g.mn;
    dvec z0(g.z,g.z+mn),b(g.b,g.b+mn);
    std::vector<int> ord=row_order(g,p.gs_mode);
    int i,j,k,cyc;

    // Always test the usual case of one sweep, and sometimes test zero or two
    for(cyc=0;cyc<3;cyc++) if(cyc==1||(m+g.n)%6==cyc) for(int o=0;o<2;o++) {

        // Smoothing and then restriction. When starting from zero, the initial
        // contents of the solution array should have no effect. The array on the
        // child level is filled with other values, since it is overwritten.
        dvec y(z0),r(h.mn,0.);
        if(o==1) for(i=0;i<mn;i++) {y[i]=0;g.z[i]=1000+i;}
        for(k=0;k<h.mn;k++) h.b[k]=1000+k;
        for(k=0;k<cyc;k++) dense_gs(D,b,y,ord,m,false);
        for(i=0;i<mn;i++) {
            double s=b[i];
            for(j=0;j<mn;j++) s-=D[i][j]*y[j];
            for(k=0;k<h.mn;k++) r[k]+=T[i][k]*s;
        }
        if(o==1) g.template down_pass<true>(cyc);else g.template down_pass<false>(cyc);
        check(o==1?"down_pass from zero":"down_pass",diff(y,g.z),p,l);
        check(o==1?"down_pass from zero, residual":"down_pass, residual",diff(r,h.b),p,l);

        // Interpolation and then smoothing
        for(k=0;k<h.mn;k++) h.z[k]=rnd();
        for(i=0;i<mn;i++) {
            y[i]=g.z[i]=z0[i];
            for(k=0;k<h.mn;k++) y[i]+=T[i][k]*h.z[k];
        }
        for(k=0;k<cyc;k++) dense_gs(D,b,y,ord,m,o==1);
        g.up_pass(&h,cyc,o==1);
        check(o==1?"up_pass in reverse":"up_pass",diff(y,g.z),p,l);
        for(i=0;i<mn;i++) g.z[i]=z0[i];
    }
}

/** Tests the relative residual on the top level against a calculation with the
 * dense matrix, including when the source term is zero.
 * \param[in] mg the multigrid solver.
 * \param[in] D the dense matrix.
 * \param[in] p the problem class, used in messages. */
template<class T,class P>
void test_relative_residual(T &mg,dmat &D,P &p) {
    const int mn=mg.mn;
    const dvec z0(mg.z,mg.z+mn),b0(mg.b,mg.b+mn);
    double rs=0,bs=0;
    int i,j;
    for(i=0;i<mn;i++) {
        double r=b0[i];
        for(j=0;j<mn;j++) r-=D[i][j]*z0[j];
        rs+=r*r;bs+=b0[i]*b0[i];
    }
    const double e=sqrt(rs/bs);
    check("relative_residual",fabs(mg.relative_residual()-e)/(1+e),p,-1);

    // With a zero source term, the result is infinite, unless the solution is
    // also zero
    for(i=0;i<mn;i++) mg.b[i]=0;
    const double inf=std::numeric_limits<double>::infinity();
    bool nonzero=false;
    for(i=0;i<mn;i++) {
        double s=0;
        for(j=0;j<mn;j++) s+=D[i][j]*z0[j];
        if(s!=0) nonzero=true;
    }
    check("relative_residual with b zero",!nonzero||mg.relative_residual()==inf?0:1,p,-1);
    for(i=0;i<mn;i++) mg.z[i]=0;
    check("relative_residual with b and z zero",mg.relative_residual()==0?0:1,p,-1);
    for(i=0;i<mn;i++) {mg.z[i]=z0[i];mg.b[i]=b0[i];}
}

/** Sets the number of threads to use for all of the operations on all of the
 * levels, up to the maximum on each. Small grids would not otherwise test the
 * threading, since the library would choose one thread for them. */
template<class P,class V,class M>
void set_threads(tgmg<P,V,M> &mg,int nt) {
    mg.nthr_smooth=mg.nthr_r=mg.nthr_simp=std::min(nt,mg.nthr_max);
    for(int l=0;l<mg.ml;l++) {
        tgmg_level<V,M> &g=*mg.mg[l];
        g.nthr_smooth=g.nthr_r=g.nthr_t=g.nthr_simp=std::min(nt,g.nthr_max);
    }
}

/** Carries out sweeps, and then restricts the residuals to the child level. */
template<class T>
void simple_down(T &g,int cyc) {
    for(int k=0;k<cyc;k++) g.gauss_seidel();
    g.apply_r();
}

/** Interpolates from the child level, and then carries out sweeps. */
template<class T,class H>
void simple_up(T &g,H &h,int cyc,bool symmetric) {
    h.apply_t();
    for(int k=0;k<cyc;k++) if(symmetric) g.gauss_seidel_reverse();else g.gauss_seidel();
}

/** Carries out part of a V-cycle or a W-cycle from a given level, using the simplest
 * operations.
 * \param[in] visits the number of times to repeat the cycle on each level, apart from the
 *                   coarsest one. */
template<class P>
void simple_cycle(tgmg<P,double,double> &mg,int l,int visits,int cyc,int hbot,bool symmetric) {
    tgmg_level<double,double> &g=*mg.mg[l];
    g.clear_z();
    if(l==mg.ml-1) {
        for(int k=0;k<hbot;k++) g.gauss_seidel();
        for(int k=0;k<hbot;k++) if(symmetric) g.gauss_seidel_reverse();else g.gauss_seidel();
    } else for(int v=0;v<visits;v++) {
        simple_down(g,cyc);
        simple_cycle(mg,l+1,visits,cyc,hbot,symmetric);
        simple_up(g,*mg.mg[l+1],cyc,symmetric);
    }
}

/** Tests the V-cycles and W-cycles, by comparing them to the same steps using the
 * simplest operations. This uses one thread, since the W-cycles on small grids would be
 * slow with more, and test_threads checks that the number does not matter. */
template<class P>
void test_cycles(tgmg<P,double,double> &mg,P &p) {
    if(mg.ml==0) return;
    set_threads(mg,1);
    int ij;
    dvec z0(p.mn);
    for(ij=0;ij<p.mn;ij++) {z0[ij]=rnd();mg.b[ij]=rnd();}
    for(int type=0;type<8;type++) {
        const bool w=type&1,symmetric=type&2;
        const int cyc=type&4?2:1;
        for(ij=0;ij<p.mn;ij++) mg.z[ij]=z0[ij];
        simple_down(mg,cyc);
        simple_cycle(mg,0,w?2:1,cyc,2,symmetric);
        simple_up(mg,*mg.mg[0],cyc,symmetric);
        const dvec ref(mg.z,mg.z+p.mn);
        for(ij=0;ij<p.mn;ij++) mg.z[ij]=z0[ij];
        mg.use_w_cycle(w);
        mg.v_cycle(cyc,cyc,2,symmetric);
        const dvec u(mg.z,mg.z+p.mn);
        check(w?"W-cycle":"V-cycle",diff(u,&ref[0]),p,-1);
    }
    mg.use_w_cycle(false);
}

/** Tests that the results are exactly the same for any number of threads. */
template<class P>
void test_threads(int m,int n,bool x_prd,bool y_prd) {
    P p(m,n,x_prd,y_prd,0);
    dvec z0(p.mn),ref;
    int ij,k;
    for(ij=0;ij<p.mn;ij++) {z0[ij]=rnd();p.b[ij]=rnd();}
    tgmg<P,double,double> mg(p,p.b,p.z);
    mg.verbose=0;

    // Each thread works on at least eight rows. Test one more thread than can be
    // used, so that it is left without any rows.
    const int nm=std::min(mg.nthr_max,n/8+1);
    for(int type=0;type<5;type++) for(int nt=1;nt<=nm;nt++) {

        // The W-cycles are slower, so only use some numbers of threads
        if(type==4&&nt>2&&nt<nm) continue;
        set_threads(mg,nt);
        mg.use_w_cycle(type==4);
        mg.calculate_rat();
        for(ij=0;ij<p.mn;ij++) p.z[ij]=z0[ij];
        for(k=0;k<2;k++) {
            if(type==3) mg.fmg_pre();
            else mg.v_cycle(type==2?2:1,type==2?2:1,2,type==1);
        }
        dvec u(p.z,p.z+p.mn);
        u.push_back(mg.mds());
        u.push_back(mg.relative_residual());
        if(nt==1) ref=u;
        else check("exact agreement between numbers of threads",u==ref?0:1,p,-1);
    }
}

/** Tests all of the operations on all of the levels for a given problem. */
template<class P>
void test_class(int m,int n,bool x_prd,bool y_prd,char gs_mode) {
    P p(m,n,x_prd,y_prd,gs_mode);
    for(int ij=0;ij<p.mn;ij++) {p.z[ij]=rnd();p.b[ij]=rnd();}
    tgmg<P,double,double> mg(p,p.b,p.z);
    mg.verbose=0;

    set_threads(mg,mg.nthr_max);
    mg.calculate_rat();

    dmat D=dense(p,m,n,x_prd,y_prd);
    test_smoothers(mg,D,p,-1);
    test_relative_residual(mg,D,p);
    axis ax(m,x_prd),ay(n,y_prd);
    for(int l=0;l<mg.ml;l++) {
        tgmg_level<double,double> &h=*mg.mg[l];
        const int mf=l==0?m:mg.mg[l-1]->m,nf=l==0?n:mg.mg[l-1]->n,mnf=mf*nf;
        int i,j,k;

        // Assemble the interpolation matrix, and conjugate the finer matrix
        dmat Tx=ax.coarsen(),Ty=ay.coarsen(),T(mnf,dvec(h.mn)),
             DT(mnf,dvec(h.mn,0.)),C(h.mn,dvec(h.mn,0.));
        const bool same=int(ax.x.size())==h.m&&int(ay.x.size())==h.n;
        check("coarse grid size",same?0:1,p,l);
        if(!same) return;
        for(i=0;i<mnf;i++) for(k=0;k<h.mn;k++) T[i][k]=Tx[i%mf][k%h.m]*Ty[i/mf][k/h.m];
        for(i=0;i<mnf;i++) for(j=0;j<mnf;j++) if(D[i][j]!=0)
            for(k=0;k<h.mn;k++) DT[i][k]+=D[i][j]*T[j][k];
        for(i=0;i<mnf;i++) for(j=0;j<h.mn;j++) if(T[i][j]!=0)
            for(k=0;k<h.mn;k++) C[j][k]+=T[i][j]*DT[i][k];
        dmat E=dense(h,h.m,h.n,x_prd,y_prd);
        double err=0;
        for(j=0;j<h.mn;j++) {double e=diff(C[j],&E[j][0]);if(!(e<=err)) err=e;}
        check("rat",err,p,l);

        // Test restriction and interpolation
        if(l==0) {
            test_restrict(mg,h,D,T,p,l);
            test_passes(mg,h,D,T,p,l);
        } else {
            test_restrict(*mg.mg[l-1],h,D,T,p,l);
            test_passes(*mg.mg[l-1],h,D,T,p,l);
        }
        dvec y(h.y,h.y+mnf);
        for(k=0;k<h.mn;k++) h.z[k]=rnd();
        for(i=0;i<mnf;i++) for(k=0;k<h.mn;k++) y[i]+=T[i][k]*h.z[k];
        h.apply_t();
        check("apply_t",diff(y,h.y),p,l);

        test_smoothers(h,E,p,l);
        D=E;
    }
    test_cycles(mg,p);
    check("stencil requests",p.bad,p,-1);
}

/** Tests applying a V-cycle as a preconditioner. It should match a V-cycle that starts
 * from an array that has been set to zero, and all of the pointers should be the same
 * afterward.
 * \param[in] mg the multigrid solver.
 * \param[in] q the problem class that it uses.
 * \param[in] p the problem class to describe in any error messages.
 * \param[in] in the source term.
 * \param[in] cyc the number of sweeps.
 * \param[in] symmetric whether to use a symmetric V-cycle.
 * \param[out] out the result. */
template<class T,class Q,class P>
void test_precondition(T &mg,Q &q,P &p,const dvec &in,int cyc,bool symmetric,dvec &out) {
    int k;
    double *const z=mg.z,*const b=mg.b;
    for(k=0;k<mg.mn;k++) {b[k]=in[k];z[k]=0;}
    mg.v_cycle(cyc,cyc,2,symmetric);
    const dvec ref(z,z+mg.mn);

    // Start from random values, which should have no effect
    dvec c(in);
    for(k=0;k<mg.mn;k++) {out[k]=rnd();z[k]=5;b[k]=7;}
    mg.precondition(&c[0],&out[0],cyc,cyc,2,symmetric);
    check("precondition",diff(out,&ref[0]),p,-1);
    bool same=mg.z==z&&mg.b==b&&q.z==z&&(mg.ml_total==0||mg.mg[0]->y==z)&&c==in;
    for(k=0;k<mg.mn;k++) if(z[k]!=5||b[k]!=7) same=false;
    check("precondition, restoring the pointers",same?0:1,p,-1);

    // Convert from a different data type, which copies the values
    std::vector<long double> cl(in.begin(),in.end()),ol(mg.mn);
    mg.precondition(&cl[0],&ol[0],cyc,cyc,2,symmetric);
    const dvec o2(ol.begin(),ol.end());
    check("precondition, with conversion",diff(o2,&ref[0]),p,-1);
    check("precondition, with conversion, restoring the pointer",q.z==z?0:1,p,-1);
}

/** Tests using a V-cycle as a preconditioner, for a problem class and for copies of its
 * matrix in double and single precision. */
template<class P>
void test_copies(int m,int n,bool x_prd,bool y_prd,char gs_mode) {
    typedef tgmg_copy<P,double,double> copy_double;
    typedef tgmg_copy<P,float,double> copy_float;
    P p(m,n,x_prd,y_prd,gs_mode);
    copy_double pd(p);
    copy_float pf(p);
    tgmg<P,double,double> mg(p,p.b,p.z);
    tgmg<copy_double> mgd(pd,pd.b,pd.z);
    tgmg<copy_float> mgf(pf,pf.b,pf.z);
    mg.verbose=mgd.verbose=mgf.verbose=0;
    set_threads(mg,mg.nthr_max);
    set_threads(mgd,mgd.nthr_max);
    set_threads(mgf,mgf.nthr_max);
    mg.calculate_rat();
    mgd.calculate_rat();
    mgf.calculate_rat();
    dvec in(p.mn),u(p.mn),v(p.mn),w(p.mn);
    for(int cyc=1;cyc<=2;cyc++) for(int sym=0;sym<2;sym++) {
        for(int k=0;k<p.mn;k++) in[k]=rnd();
        test_precondition(mg,p,p,in,cyc,sym==1,u);
        test_precondition(mgd,pd,p,in,cyc,sym==1,v);
        test_precondition(mgf,pf,p,in,cyc,sym==1,w);
        check("copy of the matrix",diff(u,&v[0]),p,-1);

        // The difference due to single precision should be small, but not zero
        const double e=diff(u,&w[0]);
        check("copy of the matrix in single precision",e<1e-5&&e>0?0:1,p,-1);
    }
}

/** Tests all of the types of problem class. */
void test_problem(int m,int n,bool x_prd,bool y_prd,char gs_mode) {
    test_class<full_prob>(m,n,x_prd,y_prd,gs_mode);
    test_class<nine_prob>(m,n,x_prd,y_prd,gs_mode);
    test_class<five_prob>(m,n,x_prd,y_prd,gs_mode);
    test_class<matrix_prob>(m,n,x_prd,y_prd,gs_mode);

    // This does not depend on the details of the problem class, so use each one in
    // turn
    switch((m+n)%4) {
        case 0: test_copies<full_prob>(m,n,x_prd,y_prd,gs_mode);break;
        case 1: test_copies<nine_prob>(m,n,x_prd,y_prd,gs_mode);break;
        case 2: test_copies<five_prob>(m,n,x_prd,y_prd,gs_mode);break;
        case 3: test_copies<matrix_prob>(m,n,x_prd,y_prd,gs_mode);
    }
}

/** Tests that the base classes choose the accuracy threshold correctly. It should
 * be recalculated if the matrix changes, but not if it has been set by the user. */
void test_accuracy() {
    matrix_prob p(9,7,false,false,0);
    tgmg<matrix_prob> mg(p,p.b,p.z);
    mg.verbose=0;
    for(int k=0;k<3;k++) {
        const double large=k==0?50.:1e4;
        p.a(3,4,0,0)=-large;
        if(k==2) p.acc=0.25;
        mg.calculate_rat();
        const double acc=k==2?0.25:tgmg_accuracy(large,1e4);
        check("accuracy threshold",fabs(p.acc/acc-1),p,-1);
    }
}

/** A vector with two components. The library should only need the operators that
 * are given here, which are not marked as const. */
struct min_vec {
    double x,y;
    min_vec() {}
    min_vec(double x_) : x(x_), y(x_) {}
    min_vec(double x_,double y_) : x(x_), y(y_) {}
    min_vec operator+(min_vec v) {return min_vec(x+v.x,y+v.y);}
    min_vec operator-(min_vec v) {return min_vec(x-v.x,y-v.y);}
    void operator+=(min_vec v) {x+=v.x;y+=v.y;}
};
inline min_vec operator*(double e,min_vec v) {return min_vec(e*v.x,e*v.y);}
inline double mod_sq(min_vec v) {return v.x*v.x+v.y*v.y;}

/** A diagonal matrix to go with the vector, also with as few operators as
 * possible. */
struct min_mat {
    double x,y;
    min_mat() {}
    min_mat(double x_) : x(x_), y(x_) {}
    min_mat(double x_,double y_) : x(x_), y(y_) {}
    min_mat operator+(min_mat v) {return min_mat(x+v.x,y+v.y);}
    min_vec operator*(min_vec v) {return min_vec(x*v.x,y*v.y);}
    void operator+=(min_mat v) {x+=v.x;y+=v.y;}
};
inline min_mat operator*(double e,min_mat v) {return min_mat(e*v.x,e*v.y);}
inline min_mat operator/(double e,min_mat v) {return min_mat(e/v.x,e/v.y);}

typedef tgmg_matrix<min_vec,min_mat> min_matrix;

/** A complete problem class that uses these data types. */
struct min_prob {
    min_matrix &p;
    const int m,n,mn;
    const bool x_prd,y_prd;
    const char gs_mode;
    const double acc;
    min_vec *z,*b;
    min_prob(min_matrix &p_) : p(p_), m(p.m), n(p.n), mn(p.mn), x_prd(p.x_prd),
        y_prd(p.y_prd), gs_mode(p.gs_mode), acc(1e-20), z(p.z), b(p.b) {}
    min_mat a_dl(int i,int ij) {return p.a_dl(i,ij);}
    min_mat a_dc(int i,int ij) {return p.a_dc(i,ij);}
    min_mat a_dr(int i,int ij) {return p.a_dr(i,ij);}
    min_mat a_cl(int i,int ij) {return p.a_cl(i,ij);}
    min_mat a_cc(int i,int ij) {return p.a_cc(i,ij);}
    min_mat a_cr(int i,int ij) {return p.a_cr(i,ij);}
    min_mat a_ul(int i,int ij) {return p.a_ul(i,ij);}
    min_mat a_uc(int i,int ij) {return p.a_uc(i,ij);}
    min_mat a_ur(int i,int ij) {return p.a_ur(i,ij);}
    min_vec inv_cc(int i,int ij,min_vec v) {return p.inv_cc(i,ij,v);}
    min_vec mul_a(int i,int ij) {return p.mul_a(i,ij);}
};

/** Solves a problem using each type of cycle. */
template<class P,class V,class M>
void all_cycles(tgmg<P,V,M> &mg) {
    mg.verbose=0;
    set_threads(mg,mg.nthr_max);
    mg.calculate_rat();
    mg.clear_z();
    mg.v_cycle();
    mg.v_cycle(1,1,20,true);
    mg.fmg_pre();
    mg.use_w_cycle();
    mg.v_cycle();
}

/** Finds the sum of squares of the source term on a grid. */
double source_sq(matrix_prob &p) {
    double s=0;
    for(int ij=0;ij<p.mn;ij++) s+=p.b[ij]*p.b[ij];
    return s;
}

/** Tests using custom data types, by solving two different problems at the same
 * time, and comparing with solving each one separately. */
void test_custom_types(int m,int n,bool x_prd,bool y_prd,char gs_mode) {
    matrix_prob p1(m,n,x_prd,y_prd,gs_mode),p2(m,n,x_prd,y_prd,gs_mode);
    min_matrix p(m,n,x_prd,y_prd);
    int k,ij;
    p.gs_mode=gs_mode;
    for(ij=0;ij<p.mn;ij++) {
        const int i=ij%m,j=ij/m;
        for(k=0;k<9;k++) p.a(i,j,k%3-1,k/3-1)=min_mat(p1.a(i,j,k%3-1,k/3-1),
                                                      p2.a(i,j,k%3-1,k/3-1));
        p.b[ij]=min_vec(p1.b[ij]=rnd(),p2.b[ij]=rnd());
    }
    tgmg<matrix_prob> mg1(p1,p1.b,p1.z),mg2(p2,p2.b,p2.z);
    all_cycles(mg1);
    all_cycles(mg2);

    // Test both a class that uses one of the base classes and one that does not
    min_prob pp(p);
    for(k=0;k<2;k++) {
        if(k==0) {tgmg<min_matrix> mg(p,p.b,p.z);all_cycles(mg);}
        else {tgmg<min_prob,min_vec,min_mat> mg(pp,p.b,p.z);all_cycles(mg);}
        // The sums of squares of the two problems should add together
        const double s1=source_sq(p1),s2=source_sq(p2),
                     r1=mg1.relative_residual(),r2=mg2.relative_residual(),
                     r=sqrt((r1*r1*s1+r2*r2*s2)/(s1+s2));
        double rr;
        if(k==0) {tgmg<min_matrix> mg(p,p.b,p.z);rr=mg.relative_residual();}
        else {tgmg<min_prob,min_vec,min_mat> mg(pp,p.b,p.z);rr=mg.relative_residual();}
        check("relative_residual with custom data types",fabs(rr-r)/(1+r),p1,-1);

        double e=0;
        for(ij=0;ij<p.mn;ij++) {
            const double d=fabs(p.z[ij].x-p1.z[ij])+fabs(p.z[ij].y-p2.z[ij]);
            if(!(d<=e)) e=d;
        }
        check("custom data types",e,p1,-1);
    }
}

int main() {

    // Limit the number of threads. The grids are small, so using more makes the
    // tests much slower without checking anything different.
#ifdef _OPENMP
    if(omp_get_max_threads()>8) omp_set_num_threads(8);
#endif
    test_accuracy();
    for(int q=0;q<8;q++) for(int m=5;m<20;m+=7)
        test_custom_types(m,29-m,q&1,q&2,q&4?2:0);

    // Test all small grids, and then long thin grids, which become one grid
    // point wide on the coarser levels
    for(int q=0;q<8;q++) {
        const bool x_prd=q&1,y_prd=q&2;
        const char gs_mode=q&4?2:0;
        int m,n;
        for(m=1;m<=12;m++) for(n=1;n<=12;n++) test_problem(m,n,x_prd,y_prd,gs_mode);
        for(m=1;m<=5;m++) for(n=13;n<=34;n++) {
            test_problem(m,n,x_prd,y_prd,gs_mode);
            test_problem(n,m,x_prd,y_prd,gs_mode);
        }

        // Test some larger grids with more levels, where uneven cells at the end
        // of the grid are coarsened several times
        for(m=13;m<=40;m++) test_problem(m,53-m,x_prd,y_prd,gs_mode);

        // Test every number of rows, for all of the ways that they can be divided
        // between the threads. This does not depend on the problem class, so use
        // each one in turn.
        if(gs_mode==0) for(n=1;n<=80;n++) switch((n+q)%3) {
            case 0: test_threads<full_prob>(9,n,x_prd,y_prd);break;
            case 1: test_threads<nine_prob>(12,n,x_prd,y_prd);break;
            case 2: test_threads<matrix_prob>(15,n,x_prd,y_prd);
        }
    }
    printf("%d tests, %d failures\n",tests,fails);
    return fails==0?0:1;
}

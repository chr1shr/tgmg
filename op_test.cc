// Regression test for the multigrid operators. For every small grid size and
// choice of periodicity, a problem with random stencil entries is created, and
// each operation on every level of the hierarchy is compared with the same
// calculation done using dense matrices. Run it using "make check".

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

/** Problem class with a random diagonally dominant stencil at each point. */
struct rand_prob {
    const int m,n,mn;
    const bool x_prd,y_prd;
    const char gs_mode;
    const double acc;
    /** The number of times a stencil entry was requested at an invalid grid
     * point. */
    int bad;
    dvec z,b,A;
    rand_prob(int m_,int n_,bool x_prd_,bool y_prd_,char gs_mode_) : m(m_),
        n(n_), mn(m*n), x_prd(x_prd_), y_prd(y_prd_), gs_mode(gs_mode_),
        acc(1e-20), bad(0), z(mn), b(mn), A(9*mn) {
        for(int ij=0;ij<mn;ij++) {
            z[ij]=rnd();b[ij]=rnd();
            for(int k=0;k<9;k++) {
                int q=nbr(ij%m,ij/m,k);
                A[9*ij+k]=k==4?12+rnd():(q<0||q==ij?0:rnd());
            }
        }
    }
    /** Finds the grid index of a neighbor, or -1 if there isn't one. */
    int nbr(int i,int j,int k) {
        i+=k%3-1;j+=k/3-1;
        if(x_prd) i=(i+m)%m;
        if(y_prd) j=(j+n)%n;
        return i<0||i>=m||j<0||j>=n?-1:i+m*j;
    }
    double a(int i,int ij,int k) {
        if(ij<0||ij>=mn||ij%m!=i) {bad++;return 0;}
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

#include "tgmg.cc"

/** Counters for the number of tests, and the number of failures. */
int tests=0,fails=0;

/** Registers the result of a test, printing a message if it fails. */
void check(const char *op,double err,rand_prob &p,int l) {
    tests++;
    if(err<tol) return;
    if(++fails<=20) printf("FAIL: %s on level %d of %d x %d, periodic (%d,%d), gs_mode %d, error %g\n",
                           op,l,p.m,p.n,p.x_prd,p.y_prd,p.gs_mode,err);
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

/** Tests the smoothing and residual operations on a level.
 * \param[in] g the level to consider.
 * \param[in] D the dense matrix on this level.
 * \param[in] p the top level problem.
 * \param[in] l the level number to use in messages. */
template<class L>
void test_smoothers(L &g,dmat &D,rand_prob &p,int l) {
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

    // Find an equivalent serial ordering of the rows. In strip mode, the last
    // row of each strip waits for the first row of the next.
    std::vector<int> odd_even,even_odd,strip;
    for(j=1;j<n;j+=2) odd_even.push_back(j);
    for(j=0;j<n;j+=2) {odd_even.push_back(j);even_odd.push_back(j);}
    for(j=1;j<n;j+=2) even_odd.push_back(j);
    int nt=g.nthr_smooth<g.num_l?g.nthr_smooth:g.num_l;
    if(nt<1) nt=1;
    for(int last=0;last<2;last++) for(int t=0;t<nt;t++) for(j=t*n/nt;j<(t+1)*n/nt;j++)
        if((nt>1&&j==(t+1)*n/nt-1)==(last==1)) strip.push_back(j);
    std::vector<int> &ord=p.gs_mode<2?odd_even:strip;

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
template<class L>
void test_restrict(L &g,tgmg_level<double,double> &h,dmat &D,dmat &T,rand_prob &p,int l) {
    dvec r(h.mn,0.);
    for(int i=0;i<g.mn;i++) {
        double s=g.b[i];
        for(int j=0;j<g.mn;j++) s-=D[i][j]*g.z[j];
        for(int k=0;k<h.mn;k++) r[k]+=T[i][k]*s;
    }
    g.apply_r();
    check("apply_r",diff(r,h.b),p,l);
}

/** Tests all of the operations on all of the levels for a given problem. */
void test_problem(int m,int n,bool x_prd,bool y_prd,char gs_mode) {
    rand_prob p(m,n,x_prd,y_prd,gs_mode);
    tgmg<rand_prob,double,double> mg(p,&p.b[0],&p.z[0]);
    mg.verbose=0;

    // Use as many threads as possible, since small grids would not otherwise
    // test the threading
    mg.nthr_smooth=mg.nthr_r=mg.nthr_simp=mg.nthr_max;
    for(int l=0;l<mg.ml;l++) {
        tgmg_level<double,double> &g=*mg.mg[l];
        g.nthr_smooth=g.nthr_r=g.nthr_t=g.nthr_simp=g.nthr_max;
    }
    mg.calculate_rat();

    dmat D=dense(p,m,n,x_prd,y_prd);
    test_smoothers(mg,D,p,-1);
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
        if(l==0) test_restrict(mg,h,D,T,p,l);
        else test_restrict(*mg.mg[l-1],h,D,T,p,l);
        dvec y(h.y,h.y+mnf);
        for(k=0;k<h.mn;k++) h.z[k]=rnd();
        for(i=0;i<mnf;i++) for(k=0;k<h.mn;k++) y[i]+=T[i][k]*h.z[k];
        h.apply_t();
        check("apply_t",diff(y,h.y),p,l);

        test_smoothers(h,E,p,l);
        D=E;
    }
    check("stencil requests",p.bad,p,-1);
}

int main() {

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
    }
    printf("%d tests, %d failures\n",tests,fails);
    return fails==0?0:1;
}

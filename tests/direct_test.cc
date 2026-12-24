// Regression test for the direct solver on the coarsest grid. A range of linear
// systems are created on small grids, including ones that are singular, and the
// solutions from the direct solver are checked. This requires LAPACK. Run it
// using "make check".

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "tgmg.hh"

typedef std::complex<double> cpx;

/** Returns a random number between -1 and 1. */
inline double rnd() {return 2.*rand()/RAND_MAX-1.;}

/** A vector with two components, for testing problems with several unknowns at
 * each grid point. */
struct vec {
    double x,y;
    vec() {}
    explicit vec(double a) : x(a), y(a) {}
    vec(double x_,double y_) : x(x_), y(y_) {}
    vec& operator=(double a) {x=y=a;return *this;}
    vec& operator+=(vec v) {x+=v.x;y+=v.y;return *this;}
};
inline vec operator+(vec u,vec v) {return vec(u.x+v.x,u.y+v.y);}
inline vec operator-(vec u,vec v) {return vec(u.x-v.x,u.y-v.y);}
inline vec operator*(double a,vec v) {return vec(a*v.x,a*v.y);}
inline double mod_sq(vec v) {return v.x*v.x+v.y*v.y;}

/** A two by two matrix. */
struct mat {
    double a,b,c,d;
    mat() {}
    explicit mat(double e) : a(e), b(0), c(0), d(e) {}
    mat(double a_,double b_,double c_,double d_) : a(a_), b(b_), c(c_), d(d_) {}
    mat& operator+=(mat m) {a+=m.a;b+=m.b;c+=m.c;d+=m.d;return *this;}
};
inline mat operator+(mat m,mat k) {return mat(m.a+k.a,m.b+k.b,m.c+k.c,m.d+k.d);}
inline mat operator*(double e,mat m) {return mat(e*m.a,e*m.b,e*m.c,e*m.d);}
inline vec operator*(mat m,vec v) {return vec(m.a*v.x+m.b*v.y,m.c*v.x+m.d*v.y);}
inline mat operator/(double e,mat m) {
    const double f=e/(m.a*m.d-m.b*m.c);
    return mat(f*m.d,-f*m.b,-f*m.c,f*m.a);
}

// Descriptions of the data types for the direct solver
template<> struct tgmg_lapack_type<vec> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const vec &v,int i,int j) {return i==0?v.x:v.y;}
    static inline void set(vec &v,int i,double e) {(i==0?v.x:v.y)=e;}
};
template<> struct tgmg_lapack_type<mat> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const mat &m,int i,int j) {
        return i==0?(j==0?m.a:m.b):(j==0?m.c:m.d);
    }
};

/** Problem class with a general stencil at each point. */
template<class V,class M>
struct gen_prob {
    const int m,n,mn;
    const bool x_prd,y_prd;
    const char gs_mode;
    const double acc;
    std::vector<V> z,b;
    std::vector<M> A;
    gen_prob(int m_,int n_,bool x_prd_,bool y_prd_) : m(m_), n(n_), mn(m*n),
        x_prd(x_prd_), y_prd(y_prd_), gs_mode(0), acc(1e-20), z(mn,V(0.)),
        b(mn,V(0.)), A(9*mn,M(0.)) {}
    /** Finds the grid index of a neighbor, or -1 if there isn't one. */
    int nbr(int ij,int k) {
        int i=ij%m+k%3-1,j=ij/m+k/3-1;
        if(x_prd) i=(i+m)%m;
        if(y_prd) j=(j+n)%n;
        return i<0||i>=m||j<0||j>=n?-1:i+m*j;
    }
    M a_dl(int i,int ij) {return A[9*ij];}
    M a_dc(int i,int ij) {return A[9*ij+1];}
    M a_dr(int i,int ij) {return A[9*ij+2];}
    M a_cl(int i,int ij) {return A[9*ij+3];}
    M a_cc(int i,int ij) {return A[9*ij+4];}
    M a_cr(int i,int ij) {return A[9*ij+5];}
    M a_ul(int i,int ij) {return A[9*ij+6];}
    M a_uc(int i,int ij) {return A[9*ij+7];}
    M a_ur(int i,int ij) {return A[9*ij+8];}
    V inv_cc(int i,int ij,V v) {return (1./A[9*ij+4])*v;}
    V mul_a(int i,int ij) {
        V s(0.);
        for(int k=0;k<9;k++) if(k!=4) {
            int q=nbr(ij,k);
            if(q>=0) s+=A[9*ij+k]*z[q];
        }
        return s;
    }
};

/** A problem class that stores the source term for several linear systems with
 * the same matrix. */
struct multi {
    double v[3];
    multi() {}
    explicit multi(double a) {v[0]=v[1]=v[2]=a;}
    multi& operator=(double a) {v[0]=v[1]=v[2]=a;return *this;}
    multi& operator+=(const multi &u) {for(int i=0;i<3;i++) v[i]+=u.v[i];return *this;}
};
inline multi operator+(multi u,const multi &v) {return u+=v;}
inline multi operator-(multi u,const multi &v) {for(int i=0;i<3;i++) u.v[i]-=v.v[i];return u;}
inline multi operator*(double a,multi u) {for(int i=0;i<3;i++) u.v[i]*=a;return u;}
inline double mod_sq(const multi &u) {return u.v[0]*u.v[0]+u.v[1]*u.v[1]+u.v[2]*u.v[2];}
template<> struct tgmg_lapack_type<multi> {
    typedef double scalar;
    static const int size=3;
    static inline double get(const multi &u,int i,int j) {return u.v[i];}
    static inline void set(multi &u,int i,double e) {u.v[i]=e;}
};

#include "tgmg.cc"

// Functions to create random values of each type
inline void random_value(float &a) {a=rnd();}
inline void random_value(double &a) {a=rnd();}
inline void random_value(cpx &a) {a=cpx(rnd(),rnd());}
inline void random_value(vec &a) {a=vec(rnd(),rnd());}
inline void random_value(mat &a) {a=mat(rnd(),rnd(),rnd(),rnd());}
inline void random_value(multi &a) {for(int i=0;i<3;i++) a.v[i]=rnd();}

/** Counters for the number of tests, and the number of failures. */
int tests=0,fails=0;

/** Registers the result of a test, printing a message if it fails.
 * \param[in] pr the type of problem.
 * \param[in] op the property being tested.
 * \param[in] err the error.
 * \param[in] tol the tolerance on the error.
 * \param[in] g the grid that was solved on. */
template<class G>
void check(const char *pr,const char *op,double err,double tol,G &g) {
    tests++;
    if(err<=tol) return;
    if(++fails<=20) printf("FAIL: %s, %s, on %d x %d, periodic (%d,%d), error %g\n",
                           pr,op,g.m,g.n,g.x_prd,g.y_prd,err);
}

/** Fills in a problem with random stencil entries, which are diagonally
 * dominant so that the linear system is not singular. */
template<class V,class M>
void fill_random(gen_prob<V,M> &p) {
    for(int ij=0;ij<p.mn;ij++) for(int k=0;k<9;k++) {
        random_value(p.A[9*ij+k]);
        if(k==4) p.A[9*ij+k]+=M(24.);
    }
}

/** Fills in a problem with the Laplacian of a graph where each pair of
 * neighboring points is connected with a random positive weight. This gives zero
 * when it is applied to a constant.
 * \param[in] type changes the matrix so that it isn't symmetric. The options are
 *                 (0) no change, (1) scale the rows by random factors, (2) scale
 *                 the columns by random factors. */
template<class V,class M>
void fill_laplacian(gen_prob<V,M> &p,int type) {
    int ij,k,q;
    for(ij=0;ij<p.mn;ij++) for(k=0;k<4;k++) {
        if((q=p.nbr(ij,k))<0) continue;
        const M w=M(1.5+rnd());
        p.A[9*ij+4]+=w;p.A[9*q+4]+=w;
        p.A[9*ij+k]+=-1.*w;p.A[9*q+8-k]+=-1.*w;
    }
    if(type==0) return;
    std::vector<M> d(p.mn);
    for(ij=0;ij<p.mn;ij++) {random_value(d[ij]);d[ij]=M(2.)+d[ij];}
    for(ij=0;ij<p.mn;ij++) for(k=0;k<9;k++) if((q=p.nbr(ij,k))>=0)
        p.A[9*ij+k]=p.A[9*ij+k]*d[type==1?ij:q];
}

/** Fills in a periodic problem with the usual five-point stencil for the
 * Laplacian. The rounding error in the diagonal is the same at every point, so
 * that it builds up as the grid is coarsened. */
template<class V,class M>
void fill_five_point(gen_prob<V,M> &p,double dx,double dy) {
    const double hxx=1./(dx*dx),hyy=1./(dy*dy);
    for(int ij=0;ij<p.mn;ij++) {
        M *A=&p.A[9*ij];
        A[3]=A[5]=M(hxx);A[1]=A[7]=M(hyy);A[4]=M(-2.*(hxx+hyy));
    }
}

/** Fills in a problem with the forces in a network of springs that connect
 * neighboring points. This gives zero for any translation, and for a rotation
 * if the grid is not periodic. */
void fill_springs(gen_prob<vec,mat> &p) {
    for(int ij=0;ij<p.mn;ij++) for(int k=0;k<4;k++) {
        const int q=p.nbr(ij,k);
        if(q<0) continue;
        const double x=k%3-1,y=k/3-1,w=(1.5+rnd())/(x*x+y*y);
        const mat e(w*x*x,w*x*y,w*x*y,w*y*y);
        p.A[9*ij+4]+=e;p.A[9*q+4]+=e;
        p.A[9*ij+k]+=-1.*e;p.A[9*q+8-k]+=-1.*e;
    }
}

/** Finds the size of a vector on a grid. */
template<class V>
double size(const V *v,int mn) {
    double s=0;
    for(int ij=0;ij<mn;ij++) s+=mod_sq(v[ij]);
    return std::sqrt(s);
}

/** Calculates the residual at a grid point from the matrix entries. */
template<class V,class M,class G>
V residual(G &g,int ij) {
    V s=g.b[ij];
    for(int k=0;k<9;k++) {
        int i=ij%g.m+k%3-1,j=ij/g.m+k/3-1;
        if(g.x_prd) i=(i+g.m)%g.m;
        if(g.y_prd) j=(j+g.n)%g.n;
        if(i<0||i>=g.m||j<0||j>=g.n) continue;
        const M e=g.a_entry(k,ij%g.m,ij);
        s=s-e*g.z[i+g.m*j];
    }
    return s;
}

/** Tests the direct solver on a grid.
 * \param[in] pr the type of problem.
 * \param[in] ds the direct solver.
 * \param[in] g the grid.
 * \param[in] nnull the expected number of null vectors.
 * \param[in] tol the tolerance on the errors. */
template<class V,class M,class G>
void test_grid(const char *pr,tgmg_direct<V,M> &ds,G &g,int nnull,double tol) {
    const int mn=g.mn;
    int ij;
    check(pr,"null space",std::fabs(double(ds.nnull-nnull)),0,g);

    // Create a source term that has a solution by multiplying a random vector
    // by the matrix. The solver should find a solution that isn't any larger
    // than needed.
    for(ij=0;ij<mn;ij++) {random_value(g.z[ij]);g.b[ij]=V(0.);}
    std::vector<V> r(mn,V(0.));
    for(ij=0;ij<mn;ij++) r[ij]=-1.*residual<V,M>(g,ij);
    std::copy(r.begin(),r.end(),g.b);
    const double zs=size(g.z,mn),bs=size(g.b,mn);
    for(ij=0;ij<mn;ij++) g.z[ij]=V(1e10);
    ds.solve(g);
    check(pr,"solution",std::sqrt(g.mds()),tol*(1+bs),g);
    check(pr,"solution size",size(g.z,mn),20*zs,g);
    if(nnull==0) return;

    // Create a source term that doesn't have a solution, and find the part of
    // it that isn't solved for. The solution should not be large.
    for(ij=0;ij<mn;ij++) random_value(g.b[ij]);
    const double b2=size(g.b,mn);
    ds.solve(g);
    for(ij=0;ij<mn;ij++) r[ij]=residual<V,M>(g,ij);
    check(pr,"inconsistent solution size",size(g.z,mn),20*mn*b2,g);
    check(pr,"inconsistent residual",size(&r[0],mn),10*b2,g);

    // Remove this part from the source term. The solution should not change,
    // and it should now be exact.
    std::vector<V> z2(g.z,g.z+mn);
    for(ij=0;ij<mn;ij++) g.b[ij]=g.b[ij]-r[ij];
    ds.solve(g);
    check(pr,"projected residual",std::sqrt(g.mds()),tol*(1+b2),g);
    for(ij=0;ij<mn;ij++) z2[ij]=z2[ij]-g.z[ij];
    check(pr,"projected solution",size(&z2[0],mn),mn*tol*(1+b2),g);
}

/** Tests the direct solver as part of a multigrid hierarchy, for several choices
 * of the largest grid to solve exactly.
 * \param[in] pr the type of problem.
 * \param[in] p the problem class.
 * \param[in] nnull the expected number of null vectors, or -1 to calculate the
 *                  number for a network of springs from the grid size.
 * \param[in] tol the tolerance on the errors.
 * \param[in] sweeps whether the problem is suitable for Gauss--Seidel sweeps. */
template<class V,class M>
void test_problem(const char *pr,gen_prob<V,M> &p,int nnull,double tol,bool sweeps=true) {
    for(int t=0;t<4;t++) {
        tgmg<gen_prob<V,M>,V,M> mg(p,&p.b[0],&p.z[0]);
        mg.verbose=0;

        // Use the top grid, the first coarser grid, the coarsest grid, and one
        // that is not specified by its exact size
        const int max_points=t==0?p.mn:(t==1&&mg.ml>0?mg.mg[0]->mn:(t==2?1:40));
        mg.use_direct_solver(max_points);
        mg.calculate_rat();

        // Check that the solver is on the first grid that is small enough
        const int l=mg.ml,cm=l==0?p.m:mg.mg[l-1]->m,cn=l==0?p.n:mg.mg[l-1]->n,
                  fn=l==0?0:(l==1?p.mn:mg.mg[l-2]->mn);
        check(pr,"grid is small enough",cm*cn<=max_points||l==mg.ml_total?0:1,0,mg);
        check(pr,"grid is the first",l==0||fn>max_points?0:1,0,mg);

        // Find the number of null vectors for a network of springs. If the
        // points are in a line, then they can all move sideways.
        int nn=nnull;
        if(nn==-1) {
            const bool lx=cn==1&&!p.y_prd,ly=cm==1&&!p.x_prd;
            nn=lx&&ly?2:(lx?cm+1:(ly?cn+1:(p.x_prd||p.y_prd?2:3)));
        }
        if(l==0) test_grid(pr,*mg.direct,mg,nn,tol);
        else test_grid(pr,*mg.direct,*mg.mg[l-1],nn,tol);
        if(!sweeps) continue;

        // Check that the linear system on the coarsest grid is solved during a
        // V-cycle and a full multigrid iteration. Use a source term that has a
        // solution.
        for(int c=0;c<2;c++) {
            int ij;
            std::vector<V> r(p.mn,V(0.));
            for(ij=0;ij<p.mn;ij++) {random_value(p.z[ij]);p.b[ij]=V(0.);}
            for(ij=0;ij<p.mn;ij++) r[ij]=-1.*residual<V,M>(mg,ij);
            p.b=r;
            for(ij=0;ij<p.mn;ij++) p.z[ij]=V(0.);
            const double bs=size(&p.b[0],p.mn);
            if(c==1) mg.fmg_pre();
            if(c==0||l==0) mg.v_cycle();
            check(pr,c==0?"V-cycle":"full multigrid",
                  std::sqrt(l==0?mg.mds():mg.mg[l-1]->mds()),tol*(1+bs),mg);
        }
    }
}

/** Tests that the direct solver finds the correct number of null vectors on
 * several coarse grids. */
template<class V,class M>
void test_coarsest(const char *pr,gen_prob<V,M> &p,int nnull) {
    for(int max_points=30;max_points<1000;max_points*=3) {
        tgmg<gen_prob<V,M>,V,M> mg(p,&p.b[0],&p.z[0]);
        mg.verbose=0;
        mg.use_direct_solver(max_points);
        mg.calculate_rat();
        check(pr,"null space",std::fabs(double(mg.direct->nnull-nnull)),0,mg);
    }
}

/** Runs all of the tests for a grid size and a choice of periodicity. */
void test_size(int m,int n,bool x_prd,bool y_prd) {
    const double tol=1e-9,ftol=1e-3;
    {
        gen_prob<double,double> p(m,n,x_prd,y_prd);
        fill_random(p);test_problem("random",p,0,tol);
    }
    {
        gen_prob<float,float> p(m,n,x_prd,y_prd);
        fill_random(p);test_problem("random, float",p,0,ftol);
    }
    {
        gen_prob<cpx,cpx> p(m,n,x_prd,y_prd);
        fill_random(p);test_problem("random, complex",p,0,tol);
    }
    {
        gen_prob<vec,mat> p(m,n,x_prd,y_prd);
        fill_random(p);test_problem("random, block",p,0,tol);
    }
    {
        gen_prob<multi,double> p(m,n,x_prd,y_prd);
        fill_random(p);test_problem("random, multiple sources",p,0,tol);
    }
    for(int type=0;type<3;type++) {
        const char *pr[3]={"Laplacian","row-scaled Laplacian","column-scaled Laplacian"};
        const bool sweeps=m*n>1&&type==0;
        {
            gen_prob<double,double> p(m,n,x_prd,y_prd);
            fill_laplacian(p,type);test_problem(pr[type],p,1,tol,sweeps);
        }
        {
            gen_prob<float,float> p(m,n,x_prd,y_prd);
            fill_laplacian(p,type);test_problem(pr[type],p,1,ftol,sweeps);
        }
        {
            gen_prob<cpx,cpx> p(m,n,x_prd,y_prd);
            fill_laplacian(p,type);test_problem(pr[type],p,1,tol,sweeps);
        }
        {
            gen_prob<multi,double> p(m,n,x_prd,y_prd);
            fill_laplacian(p,type);test_problem(pr[type],p,1,tol,sweeps);
        }
    }
    {
        gen_prob<vec,mat> p(m,n,x_prd,y_prd);
        fill_springs(p);test_problem("springs",p,-1,tol,false);
    }
}

/** Tests that the null space is still found when the coarsest grid is much
 * smaller than the original one. */
void test_large(int m,int n) {
    for(int i=0;i<4;i++) {
        const double dx=(1+0.137*i)/m,dy=(1.618-0.0731*i)/n;
        {
            gen_prob<double,double> p(m,n,true,true);
            fill_five_point(p,dx,dy);test_coarsest("five-point stencil",p,1);
        }
        {
            gen_prob<float,float> p(m,n,true,true);
            fill_five_point(p,dx,dy);test_coarsest("five-point stencil, float",p,1);
        }
    }
    for(int q=0;q<4;q++) {
        {
            gen_prob<double,double> p(m,n,q&1,q&2);
            fill_laplacian(p,0);test_coarsest("large Laplacian",p,1);
        }
        {
            gen_prob<float,float> p(m,n,q&1,q&2);
            fill_laplacian(p,0);test_coarsest("large Laplacian, float",p,1);

            // Fix the value at the first point, so that there is no null space
            p.A[4]*=2;test_coarsest("large nonsingular, float",p,0);
        }
        {
            gen_prob<vec,mat> p(m,n,q&1,q&2);
            fill_springs(p);test_coarsest("large springs",p,q==0?3:2);
        }
    }
}

int main() {
    for(int q=0;q<4;q++) {
        const bool x_prd=q&1,y_prd=q&2;
        int m,n;
        for(m=1;m<=8;m++) for(n=1;n<=8;n++) test_size(m,n,x_prd,y_prd);
        for(m=1;m<=3;m++) for(n=9;n<=33;n+=4) {
            test_size(m,n,x_prd,y_prd);
            test_size(n,m,x_prd,y_prd);
        }
        test_size(17,17,x_prd,y_prd);
        test_size(20,13,x_prd,y_prd);
        test_size(16,23,x_prd,y_prd);
    }
    test_large(256,200);
    test_large(333,257);
    printf("%d tests, %d failures\n",tests,fails);
    return fails==0?0:1;
}

// Test of the functions in tgmg_debug.cc that check a problem class. They are applied
// to linear systems that are correct, and to ones where a single matrix entry is wrong,
// for each kind of data type. The functions print a message for each error that they
// find. Run it using "make check".

#include <cstdio>
#include <cstdlib>

#include "tgmg.cc"
#include "tgmg_debug.cc"

/** Returns a random number between -1 and 1. */
inline double rnd() {return 2.*rand()/RAND_MAX-1.;}

/** A vector with two components. */
struct vec {
    double x,y;
    vec() {}
    vec(double x_) : x(x_), y(x_) {}
    vec(double x_,double y_) : x(x_), y(y_) {}
    vec operator+(vec v) {return vec(x+v.x,y+v.y);}
    vec operator-(vec v) {return vec(x-v.x,y-v.y);}
    void operator+=(vec v) {x+=v.x;y+=v.y;}
};
inline vec operator*(double e,vec v) {return vec(e*v.x,e*v.y);}
inline double mod_sq(vec v) {return v.x*v.x+v.y*v.y;}

/** A two by two matrix. It only has the operators that the library needs, and so it
 * has no subtraction or mod_sq function. */
struct mat {
    double a,b,c,d;
    mat() {}
    mat(double e) : a(e), b(0), c(0), d(e) {}
    mat(double a_,double b_,double c_,double d_) : a(a_), b(b_), c(c_), d(d_) {}
    mat operator+(mat p) {return mat(a+p.a,b+p.b,c+p.c,d+p.d);}
    vec operator*(vec v) {return vec(a*v.x+b*v.y,c*v.x+d*v.y);}
    void operator+=(mat p) {a+=p.a;b+=p.b;c+=p.c;d+=p.d;}
};
inline mat operator*(double e,mat p) {return mat(e*p.a,e*p.b,e*p.c,e*p.d);}
inline mat operator/(double e,mat p) {
    const double f=e/(p.a*p.d-p.b*p.c);
    return mat(f*p.d,-f*p.b,-f*p.c,f*p.a);
}

// Descriptions of the data types
template<> struct tgmg_lapack_type<vec> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const vec &v,int i,int j) {return i==0?v.x:v.y;}
    static inline void set(vec &v,int i,double e) {(i==0?v.x:v.y)=e;}
};
template<> struct tgmg_lapack_type<mat> {
    typedef double scalar;
    static const int size=2;
    static inline double get(const mat &p,int i,int j) {
        return i==0?(j==0?p.a:p.b):(j==0?p.c:p.d);
    }
};

/** A number that is not described by tgmg_lapack_type. */
struct num {
    double v;
    num() {}
    num(double v_) : v(v_) {}
    num operator+(num a) {return num(v+a.v);}
    num operator-(num a) {return num(v-a.v);}
    num operator*(num a) {return num(v*a.v);}
    void operator+=(num a) {v+=a.v;}
};
inline num operator*(double e,num a) {return num(e*a.v);}
inline num operator/(double e,num a) {return num(e/a.v);}
inline double mod_sq(num a) {return a.v*a.v;}

// Functions to create a random matrix entry, to find its transpose, and to swap two
// numbers within a row so that the sum of the row stays the same
inline void random(float &a) {a=rnd();}
inline void random(double &a) {a=rnd();}
inline void random(num &a) {a=num(rnd());}
template<class R> void random(std::complex<R> &a) {const R r=rnd();a=std::complex<R>(r,rnd());}
inline void random(mat &a) {const double p=rnd(),q=rnd(),r=rnd();a=mat(p,q,r,rnd());}
template<class M> M transpose(M a) {return a;}
inline mat transpose(mat p) {return mat(p.a,p.c,p.b,p.d);}
template<class M> M alter(M a) {return a+M(0.5);}
inline mat alter(mat p) {return mat(p.b,p.a,p.c,p.d);}

/** \brief A problem class that uses the entries of a tgmg_matrix, but can have an error
 * in one of the functions.
 * \tparam V the data type of the source and solution.
 * \tparam M the data type of the matrix entries. */
template<class V,class M>
struct wrong_prob : public tgmg_nine_point<wrong_prob<V,M>,V,M> {
    typedef tgmg_nine_point<wrong_prob<V,M>,V,M> base;
    tgmg_matrix<V,M> &p;
    /** The type of error (0: none, 1: mul_a, 2: mul_a_rows, 3: inv_cc). */
    int type;
    wrong_prob(tgmg_matrix<V,M> &p_) : base(p_.m,p_.n,p_.x_prd,p_.y_prd,false), p(p_),
        type(0) {
        this->z=p.z;this->b=p.b;
    }
    M a_dl(int i,int ij) {return p.a_dl(i,ij);}
    M a_dc(int i,int ij) {return p.a_dc(i,ij);}
    M a_dr(int i,int ij) {return p.a_dr(i,ij);}
    M a_cl(int i,int ij) {return p.a_cl(i,ij);}
    M a_cc(int i,int ij) {return p.a_cc(i,ij);}
    M a_cr(int i,int ij) {return p.a_cr(i,ij);}
    M a_ul(int i,int ij) {return p.a_ul(i,ij);}
    M a_uc(int i,int ij) {return p.a_uc(i,ij);}
    M a_ur(int i,int ij) {return p.a_ur(i,ij);}
    /** The grid point where there is an error, which is away from the edge. */
    bool here(int ij) {return ij==2+2*this->m;}
    V inv_cc(int i,int ij,V v) {
        M a=a_cc(i,ij);
        return (1./(type==3&&here(ij)?alter(a):a))*v;
    }
    /** Returns the change in the product if the entry above is altered. */
    V change(int i,int ij) {
        V f=this->z[ij+this->m];
        return alter(a_uc(i,ij))*f-a_uc(i,ij)*f;
    }
    V mul_a(int i,int ij) {
        V s=p.mul_a(i,ij);
        if(type==1&&here(ij)) s+=change(i,ij);
        return s;
    }
    V mul_a_rows(int i,int ij) {
        V s=p.mul_a_rows(i,ij);
        if(type==2&&here(ij)) s+=change(i,ij);
        return s;
    }
};

int tests=0,fails=0;

/** Checks that the result of a test is as expected. */
void check(bool res,bool expected,const char *name,const char *what) {
    tests++;
    if(res!=expected) {
        fails++;
        printf("FAILED: %s, %s\n",name,what);
    }
}

/** Tests the functions for a pair of data types.
 * \param[in] name the name of the data types, for the messages.
 * \param[in] prd the periodicity.
 * \param[in] sym whether to test for symmetry. */
template<class V,class M>
void test(const char *name,bool prd,bool sym) {
    const int m=6,n=5;
    tgmg_matrix<V,M> p(m,n,prd,prd);
    printf("\n%s, %speriodic\n",name,prd?"":"not ");

    // Set up a random symmetric matrix, without calling setup
    int i,j,k;
    for(j=0;j<n;j++) for(i=0;i<m;i++) {
        M a,b;
        random(a);b=transpose(a);
        p.a(i,j,0,0)=M(12.)+a+b;
        for(k=0;k<4;k++) {
            const int di=k==0?1:k-2,dj=k==0?0:1;
            int i2=i+di,j2=j+dj;
            if(prd) {i2=(i2+m)%m;j2%=n;}
            else if(i2<0||i2>=m||j2>=n) continue;
            random(a);
            p.a(i,j,di,dj)=a;
            p.a(i2,j2,-di,-dj)=transpose(a);
        }
    }
    wrong_prob<V,M> q(p);
    p.prepare(1);
    tgmg<wrong_prob<V,M>,V,M> mg(q,q.b,q.z);
    mg.verbose=0;

    // Check the correct problem, and then introduce each error
    check(mg.check_consistent(),true,name,"consistent");
    for(k=1;k<=3;k++) {
        q.type=k;
        check(mg.check_consistent(),false,name,"error in a function");
    }
    q.type=0;
    if(!sym) return;
    check(mg.check_symmetric(),true,name,"symmetric");
    const M a=p.a(2,2,0,1),b=p.a(2,2,0,0);
    p.a(2,2,0,1)=alter(a);
    check(mg.check_symmetric(),false,name,"unsymmetric");
    p.a(2,2,0,1)=a;
    if(tgmg_lapack_type<M>::size>1) {
        p.a(2,2,0,0)=alter(b);
        check(mg.check_symmetric(),false,name,"unsymmetric central entry");
    }
}

int main() {
    puts("The messages below are for errors that are introduced deliberately");
    for(int prd=0;prd<2;prd++) {
        test<double,double>("double",prd,true);
        test<double,float>("double and float",prd,true);
        test<std::complex<double>,std::complex<double> >("complex",prd,true);
        test<vec,mat>("vector and matrix",prd,true);
        test<vec,double>("vector and double",prd,true);
        test<num,num>("custom type with no description",prd,false);
    }
    printf("\n%d tests, %d failures\n",tests,fails);
    return fails==0?0:1;
}

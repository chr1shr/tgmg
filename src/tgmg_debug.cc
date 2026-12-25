#include "tgmg.hh"

// Functions to print a scalar with a given number of significant figures
inline void tgmg_print_scalar(double a,int prec) {printf("%.*g",prec,a);}
template<class R>
inline void tgmg_print_scalar(std::complex<R> a,int prec) {
    printf("(%.*g,%.*g)",prec,double(a.real()),prec,double(a.imag()));
}

/** Prints a value of any data type. If the type has several components, then they are
 * printed in square brackets, with a semicolon between the rows of a matrix.
 * \param[in] a the value to print.
 * \param[in] cols the number of columns, which is one for a vector.
 * \param[in] prec the number of significant figures. */
template<class T>
void tgmg_print(const T &a,int cols,int prec) {
    const int rows=tgmg_lapack_type<T>::size;
    if(rows==0) {fputs("(unknown data type)",stdout);return;}
    if(rows>1) putchar('[');
    for(int r=0;r<rows;r++) for(int c=0;c<cols;c++) {
        if(r>0||c>0) putchar(c==0&&cols>1?';':',');
        tgmg_print_scalar(tgmg_lapack_type<T>::get(a,r,c),prec);
    }
    if(rows>1) putchar(']');
}

/** Creates a vector where one component is one, and the others are zero.
 * \param[in] k the component to set. If the data type is not described by
 *              tgmg_lapack_type, then this is ignored, and the vector is created by
 *              converting the number one.
 * \return The vector. */
template<class V>
V tgmg_unit(int k) {
    typedef tgmg_lapack_type<V> T;
    const int size=T::size;
    if(size==0) return V(1.);
    V v(0.);
    T::set(v,k,typename T::scalar(1.));
    return v;
}

/** Prints the calculated matrix entries. This function is mainly used for
 * diagnostic purposes and debugging. */
template<class V,class M>
void tgmg_level<V,M>::print_rat() {
    int i,j,k;
    M* sp=s;
    for(j=0;j<n;j++) {
        for(i=0;i<m;i++,sp+=10) {
            printf("%d %d [",i,j);
            for(k=0;k<9;k++) {
                if(k>0) putchar(',');
                tgmg_print(sp[k],tgmg_lapack_type<M>::size,6);
            }
            fputs("] {",stdout);
            tgmg_print(sp[9],tgmg_lapack_type<M>::size,6);
            puts("}");
        }
    }
}

/** Checks that the matrix in the problem class is symmetric. If the matrix entries are
 * themselves small matrices, then each one must be the transpose of its partner, and
 * the central ones must be symmetric. These cases require the data type to be
 * described by tgmg_lapack_type.
 * \return Whether the matrix is symmetric. */
template<class S,class V,class M>
bool tgmg<S,V,M>::check_symmetric() {
    const int ms=tgmg_lapack_type<M>::size;
    if(ms==0) tgmg_fatal_error("Checking for symmetry needs the matrix data type to be described using tgmg_lapack_type",TGMGPP_ERROR);
    bool sym=true,ll,rr;
    int ri=0,li=0;

    // Prepare the problem class, which sets the threshold q.acc if needed
    tgmg_prepare(&q,1);
    for(int j=0,ij=0;j<n;j++) for(int i=0;i<m;i++,ij++) {

        // Check for which neighbors are available in the left and right
        // directions
        if(i>0) {li=-1;ll=true;}
        else if(x_prd) {li=m-1;ll=true;}
        else ll=false;
        if(i<m-1) {ri=1;rr=true;}
        else if(x_prd) {ri=1-m;rr=true;}
        else rr=false;

        // Check that the central matrix entry is symmetric
        if(ms>1) {
            const M a=q.a_cc(i,ij);
            sym&=sym_check(ij,ij,a,a,"cc","cc");
        }

        // Check the four matrix entries to the up and to the right, so that
        // every pair of entries is considered exactly once
        if(rr) sym&=sym_check(ij,ij+ri,q.a_cr(i,ij),q.a_cl(i+ri,ij+ri),"cr","cl");
        if(j<n-1||y_prd) {
            int uij=ij+(j<n-1?m:m-mn);
            if(ll) sym&=sym_check(ij,uij+li,q.a_ul(i,ij),q.a_dr(i+li,uij+li),"ul","dr");
            sym&=sym_check(ij,uij,q.a_uc(i,ij),q.a_dc(i,uij),"uc","dc");
            if(rr) sym&=sym_check(ij,uij+ri,q.a_ur(i,ij),q.a_dl(i+ri,uij+ri),"ur","dl");
        }
    }
    printf("The matrix is %ssymmetric\n",sym?"":"not ");
    return sym;
}

/** Checks to see if two matrix entries are consistent with being symmetric.
 * \param[in] ij the first grid point index.
 * \param[in] ij2 the second grid point index.
 * \param[in] a the value of the first matrix entry.
 * \param[in] a2 the value of the second matrix entry.
 * \param[in] p the two character code for the first matrix entry.
 * \param[in] p2 the two character code for the second matrix entry.
 * \return Whether the matrix entries are consistent with symmetry or not. */
template<class S,class V,class M>
bool tgmg<S,V,M>::sym_check(int ij,int ij2,M a,M a2,const char* p,const char* p2) {
    typedef tgmg_lapack_type<M> T;
    const int ms=T::size;
    for(int r=0;r<ms;r++) for(int c=0;c<ms;c++)
        if(!(mod_sq(T::get(a,r,c)-T::get(a2,c,r))<=q.acc)) {
            printf("a_%s(%d,%d)=",p,ij%m,ij/m);
            tgmg_print(a,ms,10);
            printf(" a_%s(%d,%d)=",p2,ij2%m,ij2/m);
            tgmg_print(a2,ms,10);
            puts("");
            return false;
        }
    return true;
}

/** Checks that the mul_a routine in the problem class is consistent with the
 * specification of individual matrix terms, along with the mul_a_rows routine if
 * there is one. It also checks that the inv_cc routine is the inverse of the central
 * matrix term. If the vector data type is described by tgmg_lapack_type, then each
 * component is checked separately. Otherwise, only the result of multiplying by a
 * vector that is converted from the number one is checked. This routine has to clear
 * the solution array.
 * \return Whether the routines are consistent. */
template<class S,class V,class M>
bool tgmg<S,V,M>::check_consistent() {
    const int vs=tgmg_lapack_type<V>::size;
    bool cons=true,ll,rr;
    int ri=0,li=0;

    // Prepare the problem class, which sets the threshold q.acc if needed
    tgmg_prepare(&q,1);
    clear_z();
    for(int j=0,ij=0;j<n;j++) for(int i=0;i<m;i++,ij++) {

        // Check for which neighbors are available in the left and right
        if(i>0) {li=-1;ll=true;}
        else if(x_prd) {li=m-1;ll=true;}
        else ll=false;
        if(i<m-1) {ri=1;rr=true;}
        else if(x_prd) {ri=1-m;rr=true;}
        else rr=false;

        // Test lower matrix entries
        if(j>0||y_prd) {
            int dij=ij-(j>0?m:m-mn);
            if(ll) cons&=cons_check(i,ij,dij+li,q.a_dl(i,ij),"dl");
            cons&=cons_check(i,ij,dij,q.a_dc(i,ij),"dc");
            if(rr) cons&=cons_check(i,ij,dij+ri,q.a_dr(i,ij),"dr");
        }

        // Test middle matrix entries
        if(ll) cons&=cons_check(i,ij,ij+li,q.a_cl(i,ij),"cl");
        if(rr) cons&=cons_check(i,ij,ij+ri,q.a_cr(i,ij),"cr");

        // Test upper matrix entries
        if(j<n-1||y_prd) {
            int uij=ij+(j<n-1?m:m-mn);
            if(ll) cons&=cons_check(i,ij,uij+li,q.a_ul(i,ij),"ul");
            cons&=cons_check(i,ij,uij,q.a_uc(i,ij),"uc");
            if(rr) cons&=cons_check(i,ij,uij+ri,q.a_ur(i,ij),"ur");
        }

        // Test the inverse of the central matrix entry
        for(int k=0;k<(vs>1?vs:1);k++) {
            V e=tgmg_unit<V>(k),dv=q.a_cc(i,ij)*q.inv_cc(i,ij,e)-e;
            if(!(mod_sq(dv)<=1e-10)) {
                printf("inv_cc at (%d,%d) is not the inverse of a_cc\n",i,j);
                cons=false;
                break;
            }
        }
    }
    printf("The mul_a routine is %sconsistent with the matrix terms\n",cons?"":"not ");
    return cons;
}

/** Checks to see if a matrix entry is consistent with the mul_a routine. It
 * assumes that the solution array is zero, and it leaves the array in this
 * condition upon completion.
 * \param[in] i the horizontal co-ordinate of the grid point to consider.
 * \param[in] ij the grid point index.
 * \param[in] ij2 the grid point referenced by the matrix entry.
 * \param[in] v the value of the matrix entry.
 * \param[in] p the two character code for the matrix entry.
 * \return Whether the matrix entry is consistent or not. */
template<class S,class V,class M>
bool tgmg<S,V,M>::cons_check(int i,int ij,int ij2,M a,const char* p) {
    const int vs=tgmg_lapack_type<V>::size;
    for(int k=0;k<(vs>1?vs:1);k++) {
        const char *f="mul_a";
        z[ij2]=tgmg_unit<V>(k);
        V v=a*z[ij2],v2=q.mul_a(i,ij),dv=v2-v;
        if(mod_sq(dv)<=q.acc&&i>0&&i<m-1&&ij>=m&&ij<mn-m) {

            // The product is calculated differently away from the edge of the grid
            v2=tgmg_update_type<S,V,M>::product(q,z,i,ij);dv=v2-v;
            f="mul_a_rows";
        }
        z[ij2]=V(0.);
        if(!(mod_sq(dv)<=q.acc)) {
            printf("a_%s at (%d,%d)",p,ij%m,ij/m);
            if(vs>1) printf(" for component %d",k);
            putchar('=');
            tgmg_print(v,1,10);
            printf(" but %s gives ",f);
            tgmg_print(v2,1,10);
            puts("");
            return false;
        }
    }
    return true;
}

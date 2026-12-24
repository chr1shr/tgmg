// The formulas for updating a grid point away from the edge of the grid in the
// red-black Gauss--Seidel sweeps. A sweep updates two rows of the same color
// together. This file is included by tgmg.hh.

#ifndef TGMG_UPDATE_HH
#define TGMG_UPDATE_HH

/** The types of sweep. When starting from zero, the odd rows and then the even
 * rows are updated using separate formulas that omit the points that are still
 * zero. */
enum tgmg_sweep {tgmg_forward,tgmg_zero_odd,tgmg_zero_even,tgmg_reverse};

/** \brief Whether multiplying two values together costs much less than waiting
 * for the previous grid point to be updated. */
template<class T> struct tgmg_cheap {static const bool value=false;};
template<> struct tgmg_cheap<float> {static const bool value=true;};
template<> struct tgmg_cheap<double> {static const bool value=true;};
template<> struct tgmg_cheap<std::complex<float> > {static const bool value=true;};
template<> struct tgmg_cheap<std::complex<double> > {static const bool value=true;};

/** \brief Finds whether a problem class has the optional mul_a_rows function,
 * either defined directly or inherited.
 *
 * This creates a class that has two members called mul_a_rows if there is one in
 * the problem class. Referring to it is then ambiguous, which removes the first
 * version of the test function from consideration. */
template<class S>
class tgmg_has_rows {
        struct other {int mul_a_rows;};
        struct both : public S, public other {};
        struct yes {char c[2];};
        template<class T,T> struct match;
        template<class T> static char test(match<int other::*,&T::mul_a_rows>*);
        template<class T> static yes test(...);
    public:
        static const bool value=sizeof(test<both>(0))==sizeof(yes);
};

/** \brief The formulas for problem classes that only have the mul_a function. */
template<int mode>
struct tgmg_update {
    /** Updates a grid point.
     * \tparam kind the type of sweep.
     * \param[in] q the problem class.
     * \param[in] (z,b) the solution and source term arrays.
     * \param[in] i the horizontal index of the grid point.
     * \param[in] ij the overall index of the grid point. */
    template<int kind,class S,class V>
    static inline void point(S &q,V *z,V *b,int i,int ij) {
        if(kind==tgmg_zero_odd) z[ij]=q.inv_cc(i,ij,b[ij]-q.a_cl(i,ij)*z[ij-1]);
        else {
            if(kind==tgmg_zero_even) z[ij+1]=V(0.);
            z[ij]=q.inv_cc(i,ij,b[ij]-q.mul_a(i,ij));
        }
    }
    /** Calculates the product of the matrix and the solution, omitting the
     * central matrix entry. */
    template<class S,class V>
    static inline V product(S &q,V *z,int i,int ij) {return q.mul_a(i,ij);}
};

/** \brief The formulas for problem classes that have the mul_a_rows function.
 *
 * The neighbor that has only just been updated is added last, so that the
 * processor can work on the other terms before it is available. */
template<>
struct tgmg_update<1> {
    template<int kind,class S,class V>
    static inline void point(S &q,V *z,V *b,int i,int ij) {
        if(kind==tgmg_forward)
            z[ij]=q.inv_cc(i,ij,b[ij]-(q.mul_a_rows(i,ij)+q.a_cr(i,ij)*z[ij+1]+q.a_cl(i,ij)*z[ij-1]));
        else if(kind==tgmg_reverse)
            z[ij]=q.inv_cc(i,ij,b[ij]-(q.mul_a_rows(i,ij)+q.a_cl(i,ij)*z[ij-1]+q.a_cr(i,ij)*z[ij+1]));
        else if(kind==tgmg_zero_even)
            z[ij]=q.inv_cc(i,ij,b[ij]-(q.mul_a_rows(i,ij)+q.a_cl(i,ij)*z[ij-1]));
        else z[ij]=q.inv_cc(i,ij,b[ij]-q.a_cl(i,ij)*z[ij-1]);
    }
    template<class S,class V>
    static inline V product(S &q,V *z,int i,int ij) {
        return q.mul_a_rows(i,ij)+q.a_cr(i,ij)*z[ij+1]+q.a_cl(i,ij)*z[ij-1];
    }
};

/** \brief The formulas for problem classes that have the mul_a_rows function,
 * where the vector and matrix data types are both simple numbers.
 *
 * The neighbor that has only just been updated is multiplied by the reciprocal
 * of the central matrix entry separately from the other terms. This takes an
 * extra multiplication, but there is then only one multiplication and one
 * subtraction between one grid point and the next. */
template<>
struct tgmg_update<2> : public tgmg_update<1> {
    template<int kind,class S,class V>
    static inline void point(S &q,V *z,V *b,int i,int ij) {
        if(kind==tgmg_reverse)
            z[ij]=q.inv_cc(i,ij,b[ij]-(q.mul_a_rows(i,ij)+q.a_cl(i,ij)*z[ij-1]))
                 -q.inv_cc(i,ij,V(q.a_cr(i,ij)))*z[ij+1];
        else {
            V s=kind==tgmg_zero_odd?b[ij]
                     :(kind==tgmg_zero_even?b[ij]-q.mul_a_rows(i,ij)
                     :b[ij]-(q.mul_a_rows(i,ij)+q.a_cr(i,ij)*z[ij+1]));
            z[ij]=q.inv_cc(i,ij,s)-q.inv_cc(i,ij,V(q.a_cl(i,ij)))*z[ij-1];
        }
    }
};

/** \brief Chooses which formulas to use for a problem class. */
template<class S,class V,class M>
struct tgmg_update_type
    : public tgmg_update<!tgmg_has_rows<S>::value?0:(tgmg_cheap<V>::value&&tgmg_cheap<M>::value?2:1)> {};

#endif

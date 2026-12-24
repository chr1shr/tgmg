#include <cstdlib>

#include "helmholtz.hh"

const double pi=3.1415926535897932384626433832795;

/** Initializes the constants and allocates memory. The setup function of the
 * multigrid solver must be called before solving any linear systems.
 * \param[in] (m_,n_) the dimensions of the grid. The lower and upper edges are
 *                    part of the grid.
 * \param[in] (ax_,bx_) the lower and upper x-coordinate rectangle bounds. Since
 *                      the grid is periodic, there are no grid points at x=bx_.
 * \param[in] (ay_,by_) the lower and upper y-coordinate rectangle bounds.
 * \param[in] k the wavenumber.
 * \param[in] shift the factor to multiply k^2 by in the preconditioner. */
helmholtz::helmholtz(int m_,int n_,double ax_,double bx_,double ay_,double by_,
        double k,cpx shift)
    : tgmg_five_point<helmholtz,cpx>(m_,n_,true,false,false), ax(ax_), bx(bx_),
    ay(ay_), by(by_), dx((bx-ax)/m), dy((by-ay)/(n-1)), fex(1./(dx*dx)),
    fey(1./(dy*dy)), fm_full(-2*(fex+fey)+k*k), fm(-2*(fex+fey)+shift*k*k),
    fm_inv(1./fm), mg(*this,NULL,NULL), mem(new cpx[10*static_cast<size_t>(mn)]) {
    x=mem+mn;
    set_pointers(mem,x);
#pragma omp parallel for
    for(int ij=0;ij<mn;ij++) b[ij]=x[ij]=0.;
}

/** The class destructor frees the dynamically allocated memory. */
helmholtz::~helmholtz() {
    delete [] mem;
}

/** Solves the Helmholtz problem using the preconditioned Bi-CGSTAB method,
 * starting from the values that are in the solution vector.
 * \param[in] tol the tolerance on the size of the residual, relative to the size
 *                of the source term.
 * \param[in] max_iters the maximum number of iterations.
 * \param[in] verbose whether to print the residual after each iteration.
 * \return The number of iterations, or -1 if the method did not converge. */
int helmholtz::solve(double tol,int max_iters,bool verbose) {
    int ij,l=0;
    cpx rho=1,alpha=1,omega=1,nrho,beta;
    cpx *p=x+mn,*v=p+mn,*rhat=v+mn,*r=rhat+mn,*s=r+mn,*zz=s+mn,*y=zz+mn,*t=y+mn;

    // Set the solution on the lower and upper edges. Since the equations there do
    // not involve any other points, the residual at the edges is then always zero.
    // If this is not done and the only residual is at the edges, then the first
    // iteration would remove it, leaving a residual that is orthogonal to rhat,
    // and the method would break down.
    for(ij=0;ij<m;ij++) x[ij]=b[ij]/fm_full;
    for(ij=mn-m;ij<mn;ij++) x[ij]=b[ij]/fm_full;

    // Choose the arbitrary vector rhat to just be equal to the initial r
    mul_fa(x,r);
#pragma omp parallel for
    for(ij=0;ij<mn;ij++) {
        rhat[ij]=r[ij]=b[ij]-r[ij];
        v[ij]=p[ij]=0;
    }

    // Do the Bi-CGSTAB iteration
    const double target=tol*l2_norm(b);
    double res=l2_norm(r);
    if(verbose) printf("Iter %d, residual %.10g\n",l,res);
    while(l<max_iters&&!(res<=target)) {
        nrho=iprod(rhat,r);
        beta=(nrho/rho)*(alpha/omega);
        rho=nrho;
#pragma omp parallel for
        for(ij=0;ij<mn;ij++) p[ij]=r[ij]+beta*(p[ij]-omega*v[ij]);
        pc_solve(p,y);
        mul_fa(y,v);
        alpha=rho/iprod(rhat,v);
#pragma omp parallel for
        for(ij=0;ij<mn;ij++) s[ij]=r[ij]-alpha*v[ij];
        pc_solve(s,zz);
        mul_fa(zz,t);
        omega=iprod(t,s)/iprod(t,t);
#pragma omp parallel for
        for(ij=0;ij<mn;ij++) {
            x[ij]+=alpha*y[ij]+omega*zz[ij];
            r[ij]=s[ij]-omega*t[ij];
        }
        l++;
        res=l2_norm(r);
        if(verbose) printf("Iter %d, residual %.10g\n",l,res);
    }

    // Reset the multigrid solver to refer to the source and solution
    set_pointers(mem,x);
    return res<=target?l:-1;
}

/** Calculates the inner product of two complex fields.
 * \param[in] (u,v) pointers to the two fields.
 * \return The inner product. */
cpx helmholtz::iprod(cpx *u,cpx *v) {
    double re=0,im=0;
#pragma omp parallel for reduction(+:re,im)
    for(int ij=0;ij<mn;ij++) {
        const cpx w=std::conj(u[ij])*v[ij];
        re+=w.real();im+=w.imag();
    }
    return cpx(re,im);
}

/** Applies the preconditioner, using a single multigrid V-cycle that starts from
 * zero. The Bi-CGSTAB method needs the preconditioner to be the same linear
 * operation each time, so the V-cycle must not start from any other values.
 * \param[in] u a pointer to the source data.
 * \param[in] v a pointer to the solution. */
void helmholtz::pc_solve(cpx *u,cpx *v) {
#pragma omp parallel for
    for(int ij=0;ij<mn;ij++) v[ij]=0.;
    set_pointers(u,v);
    mg.v_cycle();
}

/** Multiplies an input field by the matrix for the Helmholtz equation.
 * \param[in] u a pointer to the input field to consider.
 * \param[in] v a pointer to the solution. */
void helmholtz::mul_fa(cpx *u,cpx *v) {
    z=u;
#pragma omp parallel for
    for(int j=0;j<mn;j+=m) for(int i=0;i<m;i++)
        v[i+j]=fm_full*u[i+j]+mul_a(i,i+j);
}

/** Calculates the root mean square size of a complex field.
 * \param[in] u a pointer to the field.
 * \return The root mean square size. */
double helmholtz::l2_norm(cpx *u) {
    return sqrt(iprod(u,u).real()/mn);
}

/** Sets up a test problem where the solution is zero on the lower edge, and a sine
 * wave on the upper edge. */
void helmholtz::setup_test_problem() {
    for(int ij=0;ij<mn;ij++) b[ij]=x[ij]=0.;
    const double fac=2*pi/(bx-ax);
    for(int i=0;i<m;i++) b[mn-m+i]=sin(4*fac*(ax+i*dx))*fm_full;
}

/** Outputs a field in the Gnuplot binary matrix format.
 * \param[in] filename the name of the file to write to.
 * \param[in] ff a pointer to the field.
 * \param[in] mode the quantity to output. (0=modulus, 1=argument, 2=real part,
 *                 3=imaginary part) */
void helmholtz::output(const char *filename,cpx *ff,int mode) {

    // Assemble the output filename and open the output file
    float *buf=new float[m+1];
    FILE *outf=fopen(filename,"wb");
    if(outf==NULL) {
        fputs("File output error\n",stderr);
        exit(1);
    }

    // Output the first line of the file
    int i,j;
    *buf=m;
    float *bp=buf+1,*be=buf+m+1;
    for(i=0;i<m;i++) *(bp++)=ax+i*dx;
    fwrite(buf,sizeof(float),m+1,outf);

    // Output the field values to the file
    cpx *fp=ff;
    for(j=0;j<n;j++) {
        *buf=ay+j*dy;bp=buf+1;
        switch(mode) {
            case 0:while(bp<be) *(bp++)=std::abs(*(fp++));break;
            case 1:while(bp<be) *(bp++)=std::arg(*(fp++));break;
            case 2:while(bp<be) *(bp++)=std::real(*(fp++));break;
            case 3:while(bp<be) *(bp++)=std::imag(*(fp++));
        }
        fwrite(buf,sizeof(float),m+1,outf);
    }

    // Close the file
    fclose(outf);
    delete [] buf;
}

// Explicit instantiation
#include "tgmg.cc"
template class tgmg<helmholtz,cpx,cpx>;
template class tgmg_base<helmholtz,cpx,cpx>;
template class tgmg_base<tgmg_level<cpx,cpx>,cpx,cpx>;

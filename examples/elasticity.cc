#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "elasticity.hh"

/** Initializes the constants, and sets the stress to zero.
 * \param[in] (m_,n_) the dimensions of the grid.
 * \param[in] (ax_,bx_) the range of the x coordinate. The upper limit is the periodic
 *                      image of the lower one.
 * \param[in] (ay_,by_) the range of the y coordinate.
 * \param[in] (lambda_,mu_) the Lame parameters. */
elasticity::elasticity(int m_,int n_,double ax_,double bx_,double ay_,double by_,
                       double lambda_,double mu_)
    : tgmg_nine_point<elasticity,vec,mat>(m_,n_,true,false),
    ax(ax_), ay(ay_), dx((bx_-ax_)/m_), dy((by_-ay_)/(n_-1)), lambda(lambda_), mu(mu_),
    s(new stress[mn-m]), px((lambda+2*mu)/(dx*dx)), py((lambda+2*mu)/(dy*dy)),
    sx(mu/(dx*dx)), sy(mu/(dy*dy)), q(0.25*(lambda+mu)/(dx*dy)), ccx(2*(px+sy)),
    ccy(2*(sx+py)), cix(1/ccx), ciy(1/ccy) {
    clear_stress();
}

/** Sets the stress to zero. */
void elasticity::clear_stress() {
    for(int ij=0;ij<mn-m;ij++) s[ij].xx=s[ij].xy=s[ij].yy=0;
}

/** Adds a circular inclusion, which has undergone a transformation strain. If there
 * was no material around it, then it would deform by this amount without any stress.
 * To fit into its original position it must have a stress of -C:e, where e is the
 * transformation strain.
 * \param[in] (x,y) the center of the inclusion.
 * \param[in] r the radius of the inclusion.
 * \param[in] (exx,exy,eyy) the transformation strain. */
void elasticity::add_inclusion(double x,double y,double r,double exx,double exy,
                               double eyy) {
    const double tr=lambda*(exx+eyy);
    for(int j=0,ij=0;j<n-1;j++) for(int i=0;i<m;i++,ij++) {

        // Smooth out the edge of the inclusion over the width of a cell
        const double X=ax+dx*(i+0.5)-x,Y=ay+dy*(j+0.5)-y;
        double f=0.5+(r-sqrt(X*X+Y*Y))/dx;
        if(f<=0) continue;
        if(f>1) f=1;
        s[ij].xx-=f*(tr+2*mu*exx);
        s[ij].xy-=f*2*mu*exy;
        s[ij].yy-=f*(tr+2*mu*eyy);
    }
}

/** Sets the source term in the linear system to be the divergence of the stress. */
void elasticity::set_source() {
    const double fx=0.5/dx,fy=0.5/dy;
#pragma omp parallel for
    for(int j=0;j<n;j++) for(int i=0,ij=j*m;i<m;i++,ij++) {
        if(wall(ij)) {b[ij]=vec(0);continue;}

        // The stresses in the four cells around this grid point
        const stress *u=s+ij,*ul=u+(i==0?m-1:-1),*d=u-m,*dl=ul-m;
        b[ij]=vec(fx*(d->xx+u->xx-dl->xx-ul->xx)+fy*(ul->xy+u->xy-dl->xy-d->xy),
                  fx*(d->xy+u->xy-dl->xy-ul->xy)+fy*(ul->yy+u->yy-dl->yy-d->yy));
    }
}

/** Adds the stress due to the displacement to the initial stress. The total stress is
 * then in equilibrium, up to the accuracy of the discretization: for a smooth initial
 * stress, the remaining force is proportional to the square of the grid spacing. */
void elasticity::update_stress() {
    const double fx=0.5/dx,fy=0.5/dy;
#pragma omp parallel for
    for(int j=0;j<n-1;j++) for(int i=0,ij=j*m;i<m;i++,ij++) {

        // Calculate the displacement gradient, using the four corners of the cell
        const vec *d=z+ij,*dr=d+(i==m-1?1-m:1),*u=d+m,*ur=dr+m;
        const double u_x=fx*(dr->x+ur->x-d->x-u->x),u_y=fy*(u->x+ur->x-d->x-dr->x),
                     v_x=fx*(dr->y+ur->y-d->y-u->y),v_y=fy*(u->y+ur->y-d->y-dr->y),
                     tr=lambda*(u_x+v_y);
        s[ij].xx+=tr+2*mu*u_x;
        s[ij].xy+=mu*(u_y+v_x);
        s[ij].yy+=tr+2*mu*v_y;
    }
}

/** Saves a field in the Gnuplot binary matrix format.
 * \param[in] filename the name of the file to write to.
 * \param[in] mode the field to output (0:u, 1:v, 2:xx stress, 3:xy stress,
 *                 4:yy stress). */
void elasticity::output(const char *filename,int mode) {
    FILE *outf=fopen(filename,"wb");
    if(outf==NULL) {
        fputs("File output error\n",stderr);
        exit(1);
    }

    // The stresses are at the centers of the cells
    const bool cell=mode>=2;
    const double x0=ax+(cell?0.5*dx:0),y0=ay+(cell?0.5*dy:0);

    // Output the first line of the file, with the x coordinates
    std::vector<float> buf(m+1);
    buf[0]=m;
    for(int i=0;i<m;i++) buf[i+1]=x0+i*dx;
    fwrite(&buf[0],sizeof(float),m+1,outf);

    // Output each row, starting with the y coordinate
    for(int j=0,ij=0;j<(cell?n-1:n);j++) {
        buf[0]=y0+j*dy;
        for(int i=0;i<m;i++,ij++) switch(mode) {
            case 0: buf[i+1]=z[ij].x;break;
            case 1: buf[i+1]=z[ij].y;break;
            case 2: buf[i+1]=s[ij].xx;break;
            case 3: buf[i+1]=s[ij].xy;break;
            case 4: buf[i+1]=s[ij].yy;
        }
        fwrite(&buf[0],sizeof(float),m+1,outf);
    }
    fclose(outf);
}

// Explicit instantiation
#include "tgmg.cc"
template class tgmg<elasticity,vec,mat>;
template class tgmg_base<elasticity,vec,mat>;
template class tgmg_base<tgmg_level<vec,mat>,vec,mat>;

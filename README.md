# TGMG: A templated geometric multigrid library in C++
TGMG is a software library for solving a class of [elliptic partial differential
equations](https://en.wikipedia.org/wiki/Elliptic_partial_differential_equation)
on two-dimensional rectangular grids using the [multigrid
method](https://en.wikipedia.org/wiki/Multigrid_method). A defining
characteristic of the library is that it makes use of C++ templates.
This allows it to work on a range of data types, and also allows
performance-critical parts of the solution method to be inlined during
compilation.

The library makes use of [OpenMP](https://www.openmp.org) for multithreading,
and self-tunes the number of threads used in different parts of the algorithm.
It works on any m &times; n rectangular grid, using either periodic or
non-periodic boundary conditions.

The library will only solve linear systems where the non-zero terms connect
each grid point to its 3 &times; 3 square of orthogonal and diagonal neighbors,
but this includes a wide-range of systems arising in finite-difference and
finite-element discretizations.

The library is [header-only](https://en.wikipedia.org/wiki/Header-only). To use
the library, the user specifies the linear system to be solved, either by writing
a short problem class that contains the matrix entries, or by filling in a matrix.
Several examples are provided. This documentation assumes that the reader is
familiar with the principles behind multigrid methods; for an introduction, see
the textbooks by Briggs *et al.* [1] and Demmel [2].

## Quick start
This complete program solves the Poisson equation -&nabla;&sup2;u=1 on the unit
square, with u=0 on the boundary:
```C++
#include <cstdio>
#include "tgmg.cc"

// Problem class that specifies the matrix entries
struct poisson : public tgmg_five_point<poisson> {
    const double hxx,hyy;
    poisson(int m,int n) : tgmg_five_point<poisson>(m,n,false,false),
        hxx((m+1.)*(m+1.)), hyy((n+1.)*(n+1.)) {}
    double a_cc(int i,int ij) {return 2*(hxx+hyy);}
    double a_cl(int i,int ij) {return -hxx;}
    double a_cr(int i,int ij) {return -hxx;}
    double a_dc(int i,int ij) {return -hyy;}
    double a_uc(int i,int ij) {return -hyy;}
};

int main() {
    const int m=255,n=255;
    poisson p(m,n);

    // Set the source term. The solution is initially zero.
    for(int ij=0;ij<m*n;ij++) p.b[ij]=1;

    // Set up the multigrid hierarchy, and solve using V-cycles
    tgmg<poisson> mg(p,p.b,p.z);
    mg.setup();
    mg.solve_v_cycle();
    printf("Solution at the center: %g\n",p.z[127+m*127]);
}
```
The five functions give the matrix entries that connect each grid point to itself
(**a_cc**), and to its left, right, lower, and upper neighbors (**a_cl**,
**a_cr**, **a_dc**, **a_uc**). The grid points on the boundary are not included,
since the solution is known there. If the program is saved in the **tgmg**
directory as **quick_start.cc**, then it can be compiled on Linux by typing
```Shell
perl tgmg_compile.pl
g++ -fopenmp -O3 -march=native -o quick_start quick_start.cc
```
The first command creates the file **tgmg.cc**, and only needs to be done once.

Alternatively, the matrix entries can be stored, without needing to write a
class:
```C++
    tgmg_matrix<> p(m,n);
    const double hxx=(m+1.)*(m+1.),hyy=(n+1.)*(n+1.);
    for(int j=0;j<n;j++) for(int i=0;i<m;i++) {
        p.a(i,j,0,0)=2*(hxx+hyy);
        p.a(i,j,-1,0)=p.a(i,j,1,0)=-hxx;
        p.a(i,j,0,-1)=p.a(i,j,0,1)=-hyy;
        p.b[i+m*j]=1;
    }
    tgmg<tgmg_matrix<> > mg(p,p.b,p.z);
```
Both approaches are described in more detail
[below](#specifying-a-linear-system).

## Compiling the code examples
The code is written in C++ and has been tested on Linux, MacOS, and Windows
(via [Cygwin](https://www.cygwin.com)). It uses [Perl](http://www.perl.org)
during the compilation procedure. The following documentation assumes you are
familiar with the Linux/Mac/Cygwin
[command-line interface](https://en.wikipedia.org/wiki/Command-line_interface).

The code does not have any required dependencies, although it can output data in
a binary format that can be read by the freeware plotting program
[Gnuplot](http://www.gnuplot.info). It can also use
[LAPACK](https://www.netlib.org/lapack/) to [solve exactly on the coarsest
grid](#solving-exactly-on-the-coarsest-grid).

To compile the code it is necessary to create a common configuration file
called **config.mk** in the parent directory where the **tgmg** repository is
stored. Several templates are provided in the **config** directory. To use,
copy one of the templates into the parent directory. From the **tgmg**
directory, on a Linux computer, type
```Shell
cp config/config.mk.linux ../config.mk
```
On a Mac using GCC 14 installed via [MacPorts](http://www.macports.org), type
```Shell
cp config/config.mk.mac_mp ../config.mk
```
On a Mac using GCC installed via [Homebrew](http://brew.sh), type
```Shell
cp config/config.mk.mac_hb ../config.mk
```
On a Windows computer with Cygwin installed, type
```Shell
cp config/config.mk.win_cw ../config.mk
```
The **lp_lflags** variable in this file contains the flags for linking to LAPACK.
If LAPACK is not available, then leave this variable blank, and everything will
be built without it.

After this, the code examples can be compiled by typing
```Shell
make
```
The multigrid operators can be tested on a range of small grids by typing
```Shell
make check
```
This also tests the exact solver if LAPACK is available.

## Finite-difference example
The example program **pfd_test.cc** demonstrates using the library to solve the
Poisson equation &nabla;&sup2;u=f on a two-dimensional domain [-1,1]&sup2; with
zero Dirichlet boundary conditions on all sides. The solution is discretized on
a 1025 &times; 1025 grid, and the Poisson equation is discretized using the
standard [five-point centered-finite difference
stencil](https://en.wikipedia.org/wiki/Discrete_Laplace_operator) for the
Laplacian. The corresponding linear system Az=b is specified in the
**poisson_fd** class. Unlike in the quick start example, the grid includes the
points on the boundary.

The first part of the **pfd_test.cc** program creates a **poisson_fd** class
called **pfd** with the specified grid size and grid dimensions:
```C++
    // Grid dimensions
    const int m=1025,n=1025;

    // Physical dimensions of the rectangle to solve on
    const double ax=-1,bx=1,ay=ax,by=bx;
    poisson_fd pfd(m,n,ax,bx,ay,by);
```
After this the multigrid solver is created. It is a template that is
instantiated on three classes: (1) the problem class, (2) the data type for
entries in b and z, and (3) the data type for entries in A. For problem classes
like this one that use a base class from the library, the two data types can be
omitted.
```C++
    // Initialize the multigrid solver, set the verbosity to maximum, and set
    // up the multigrid hierarchy
    tgmg<poisson_fd,double,double> mg(pfd,pfd.b,pfd.z);
```
TGMG can has four different levels of messages, which is controlled by the
**verbose** class member. They are: (0) silent operation, (1) error messages
only, (2) a summary of convergence information for the solution, (3) detailed
residual messages per V-cycle. In this example, the level is set to three. In
addition, a call to the **setup()** function is made, which calculates the
linear systems on the coarser grids:
```C++
    mg.verbose=3;
    mg.setup();
```
The source term is then initialized as a Gaussian, and the solution array is
set to zero, after which the linear system is solved using multigrid V-cycles:
```C++
    // Set up the solution and source arrays
    mg.clear_z();
    pfd.gaussian_source_term(0,0,1,1);

    // Solve using multigrid V-cycles
    mg.solve_v_cycle();
```
Finally, the solution and source terms are saved in a binary format that can be
read by Gnuplot:
```C++
    // Output the solutions in a format that can be read by Gnuplot using
    // either of the following two commands:
    // 
    // 1. For color map plot
    // plot [-1:1] [-1:1] 'filename' matrix binary with image
    //
    // 2. For 3D plot
    // splot [-1:1] [-1:1] 'filename' matrix binary
    const double dx=(bx-ax)/(m-1),dy=(by-ay)/(n-1);
    mg.output_b("src.0",ax,dx,ay,dy);
    mg.output_z("sol.0",ax,dx,ay,dy);
```
When the program is run using eight threads it produces the following output:
```
# Top grid level: (1025,1025) [odd,odd] {8,8,-,8}
# Grid level  0 : (513,513) [odd,odd] {8,8,8,8}
# Grid level  1 : (257,257) [odd,odd] {8,8,8,8}
# Grid level  2 : (129,129) [odd,odd] {8,8,1,1}
# Grid level  3 : (65,65) [odd,odd] {1,1,1,1}
# Grid level  4 : (33,33) [odd,odd] {1,1,1,1}
# Grid level  5 : (17,17) [odd,odd] {1,1,1,1}
# Grid level  6 : (9,9) [odd,odd] {1,1,1,1}
# Grid level  7 : (5,5) [odd,odd] {1,-,1,1}
Iteration 4, residual 5.18612e-10
Iteration 8, residual 1.95001e-18
8 iters, res 0.0468185->1.95001e-18, 2.04755 digits per iter
```
The first few lines describe the hierarchy of coarser grids that TGMG has
created. Each grid is made from the previous one by keeping every other grid
point in each direction, along with the end points if the grid is not periodic.
For non-periodic grids, using problem dimensions of 2<sup>k</sup>+1 gives a
convenient implementation [1], since every grid in the hierarchy has an odd
number of points, so that the points that are kept are evenly spaced. For
periodic grids, dimensions of 2<sup>k</sup> have the same property.

TGMG can also coarsen grids of any other size. The last cell on the coarser grid
is then narrower than the others, and the interpolation accounts for this by
using the positions of the grid points. A very narrow cell would slow down the
convergence, and therefore if its width would be less than 0.3 times that of the
others, it is merged into the neighboring cell. This threshold is set by
**tgmg_merge_threshold** in **tgmg_config.hh**. With this approach, the number
of V-cycles needed for a smooth problem like this one is almost the same for all
grid sizes.

The numbers in the curly brackets correspond to the threads that TGMG has
chosen to perform the different operations on that grid. The four numbers
correspond to (1) Gauss–Seidel sweeps, (2) restriction, (3) interpolation, and
(4) clearing arrays. Once the grid becomes too small, it is no longer
advantageous to use threads, and the library switches to single-threaded
operation. The library only ever uses one thread or the maximum number, since
switching between other numbers of threads can be slow.

By default, OpenMP uses every hardware thread of the computer. If other programs
are running at the same time, then even one of them can slow down all of the
threads, and TGMG may choose to only use a single thread. To avoid this, leave
some hardware threads free by setting the OMP_NUM_THREADS environment variable.
The number of physical cores is usually a good choice.

The library then prints out the square residual per grid point as the
iterations progress. After eight iterations the error threshold has been
reached, and the library prints a message about the overall reduction in
the residual. The code estimates the number of digits of accuracy gained per
iteration, but this is only approximate since once the algorithm converges, the
residual may be dominated by rounding error.

The images below show the source term (left) and the solution (right).

![Plots of Gaussian source term (left) and solution to the Poisson equation](https://people.seas.harvard.edu/~chr/tgmg/pfdt.png)

## Specifying a linear system
There are three ways to specify the linear system. The first two are the
simplest. All of them work with the same solver.

|Approach|When to use it|
|--------|--------------|
|Use a base class, and write the matrix entries|The entries can be computed quickly from a formula. This needs the least memory, and is usually the fastest.|
|Fill in a **tgmg_matrix**|The entries are expensive to compute, or are assembled from elements.|
|Write a complete problem class|The matrix multiplication can be simplified further.|

### Using a base class
A problem class can be derived from **tgmg_nine_point**, and must then define nine
functions for the matrix entries:

|**a_ul(i,ij)**|**a_uc(i,ij)**|**a_ur(i,ij)**|
|--------------|--------------|--------------|
|**a_cl(i,ij)**|**a_cc(i,ij)**|**a_cr(i,ij)**|
|**a_dl(i,ij)**|**a_dc(i,ij)**|**a_dr(i,ij)**|

For a given grid point, these functions return the matrix entries corresponding
to the 3 &times; 3 set of neighboring grid points. They are functions of the
horizontal index **i** and the overall grid index **ij** (equal to
**i+j&times;m**). The vertical index is not given, because it can be calculated
from the other two if it is needed.

If there are no entries for the diagonal neighbors, then use **tgmg_five_point**,
where only **a_cl**, **a_cr**, **a_dc**, **a_uc**, and **a_cc** are needed. The
**poisson_fd** class is an example of this, and the **poisson_fem** class is an
example that uses **tgmg_nine_point**.

The name of the problem class is given as the first template argument of the base
class, *e.g.* **struct poisson : public tgmg_five_point&lt;poisson&gt;**. The
constructor of the base class takes the grid dimensions **m** and **n**, followed
by the periodicity in the x and y directions. It provides these class members:

- **z** and **b**, the arrays for the solution and the source term, which are
  initially zero. To use existing arrays, add a fifth argument of **false** to
  the constructor, and then set **z** and **b** to point to them.
- **acc**, the threshold on the mean square residual at which to stop. If this is
  not set, then it is chosen when **setup()** is called, based on the size of the
  diagonal matrix entries. This assumes that the solution has a typical size of
  about one. If the solution is much smaller, then set a smaller value.
- **gs_mode**, the type of Gauss–Seidel sweep to use.
- **edge(i,ij)**, which returns whether a grid point is on the edge of the grid.

In a periodic direction, the neighbors wrap around to the other side of the grid.
In a non-periodic direction, any matrix entry that refers to a point outside the
grid is ignored, and there is no need to set it to zero. This is the same as
setting the solution to be zero there.

If any of the matrix entries change, then call **setup()** again before solving.

### Filling in a matrix
The **tgmg_matrix** class stores all of the matrix entries. In the function
**a(i,j,di,dj)**, the first two arguments are the grid point for the row of the
matrix, and the second two are the position of the neighbor relative to it, each
of which can be -1, 0, or 1. The entries are initially zero, and can be set or
added to. The program **mat_test** uses this to assemble a finite-element problem
with a coefficient that varies in space.

The class stores ten numbers per grid point. If the matrix is too large for the
processor's cache, then it can be slower than computing the entries, depending on
the speed of the memory. For the simple entries in the **poisson_fd** class on a
1025 &times; 1025 grid, V-cycles took between 1.2 and 2.2 times as long on the
computers that were tested.

### Writing a complete problem class
A problem class does not have to use a base class. It must then contain the
members **m**, **n**, **x_prd**, **y_prd**, **gs_mode**, and **acc**, plus the
nine functions for the matrix entries. It must also contain two further functions:

- **inv_cc(i,ij,v)** returns the division of the value v by the diagonal entry
  of the linear system at grid point (i,j),
- **mul_a(i,ij)** returns the result of the matrix multiplication A'z at grid
  point (i,j), where A' contains all off-diagonal entries in A. It must take into
  account the edges of the grid and any periodicity.

These are redundant, but they are frequently called in the Gauss–Seidel sweeps,
and so writing them separately can improve the speed. The **vpoiss_fem** class is
an example of this, where the terms in the matrix multiplication can be grouped
together. The two functions can also be added to a class that uses a base class,
to replace the ones that are provided.

### Data types
The library works with any data type that supports the basic arithmetic
operations, and has a **mod_sq** function that returns the square of its size as a
**double**. The base classes and **tgmg_matrix** use **double** by default, and
the data types are given as extra template arguments. The first is for the source
and solution, and the second is for the matrix entries, which can be omitted if it
is the same. For example, **tgmg_matrix&lt;std::complex&lt;double&gt; &gt;** is for
a complex linear system, and **tgmg_matrix&lt;vec,mat&gt;** is for a problem with
several unknowns at each grid point, using custom vector and matrix types.

## Solving exactly on the coarsest grid
By default, TGMG applies Gauss–Seidel sweeps on the coarsest grid, which usually
has around 5 &times; 5 points. This works well for many problems, such as the
Poisson equation. However, for some problems the sweeps diverge on very coarse
grids, even though they work well on the finer ones. Examples are the Helmholtz
equation, and equations where advection is much stronger than diffusion. For
these cases, TGMG can stop at a larger grid and solve the linear system there
exactly, using the LU factorization for banded matrices in LAPACK. To do this,
add one line before the call to **setup()**:
```C++
    mg.use_direct_solver();
    mg.setup();
```
The hierarchy then stops at the first grid that has 300 points or fewer, such as
17 &times; 17. A different limit can be given as an argument, *e.g.*
**mg.use_direct_solver(1100)** for a 33 &times; 33 grid. If the original grid is
within the limit, then a single V-cycle gives the exact solution. The matrix is
factorized each time that **setup()** or **calculate_rat()** is called.

If the V-cycles do not converge, then try a larger limit. For example, for the
Helmholtz equation &nabla;&sup2;u+k&sup2;u=f on the unit square with k=20, the
V-cycles diverge when the coarsest grid is 33 &times; 33, but each one reduces the
error by a factor of about eight when it is 129 &times; 129. If k&sup2; is very
close to an eigenvalue of -&nabla;&sup2;, then the V-cycles may not converge for
any practical limit. Using the V-cycles as a preconditioner usually avoids this
problem, as shown by the program [**helm_test**](#other-test-problems). The
factorization becomes expensive on large grids: doubling the number of points in
each direction makes it take roughly ten to twenty times longer.

To use this feature, compile with the **TGMG_LAPACK** macro defined, and link to
LAPACK:
```Shell
g++ -fopenmp -O3 -DTGMG_LAPACK -o my_program my_program.cc -llapack -lblas
```
If the macro is not defined, then the library doesn't refer to LAPACK at all, and
calling **use_direct_solver()** stops the program with an error message.

### Singular linear systems
Some linear systems do not have a unique solution. A common example is
&nabla;&sup2;u=f with Neumann boundary conditions, where any constant can be
added to u, and there is only a solution if f satisfies a constraint. The exact
solver detects these cases automatically. It finds all of the vectors in the null
space of the coarse matrix, removes the part of the source term that has no
solution, and returns the solution that has no component in the null space. This
also works when there are several null vectors, such as the translations and
rotation in linear elasticity.

If f does not satisfy the constraint, then the sweeps make u drift by a constant
in each V-cycle, and they also change its shape. The exact solver makes both of
these effects much smaller, but the sweeps on the finer grids still contribute
to them. It is therefore best to make f satisfy the constraint, by subtracting a
constant from it.

### Custom data types
The exact solver works with **float**, **double**, and their **std::complex**
versions. To use it with another data type, define a specialization of
**tgmg_lapack_type** that describes how to access its components. For example,
for a problem with two unknowns at each grid point, using a **vec** class with
members x and y, and a **mat** class with members a, b, c, and d:
```C++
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
```
If the vector type has more components than there are rows in the matrix type,
then it is treated as several source terms for the same linear system. The
program **direct_test.cc** contains examples of this.

## Other test problems
The program **pfd_time** measures the time for the TGMG library to solve the
**poisson_fd** problem 500 times, using Gaussian source terms that slowly
change for each test case. On a 1025 &times; 1025 grid, using eight threads on
an iMac with 3.6 GHz 8-core Intel Core i9, the code takes 43 ms per solution,
with an average of six V-cycles per solve.

The program **pfem_test** demonstrates solving a Poisson equation using
a finite-element discretization based on bilinear equations. It makes use of
the **poisson_fem** problem class described in **poisson_fem.hh** and
**poisson_fem.cc**.

The program **mat_test** solves the equation -&nabla;&middot;(c&nabla;u)=f by
filling in a **tgmg_matrix**. The coefficient c is ten times larger inside a
circle.

The program **vpfem_test** solves the equation -&nabla;&middot;(c&nabla;u)=f
where c is a spatially-varying field. Equations like this occur in many
physical problems, such as when simulating fluids with varying density [3,4,5],
or simulating porous media flow with varying permeability [6].

If c has large variations in size over the domain, then V-cycles become
inefficient. The program **mpcg_test** uses TGMG as a component in the
multigrid preconditioned conjugate gradient algorithm [7], which gives better
convergence.

The program **helm_test** solves the Helmholtz equation
&nabla;&sup2;u+k&sup2;u=f, using the **helmholtz** class described in
**helmholtz.hh** and **helmholtz.cc**. V-cycles do not usually converge for this
equation, since the linear system is indefinite. Instead, it is solved with the
Bi-CGSTAB method, using a V-cycle as the preconditioner. This is an example of a
problem with complex numbers. The program uses two different preconditioners:

- The first is a shifted Laplacian, where k&sup2; is multiplied by the imaginary
  unit. V-cycles converge for this modified equation, and Bi-CGSTAB takes about 100
  iterations.
- The second is only used if LAPACK is available. It uses the original equation,
  with an [exact solve on the coarsest grid](#solving-exactly-on-the-coarsest-grid),
  and takes about 10 iterations. For larger values of k, the coarsest grid needs
  more points. For example, with k=40 on the unit square, a limit of 4,300 points
  works well.

## Applications of the library
This library has been developed by Chris Rycroft with feedback from the
Rycroft group and collaborators, and it has been used in a number of scientific
projects and publications.

It has been used in a sequence of papers that study bulk metallic glasses
[8,9,10], a new type of alloy under consideration for a variety of technological
applications. It has been used in the incompressible reference map technique [5],
a new numerical method for fluid–structure interaction. It has also been used
to enforce incompressibility constraints in models of porous media flow [6,11].

## Contact
For questions about the code, contact [Chris Rycroft](https://people.math.wisc.edu/~chr/).

## Acknowledgments
This work has been partially supported by the National Science Foundation under
Grant Nos. DMR-1409560 and DMS-1753203, and by the Applied Mathematics Program
of the U.S. DOE Office of Science Advanced Scientific Computing Research under
contract number DE-AC02-05CH11231.

## Bibliography
1. William L. Briggs, Van Emden Henson, and Steve F. McCormick, *A Multigrid
   Tutorial, Second Edition*, SIAM (2000).
   [doi:10.1137/1.9780898719505](https://doi.org/10.1137/1.9780898719505)

2. James W. Demmel, *Applied Numerical Linear Algebra*, SIAM (1997).
   [doi:10.1137/1.9781611971446](https://doi.org/10.1137/1.9781611971446)

3. Mark Sussman, Ann S. Almgren, John B. Bell, Phillip Colella, Louis H.
   Howell, and Michael L. Welcome, *An adaptive level set approach for
   incompressible two-phase flows*, J. Comput. Phys. **148**, 81–124 (1999).
   [doi:10.1006/jcph.1998.6106](https://doi.org/10.1006/jcph.1998.6106)

4. Jiun-Der Yu, Shinri Sakai, and James A. Sethian, *A coupled level set
   projection method applied to ink jet simulation*, Interface Free Bound.
   **5**, 459–482 (2003).
   [doi:10.4171/IFB/87](https://doi.org/10.4171/IFB/87)

5. Chris H. Rycroft, Chen-Hung Wu, Yue Yu, and Ken Kamrin, *Reference map
   technique for incompressible fluid–structure interaction*, J. Fluid Mech.
   **898**, A9 (2020).
   [doi:10.1017/jfm.2020.353](https://doi.org/10.1017/jfm.2020.353)

6. Nicholas J. Derr, David C. Fronk, Christoph A. Weber, Amala Mahadevan, Chris
   H. Rycroft, and L. Mahadevan, *Flow-driven branching in a frangible porous
   medium*, Phys. Rev. Lett. **125**, 158002 (2020).
   [doi:10.1103/PhysRevLett.125.158002](https://doi.org/10.1103/PhysRevLett.125.158002)

7. O. Tatebe, *The multigrid preconditioned conjugate gradient method*, in 6th
   Copper Mountain Conference on Multigrid Methods, Copper Mountain, CO, April
   4–9, 1993. [NASA Technical Reports Server 19940017009](https://ntrs.nasa.gov/search.jsp?R=19940017009)

8. Chris H. Rycroft, Yi Sui, and Eran Bouchbinder, *An Eulerian projection
   method for quasi-static elastoplasticity*, J. Comput. Phys. **300**,
   136–166 (2015).
   [doi:10.1016/j.jcp.2015.06.046](https://doi.org/10.1016/j.jcp.2015.06.046)

9. Manish Vasoya, Chris H. Rycroft, and Eran Bouchbinder, *Notch fracture
   toughness of glasses: Rate, age and geometry dependence*, Phys. Rev. Applied
   **6**, 024008 (2016).
   [doi:10.1103/PhysRevApplied.6.024008](https://doi.org/10.1103/PhysRevApplied.6.024008)

10. Adam R. Hinkle, Chris H. Rycroft, Michael D. Shields, and Michael L. Falk,
   *Coarse graining atomistic simulations of plastically deforming amorphous
   solids*, Phys. Rev. E. **95**, 053001 (2017).
   [doi:10.1103/PhysRevE.95.053001](https://doi.org/10.1103/PhysRevE.95.053001)

11. Christoph A. Weber, Chris H. Rycroft, and L. Mahadevan, *Differential
   activity-driven instabilities in biphasic active matter*, Phys. Rev. Lett.
   **120**, 248003 (2018).
   [doi:10.1103/PhysRevLett.120.248003](https://doi.org/10.1103/PhysRevLett.120.248003)

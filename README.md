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
the library, the user specifies the linear system to be solved, either by
writing a short problem class that contains the matrix entries, or by filling in
a matrix. Several [examples](examples/README.md) are provided. This
documentation assumes that the reader is familiar with the principles behind
multigrid methods; for an introduction, see the textbooks by Briggs *et al.* [1]
and Demmel [2].

AI agents such as Claude and ChatGPT should start with [**AGENTS.md**](AGENTS.md), which
is a short guide to the main points and common mistakes. Agents only read this file
automatically when they are working in this repository. If you use the library in
another project, then add this line to the **AGENTS.md** or **CLAUDE.md** file there,
with the correct path:
```
Before writing or changing any code that uses TGMG, read ../tgmg/AGENTS.md.
```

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
perl src/tgmg_compile.pl
g++ -fopenmp -O3 -march=native -Isrc -o quick_start quick_start.cc
```
The first command creates the file **src/tgmg.cc**, and only needs to be done once.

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

## Compiling the examples and tests
The code is written in C++ and has been tested on Linux, MacOS, and Windows (via
[Cygwin](https://www.cygwin.com)). It uses [Perl](http://www.perl.org) during
the compilation procedure. The following documentation assumes you are familiar
with the Linux/Mac/Cygwin [command-line
interface](https://en.wikipedia.org/wiki/Command-line_interface).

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
be built without it. One of the examples uses the [QD
library](https://www.davidhbailey.com/dhbsoftware/) for extended precision, and is
only built if the **qd_lflags** variable is set. The templates contain suitable values
for this and **qd_iflags**, which are commented out by default.

After this, the examples and tests can be compiled by typing
```Shell
make
```
The programs are placed in the **bin** directory, and can be run by typing, for
example, **bin/pfd_test**. The multigrid operators can be tested on a range of
small grids by typing
```Shell
make check
```
This also tests the exact solver if LAPACK is available.

To use the library in another project, add the **src** directory to the include path.
Since the code is in the header files, a program must be recompiled when the library
is updated. With GCC, the easiest way to do this is to use the **-MMD** flag, which
makes a list of the headers that each file depends on. The
[**Makefile**](Makefile) in this repository is an example.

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
  about one. See [below](#when-to-stop) for how to choose a different value.
- **gs_mode**, the type of Gauss–Seidel sweep to use.
- **edge(i,ij)**, which returns whether a grid point is on the edge of the grid.

In a periodic direction, the neighbors wrap around to the other side of the grid.
In a non-periodic direction, any matrix entry that refers to a point outside the
grid is ignored, and there is no need to set it to zero. This is the same as
setting the solution to be zero there. For other types of boundary condition, change the
matrix entries and the source term. The [boundary condition
example](examples/README.md#boundary-conditions) explains how to do this, and how to
choose the entries so that the V-cycles converge quickly.

If any of the matrix entries change, then call **setup()** again before solving.

### Filling in a matrix
The **tgmg_matrix** class stores all of the matrix entries. In the function
**a(i,j,di,dj)**, the first two arguments are the grid point for the row of the
matrix, and the second two are the position of the neighbor relative to it, each
of which can be -1, 0, or 1. The entries are initially zero, and can be set or
added to. The program [**mat_test**](examples/mat_test.cc) uses this to assemble a
finite-element problem with a coefficient that varies in space.

The class stores ten numbers per grid point. If the matrix is too large for the
processor's cache, then it can be slower than computing the entries, depending on
the speed of the memory. For the simple entries in the **poisson_fd** class on a
1025 &times; 1025 grid, V-cycles took between 1.3 and 2.1 times as long on the
computers that were tested. If the entries need many arithmetic operations, then
storing them can be faster: for the **vpoiss_fem** class on the same grid, it took
between half as long and about the same time.

### Writing a complete problem class
A problem class does not have to use a base class. It must then contain the
members **m**, **n**, **x_prd**, **y_prd**, **gs_mode**, and **acc**, plus the
nine functions for the matrix entries. To [use it as a
preconditioner](#using-a-v-cycle-as-a-preconditioner), it must also contain the pointer
**z** to the solution that is used by **mul_a**, which the library must be able to change.
It must also contain two further functions:

- **inv_cc(i,ij,v)** returns the division of the value v by the diagonal entry
  of the linear system at grid point (i,j). It must match **a_cc**, since the
  library uses this to calculate the residual with fewer operations.
- **mul_a(i,ij)** returns the result of the matrix multiplication A'z at grid
  point (i,j), where A' contains all off-diagonal entries in A. It must take
  into account the edges of the grid and any periodicity.

These are redundant, but they are frequently called in the Gauss–Seidel sweeps,
and so writing them separately can improve the speed. The
[**vpoiss_fem**](examples/vpoiss_fem.hh) class is an example of this, where the
terms in the matrix multiplication can be grouped together.

There is one optional function:

- **mul_a_rows(i,ij)** returns the part of A'z that comes from the six neighbors in
  the rows above and below. It is only called for grid points that are not on the
  edge of the grid, and so it does not need to consider periodicity.

If this is present, then the Gauss–Seidel sweeps use it along with **a_cl** and
**a_cr** in place of **mul_a**. This lets the processor work on the other terms
while it waits for the left neighbor to be updated. It can be faster if **a_cl** and
**a_cr** are quick to compute, and slower if they are not, so it is best to time
both versions.

The base classes and **tgmg_matrix** already contain all three functions. A class
that uses a base class can define its own version of **inv_cc** or **mul_a_rows** to
replace the one that is provided. The **mul_a** function in the base classes calls
**mul_a_rows**, so it does not need to be replaced.

To test that all of these functions match the matrix entries, include
**tgmg_debug.cc** after **tgmg.cc**, and call the **check_consistent()** function
of the **tgmg** class. This clears the solution. The **check_symmetric()** function
tests whether the matrix is symmetric. Both print a message for each error, and
return whether the test passed. For custom data types with several components, define
**tgmg_lapack_type** as described [below](#custom-data-types), so that these functions
can test each component. The test for symmetry requires this.

### Data types
The base classes and **tgmg_matrix** use **double** by default. Other data types
are given as extra template arguments. The first is for the source and solution, and
the second is for the matrix entries, which can be omitted if it is the same. Some
uses of this are:

|Use|Source and solution|Matrix entries|Example|
|---|-------------------|--------------|-------|
|Complex linear systems|**std::complex&lt;double&gt;**|**std::complex&lt;double&gt;**|[**helm_test**](examples/README.md#helmholtz-equation)|
|Several unknowns at each grid point|A vector|A matrix|[**elas_test**](examples/README.md#linear-elasticity)|
|Several source terms for the same matrix|An array of numbers|**double**|[**multi_test**](examples/README.md#several-source-terms)|
|Extended precision|**dd_real** or **qd_real**|The same, or **double** if the entries are exact|[**qd_test**](examples/README.md#extended-precision)|

A custom data type can be used if it can be constructed from a **double**, and has
the following operations, where **V** is the type for the source and solution, **M**
is the type for the matrix entries, and **c** is a **double**:

- **V+V**, **V-V**, **V+=V**, **c\*V**, and **M\*V**,
- **M+M**, **M+=M**, **c\*M**, and **c/M**, which is c multiplied by the inverse,
- **mod_sq(V)**, which returns the square of the size of V as a **double**, and is
  used to measure the residual,
- **float_output(V)**, which returns a **float**, and is only needed for saving
  fields to files.

The file [**vec_mat.hh**](examples/vec_mat.hh) contains an example of a vector and
matrix that can be copied and modified. It also contains the definitions of
**tgmg_lapack_type** that are needed for the [exact solver](#custom-data-types).

## Solving a linear system
After creating a **tgmg** object and calling **setup()**, as in the [quick
start](#quick-start) example, the linear system is usually solved by calling
**solve_v_cycle()**. This section describes how to control this function, and the
alternatives to it.

### When to stop
The **solve_v_cycle()** function applies V-cycles until the mean square residual is less
than **acc**, and returns whether this was achieved. It gives up after 4,000 V-cycles. For
example, to make the root mean square residual 10<sup>8</sup> times smaller than that of the
source term, set **acc** to 10<sup>-16</sup> times the mean of b&sup2;.

There is a limit to how small the residual can be, because of rounding error. In double
precision, the root mean square residual cannot be much less than about 10<sup>-16</sup>
times the typical size of the terms in Az, such as **a_cc** multiplied by the solution. On
fine grids, or if the coefficients are large, this can be much larger than
10<sup>-16</sup> times the source term. Therefore **acc** should not be less than the
square of this value. The error in the solution can still be small when this limit is
reached.

To have more control, call **v_cycle()** to apply a single V-cycle, and **l2_error()** to
calculate the mean square residual. The **relative_residual()** function returns the root
mean square of b-Az divided by the root mean square of b, which does not depend on how the
linear system is scaled. If b is zero, then it returns zero if the residual is also zero,
and infinity otherwise. Each call to **l2_error()** or **relative_residual()** goes through
the whole grid, so do not call them more often than needed.

### Predicting the number of V-cycles
By default, **solve_v_cycle()** calculates the residual after every four V-cycles. If a
program solves many similar problems, such as at each step of a simulation, then it can
avoid most of these calculations, and any unnecessary V-cycles, by using the
**tgmg_predict** class:
```C++
    tgmg_predict tp;
    for(int k=0;k<steps;k++) {

        // Update the source term here

        mg.solve_v_cycle(tp);
    }
```
This keeps a prediction of how many V-cycles are needed. The solver does this many, and
then calculates the residual. If it is less than **acc**, then the prediction is reduced
slightly, so that after several solves the solver tries using one less. If not, then the
solver does one more V-cycle, then two more, and so on, calculating the residual each time,
and the prediction is increased by the same number. After reaching the tolerance, it does
one extra V-cycle to improve the accuracy.

The prediction can be adjusted by giving arguments to the constructor, which are (in order):

- **mult** and **decay**, which control how quickly the prediction is reduced. After a
  successful prediction of k V-cycles, it is reduced by (1/**mult**+k/**decay**). The
  default values are 16 and 32. With smaller values it adapts more quickly to a change, but
  it is more often wrong.
- **max_iters**, the prediction at which to give up, which is 2,048 by default.
- **init_iters**, the first prediction, which is 8 by default.
- **extra_iters**, the number of extra V-cycles. This can also be given as the only
  argument.

The **avg_iters()** function returns the average number of V-cycles for each solve since the
last time it was called. By default this does not include the extra V-cycles, so call
**avg_iters(true)** to include them. If a program solves several types of linear system, then
use a separate **tgmg_predict** object for each one. The example
[**predict_test**](examples/README.md#predicting-the-number-of-v-cycles) shows how the
prediction changes, and measures the time that it saves.

### Full multigrid and W-cycles
There are two alternatives to V-cycles:

- **Full multigrid** starts on the coarsest grid, and moves to successively finer grids,
  with a V-cycle on each one [2]. The **solve_full_multigrid()** function repeats this until
  the tolerance is reached. The **fmg_pre()** function does it once. If this starts from
  zero, then the solution is almost as accurate as the finite-difference approximation,
  whatever the size of the grid.
- **W-cycles** visit the coarse grids more often than V-cycles. To use them, call
  **use_w_cycle()**. All of the functions that would use V-cycles then use W-cycles, until
  **use_w_cycle(false)** is called.

For simple problems these are not usually faster than V-cycles, particularly if there is
already a good starting point. If the matrix has coefficients that vary by a factor of
between 3 and 30, then full multigrid was 1.7 to 3.4 times as fast in the
[**cycle_test**](examples/README.md#full-multigrid-and-w-cycles) example. W-cycles converge
in fewer iterations, but the very coarse grids cannot make good use of threads, and so each
one can take several times as long as a V-cycle. Full multigrid relies on the solutions
from the coarse grids being accurate, and so on grids that are larger than about
500 &times; 500, do not store their matrices in single precision.

The library also has the functions **solve_jacobi()**, **solve_gauss_seidel()**, and
**solve_sor()**, which do not use the coarse grids. They are much slower, and are only
provided for testing and for [comparison](examples/README.md#simpler-iterative-methods).

### Using single precision for the coarse grids
The matrices on the coarse grids are always stored, and on large grids the speed
of a V-cycle can be limited by the time to read them from memory. They can be
stored in single precision, by giving the data types to the **tgmg** class:
```C++
    tgmg<poisson,double,float> mg(p,p.b,p.z);
```
The coarse grids only provide corrections, and the residual on the original grid is still
calculated in double precision, so this does not change the solution that the V-cycles
converge to. For the **poisson_fd** class on a 4097 &times; 4097 grid, each V-cycle was
about 1.2 times as fast on the computers that were tested. There is little difference on
small grids.

However, the V-cycles can converge slowly or diverge if the problem is too large or too
difficult for single precision. The smallest eigenvalues of the matrix, relative to its
entries, are proportional to one over the number of grid points, and the coarse grids cannot
represent these if they are similar to the rounding error. As a guide, use double
precision if the number of grid points, multiplied by the ratio of the largest to the
smallest coefficient, is more than about 10<sup>7</sup>. For example, for the Poisson
equation the number of digits per V-cycle was unchanged on a 2049 &times; 2049 grid, but it
fell from 1.0 to 0.8 on a 4097 &times; 4097 grid, and the V-cycles diverged on an
8193 &times; 8193 grid. With a coefficient that was 1,000 times larger in some regions, and
an [exact solution on the coarsest grid](#solving-exactly-on-the-coarsest-grid), they
diverged on a 1025 &times; 1025 grid, but converged in double precision. The effect depends
on how the matrix entries are rounded, and so it can be hidden if they are simple numbers.

This is not the same as storing the original matrix in single precision, such as
with **tgmg_matrix&lt;double,float&gt;**. That changes the linear system that is
being solved, and the effect of the rounding becomes larger as the grid is refined.
It should only be done if the V-cycle is used as a preconditioner, as described in
the next section.

### Using a V-cycle as a preconditioner
If V-cycles converge slowly for a problem, then it is often better to use a single
V-cycle as the preconditioner in an iterative method, such as the conjugate gradient
method. After calling **setup()**, this is done with
```C++
    mg.precondition(in,out);
```
where **in** and **out** are arrays containing the source term and the approximate
solution, which must not overlap. The V-cycle starts from zero, and it is symmetric by
default, as required for the conjugate gradient method. There are optional arguments after
these for the number of Gauss–Seidel sweeps, and for whether the V-cycle is symmetric.

The rest of the iterative method can use the **mul_a** and **a_cc** functions in the problem
class to multiply by the matrix. Since **mul_a** uses the array that **z** points to, set
this pointer to the array to be multiplied first, as in
[**mpcg_fem.cc**](examples/mpcg_fem.cc). The **precondition** function changes the pointer
**z** in the problem class while it is running, and then restores it, so this pointer must
not be declared as **const**.

Iterative methods often update the residual instead of calculating it from the solution.
The updated residual can keep decreasing after the true one has reached the [limit from
rounding error](#when-to-stop), so calculate b-Az at the end to check the accuracy. If the
solver uses the original matrix, then this can be done with **relative_residual()**, which
uses the arrays that the solver was created with. If it uses a single-precision copy, as
described next, then the function gives the residual for the copy.

The preconditioner does not have to be exact, and so it can use a single-precision
copy of the matrix without affecting the accuracy of the solution. This is done with
the **tgmg_copy** class. For example, if **poisson** is the original problem class,
then use
```C++
    poisson p(m,n);
    tgmg_copy<poisson,float> pc(p);
    tgmg<tgmg_copy<poisson,float> > mg(pc,pc.b,pc.z);
    mg.setup();
    mg.precondition(in,out);
```
The iterative method should still use **p** to multiply by the matrix in double
precision. The copy is updated each time that **setup()** is called. If the original
problem class does not use one of the base classes, then add the data type for the
source and solution as a third argument, *e.g.* **tgmg_copy&lt;poisson,float,double&gt;**.
For a custom matrix type, use a single-precision version of it that can be constructed
from the original, such as the **matf** type in [**vec_mat.hh**](examples/vec_mat.hh).
This is not available for **std::complex**, since C++ does not define the product of
single- and double-precision complex numbers.

This is worthwhile if the matrix entries are stored in memory, or are expensive to
compute. If the problem is within the
[limit](#using-single-precision-for-the-coarse-grids) for single precision, then it has
little effect on the number of iterations: the largest change in the problems that were
tested was from 175 to 186. For a **tgmg_matrix** with nine entries per row on a
2049 &times; 2049 grid, the V-cycles were about 1.4 times as fast as when using it
directly, and with two by two blocks they were about 1.7 times as fast. There is less
benefit on small grids. For the simple entries in the **poisson_fd** class there
was little difference in speed, and so it is better to use the original problem class,
which needs less memory. The program
[**mpcg_test**](examples/README.md#preconditioned-conjugate-gradient-method) is an
example.

## Grid sizes and threads
TGMG creates a hierarchy of coarser grids. Each one is made from the previous one
by keeping every other grid point in each direction, along with the end points if
the grid is not periodic. For non-periodic grids, using problem dimensions of
2<sup>k</sup>+1 gives a convenient implementation [1], since every grid in the
hierarchy has an odd number of points, so that the points that are kept are evenly
spaced. For periodic grids, dimensions of 2<sup>k</sup> have the same property.

TGMG can also coarsen grids of any other size. The last cell on the coarser grid
is then narrower than the others, and the interpolation accounts for this by
using the positions of the grid points. A very narrow cell would slow down the
convergence, and therefore if its width would be less than 0.3 times that of the
others, it is merged into the neighboring cell. This threshold is set by
**tgmg_merge_threshold** in **src/tgmg_config.hh**. With this approach, the number
of V-cycles needed for a smooth problem is almost the same for all grid sizes. The
[**size_test**](examples/README.md#grid-sizes) example compares a range of sizes.

The **setup()** function measures the speed of each operation, to choose the
number of threads to use on each grid. Once a grid is too small, it is no longer
advantageous to use threads, and the library switches to single-threaded
operation. The library only ever uses one thread or the maximum number, since
switching between other numbers of threads can be slow. By default, the solution is
exactly the same for any number of threads.

By default, OpenMP uses every hardware thread of the computer. If other programs
are running at the same time, then even one of them can slow down all of the
threads, and TGMG may choose to only use a single thread. To avoid this, leave
some hardware threads free by setting the OMP_NUM_THREADS environment variable.
The number of physical cores is usually a good choice.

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
V-cycles diverge when the coarsest grid is 33 &times; 33, but each one reduces
the error by a factor of about eight when it is 129 &times; 129. If k&sup2; is
very close to an eigenvalue of -&nabla;&sup2;, then the V-cycles may not
converge for any practical limit. Using the V-cycles as a preconditioner usually
avoids this problem, as shown by the program
[**helm_test**](examples/README.md#helmholtz-equation). The factorization
becomes expensive on large grids: doubling the number of points in each
direction makes it take roughly ten to twenty times longer.

The exact solution also helps if the matrix has coefficients that are much larger in some
small regions, since the very coarse grids cannot represent these regions. As a test,
a finite-element problem on a 513 &times; 513 grid was solved on the unit square, using a
V-cycle as a [preconditioner](#using-a-v-cycle-as-a-preconditioner) for the conjugate
gradient method. The coefficient was 10<sup>4</sup> times larger inside 30 circles with
radius 0.045, in random positions. With the default of 5 &times; 5 points on the
coarsest grid it took 137 iterations on average. An exact solution with 65 &times; 65
points reduced this to 48. It only makes a large difference if the coarsest grid has
several points across each region: there was little improvement with 17 &times; 17 points.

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
program [**direct_test**](tests/direct_test.cc) contains examples of this.

## Examples
The **examples** directory contains programs that solve the Poisson equation using
finite differences and finite elements, equations with a spatially varying
coefficient, the Helmholtz equation, and the equations of linear elasticity. There
are also examples of using different boundary conditions, predicting the number of
V-cycles, solving for several source terms at once, and using extended precision, and
comparisons with W-cycles and simpler iterative methods. They are described in the [README
file for the examples](examples/README.md), which starts with a detailed walkthrough of one
of them.

## Applications of the library
This library has been developed by Chris Rycroft with feedback from the
Rycroft group and collaborators, and it has been used in a number of scientific
projects and publications.

It has been used in a sequence of papers that study bulk metallic glasses
[3,4,5], a new type of alloy under consideration for a variety of technological
applications. It has been used in the incompressible reference map technique [6],
a new numerical method for fluid–structure interaction. It has also been used
to enforce incompressibility constraints in models of porous media flow [7,8].

## Contact
For questions about the code, contact [Chris
Rycroft](https://people.math.wisc.edu/~chr/).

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

3. Chris H. Rycroft, Yi Sui, and Eran Bouchbinder, *An Eulerian projection
   method for quasi-static elastoplasticity*, J. Comput. Phys. **300**,
   136–166 (2015).
   [doi:10.1016/j.jcp.2015.06.046](https://doi.org/10.1016/j.jcp.2015.06.046)

4. Manish Vasoya, Chris H. Rycroft, and Eran Bouchbinder, *Notch fracture
toughness of glasses: Rate, age and geometry dependence*, Phys. Rev. Applied
**6**, 024008 (2016).
[doi:10.1103/PhysRevApplied.6.024008](https://doi.org/10.1103/PhysRevApplied.6.024008)

5. Adam R. Hinkle, Chris H. Rycroft, Michael D. Shields, and Michael L. Falk,
   *Coarse graining atomistic simulations of plastically deforming amorphous
   solids*, Phys. Rev. E. **95**, 053001 (2017).
   [doi:10.1103/PhysRevE.95.053001](https://doi.org/10.1103/PhysRevE.95.053001)

6. Chris H. Rycroft, Chen-Hung Wu, Yue Yu, and Ken Kamrin, *Reference map
   technique for incompressible fluid–structure interaction*, J. Fluid Mech.
   **898**, A9 (2020).
   [doi:10.1017/jfm.2020.353](https://doi.org/10.1017/jfm.2020.353)

7. Nicholas J. Derr, David C. Fronk, Christoph A. Weber, Amala Mahadevan, Chris
H. Rycroft, and L. Mahadevan, *Flow-driven branching in a frangible porous
medium*, Phys. Rev. Lett. **125**, 158002 (2020).
[doi:10.1103/PhysRevLett.125.158002](https://doi.org/10.1103/PhysRevLett.125.158002)

8. Christoph A. Weber, Chris H. Rycroft, and L. Mahadevan, *Differential
activity-driven instabilities in biphasic active matter*, Phys. Rev. Lett.
**120**, 248003 (2018).
[doi:10.1103/PhysRevLett.120.248003](https://doi.org/10.1103/PhysRevLett.120.248003)

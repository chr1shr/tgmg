# TGMG examples
This directory contains examples of using the [TGMG library](../README.md). To
compile them, follow the [instructions in the main README
file](../README.md#compiling-the-examples-and-tests). The programs are placed in
the **bin** directory.

|Program|Description|Problem class|
|-------|-----------|-------------|
|[**pfd_test**](#finite-difference-example)|Poisson equation, using finite differences|**poisson_fd**|
|[**pfd_time**](#timing-test)|Timing test for the Poisson equation|**poisson_fd**|
|[**pfem_test**](#finite-element-example)|Poisson equation, using finite elements|**poisson_fem**|
|[**mat_test**](#filling-in-a-matrix)|Spatially varying coefficient, by filling in a matrix|**tgmg_matrix**|
|[**vpfem_test**](#spatially-varying-coefficient)|Spatially varying coefficient, using a complete problem class|**vpoiss_fem**|
|[**mpcg_test**](#preconditioned-conjugate-gradient-method)|Conjugate gradient method, using multigrid as a preconditioner|**vpoiss_fem**|
|[**pfem_sym**](#symmetry-of-the-v-cycle)|Test that a V-cycle is a symmetric operation|**vpoiss_fem**|
|[**helm_test**](#helmholtz-equation)|Helmholtz equation, using complex numbers|**helmholtz**|

## Finite-difference example
The program [**pfd_test**](pfd_test.cc) demonstrates using the library to solve
the Poisson equation &nabla;&sup2;u=f on a two-dimensional domain [-1,1]&sup2;
with zero Dirichlet boundary conditions on all sides. The solution is
discretized on a 1025 &times; 1025 grid, and the Poisson equation is discretized
using the standard [five-point centered-finite difference
stencil](https://en.wikipedia.org/wiki/Discrete_Laplace_operator) for the
Laplacian. The corresponding linear system Az=b is specified in the
[**poisson_fd**](poisson_fd.hh) class. Unlike in the [quick
start](../README.md#quick-start) example, the grid includes the points on the
boundary.

The first part of the program creates a **poisson_fd** class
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
    // Create the multigrid solver
    tgmg<poisson_fd,double,double> mg(pfd,pfd.b,pfd.z);
```
TGMG has four different levels of messages, which are controlled by the
**verbose** class member. They are: (0) silent operation, (1) the hierarchy of
grids, plus a message if a solution does not converge, (2) in addition, a summary of
the convergence for each solution, (3) in addition, the residual after every few
V-cycles. In this example, the level is set to three. In addition, a call to the
**setup()** function is made, which calculates the linear systems on the coarser
grids:
```C++
    // Set the verbosity to maximum, and set up the multigrid hierarchy
    mg.verbose=3;
    mg.setup();
```
The source term is then initialized as a Gaussian, and the solution array is
set to zero, after which the linear system is solved using multigrid V-cycles:
```C++
    // Set up the solution and source arrays
    mg.clear_z();
    pfd.gaussian_source_term(0.3,0.7,0.25,1);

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
# Grid level  1 : (257,257) [odd,odd] {8,8,1,1}
# Grid level  2 : (129,129) [odd,odd] {1,1,1,1}
# Grid level  3 : (65,65) [odd,odd] {1,1,1,1}
# Grid level  4 : (33,33) [odd,odd] {1,1,1,1}
# Grid level  5 : (17,17) [odd,odd] {1,1,1,1}
# Grid level  6 : (9,9) [odd,odd] {1,1,1,1}
# Grid level  7 : (5,5) [odd,odd] {1,-,1,1}
Iteration 4, residual 5.18612e-10
Iteration 8, residual 1.95001e-18
8 iters, res 0.0468185->1.95001e-18, 2.04755 digits per iter
```
The first few lines describe the hierarchy of [coarser
grids](../README.md#grid-sizes-and-threads) that TGMG has created. The numbers in
the curly brackets are the numbers of threads that TGMG has chosen for the different
operations on that grid. They correspond to (1) Gauss–Seidel sweeps, (2)
restriction, (3) interpolation, and (4) clearing arrays. In a V-cycle, each sweep is
combined with the restriction after it or the interpolation before it, using the
first number of threads. The second and third numbers are for when these are done on
their own.

The library then prints out the square residual per grid point as the
iterations progress. After eight iterations the error threshold has been
reached, and the library prints a message about the overall reduction in
the residual. The code estimates the number of digits of accuracy gained per
iteration, but this is only approximate since once the algorithm converges, the
residual may be dominated by rounding error.

The images below show the source term (left) and the solution (right).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://people.math.wisc.edu/~chr/tgmg/img/pfdt_dark.png">
  <img alt="Plots of a Gaussian source term (left) and the solution to the Poisson equation (right)" src="https://people.math.wisc.edu/~chr/tgmg/img/pfdt.png">
</picture>

## Timing test
The program [**pfd_time**](pfd_time.cc) measures the time for the TGMG library
to solve the **poisson_fd** problem 500 times, using Gaussian source terms that
slowly change for each test case. The matrices on the coarse grids are [stored in
single precision](../README.md#using-single-precision-for-the-coarse-grids). On a
1025 &times; 1025 grid, using eight threads on a laptop with an Apple M1 Max chip,
the code takes 18 ms per solution, with an average of six V-cycles per solve.

## Finite-element example
The program [**pfem_test**](pfem_test.cc) demonstrates solving a Poisson
equation using a finite-element discretization based on bilinear elements. It
makes use of the [**poisson_fem**](poisson_fem.hh) problem class.

## Filling in a matrix
The program [**mat_test**](mat_test.cc) solves the equation
-&nabla;&middot;(c&nabla;u)=f by [filling in a
**tgmg_matrix**](../README.md#filling-in-a-matrix). The coefficient c is ten
times larger inside a circle.

## Spatially varying coefficient
The program [**vpfem_test**](vpfem_test.cc) solves the equation
-&nabla;&middot;(c&nabla;u)=f where c is a spatially-varying field, using the
[**vpoiss_fem**](vpoiss_fem.hh) problem class. Equations like this occur in many
physical problems, such as when simulating fluids with varying density [1,2,3],
or simulating porous media flow with varying permeability [4].

## Preconditioned conjugate gradient method
If the coefficient c in the previous example has large variations in size over
the domain, then V-cycles become inefficient. The program
[**mpcg_test**](mpcg_test.cc) uses TGMG as a component in the multigrid
preconditioned conjugate gradient algorithm [5], which gives better convergence.

## Symmetry of the V-cycle
To use a V-cycle as a preconditioner for the conjugate gradient method, it must
be a symmetric linear operation. The program [**pfem_sym**](pfem_sym.cc) tests
this, by applying a symmetric V-cycle to a source term at each grid point in
turn. It prints any pairs of values that should match but do not, and so if the
V-cycle is symmetric then it only prints information about the hierarchy of
grids.

## Helmholtz equation
The program [**helm_test**](helm_test.cc) solves the Helmholtz equation
&nabla;&sup2;u+k&sup2;u=f, using the [**helmholtz**](helmholtz.hh) class.
V-cycles do not usually converge for this equation, since the linear system is
indefinite. Instead, it is solved with the Bi-CGSTAB method, using a V-cycle as
the preconditioner. This is an example of a problem with complex numbers. The
program uses two different preconditioners:

- The first is a shifted Laplacian, where k&sup2; is multiplied by the imaginary
  unit. V-cycles converge for this modified equation, and Bi-CGSTAB takes about
  100 iterations.
- The second is only used if LAPACK is available. It uses the original equation,
  with an [exact solve on the coarsest
  grid](../README.md#solving-exactly-on-the-coarsest-grid), and takes about 10
  iterations. For larger values of k, the coarsest grid needs more points. For
  example, with k=40 on the unit square, a limit of 4,300 points works well.

## Bibliography
1. Mark Sussman, Ann S. Almgren, John B. Bell, Phillip Colella, Louis H.
   Howell, and Michael L. Welcome, *An adaptive level set approach for
   incompressible two-phase flows*, J. Comput. Phys. **148**, 81–124 (1999).
   [doi:10.1006/jcph.1998.6106](https://doi.org/10.1006/jcph.1998.6106)

2. Jiun-Der Yu, Shinri Sakai, and James A. Sethian, *A coupled level set
   projection method applied to ink jet simulation*, Interface Free Bound.
   **5**, 459–482 (2003).
   [doi:10.4171/IFB/87](https://doi.org/10.4171/IFB/87)

3. Chris H. Rycroft, Chen-Hung Wu, Yue Yu, and Ken Kamrin, *Reference map
   technique for incompressible fluid–structure interaction*, J. Fluid Mech.
   **898**, A9 (2020).
   [doi:10.1017/jfm.2020.353](https://doi.org/10.1017/jfm.2020.353)

4. Nicholas J. Derr, David C. Fronk, Christoph A. Weber, Amala Mahadevan, Chris
H. Rycroft, and L. Mahadevan, *Flow-driven branching in a frangible porous
medium*, Phys. Rev. Lett. **125**, 158002 (2020).
[doi:10.1103/PhysRevLett.125.158002](https://doi.org/10.1103/PhysRevLett.125.158002)

5. O. Tatebe, *The multigrid preconditioned conjugate gradient method*, in 6th
Copper Mountain Conference on Multigrid Methods, Copper Mountain, CO, April 4–9,
1993. [NASA Technical Reports Server
19940017009](https://ntrs.nasa.gov/search.jsp?R=19940017009)

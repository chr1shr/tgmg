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
|[**bc_test**](#boundary-conditions)|Poisson equation, with different types of boundary condition|**tgmg_matrix**|
|[**predict_test**](#predicting-the-number-of-v-cycles)|Sequence of similar problems, predicting the number of V-cycles|**poisson_fd**|
|[**iter_test**](#simpler-iterative-methods)|Comparison with the Jacobi, Gauss–Seidel, and SOR methods|**poisson** (in the program)|
|[**cycle_test**](#full-multigrid-and-w-cycles)|Comparison of V-cycles, W-cycles, and full multigrid|**tgmg_matrix**, **poisson_fd**|
|[**size_test**](#grid-sizes)|Poisson equation, on a range of grid sizes|**poisson_fd**, **poisson_fem**|
|[**mat_test**](#filling-in-a-matrix)|Spatially varying coefficient, by filling in a matrix|**tgmg_matrix**|
|[**vpfem_test**](#spatially-varying-coefficient)|Spatially varying coefficient, using a complete problem class|**vpoiss_fem**|
|[**mpcg_test**](#preconditioned-conjugate-gradient-method)|Conjugate gradient method, using multigrid as a preconditioner|**vpoiss_fem**|
|[**pfem_sym**](#symmetry-of-the-v-cycle)|Test that a V-cycle is a symmetric operation|**vpoiss_fem**|
|[**helm_test**](#helmholtz-equation)|Helmholtz equation, using complex numbers|**helmholtz**|
|[**multi_test**](#several-source-terms)|Several source terms at once, using an array for the data type|**poisson** (in the program)|
|[**elas_test**](#linear-elasticity)|Linear elasticity, using vectors and matrices for the data types|**elasticity**|
|[**qd_test**](#extended-precision)|Poisson equation, using more precision than **double**|**poisson** (in the program)|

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
8 iters, res 0.0468185->1.95001e-18, 1.02377 digits per iter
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
iteration, using the square root of the square residual, since this is proportional
to the size of the error. This is only approximate since once the algorithm
converges, the residual may be dominated by rounding error.

The images below show the source term (left) and the solution (right).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://people.math.wisc.edu/~chr/tgmg/dark/pfdt.png">
  <img alt="Plots of a Gaussian source term (left) and the solution to the Poisson equation (right)" src="https://people.math.wisc.edu/~chr/tgmg/light/pfdt.png">
</picture>

## Timing test
The program [**pfd_time**](pfd_time.cc) measures the time for the TGMG library
to solve the **poisson_fd** problem 500 times, using Gaussian source terms that
slowly change for each test case. It [predicts the number of
V-cycles](#predicting-the-number-of-v-cycles) that are needed each time. The matrices
on the coarse grids are [stored in single
precision](../README.md#using-single-precision-for-the-coarse-grids). On a
1025 &times; 1025 grid, using eight threads on a laptop with an Apple M1 Max chip,
the code takes 18 ms per solution, with an average of seven V-cycles per solve.

## Finite-element example
The program [**pfem_test**](pfem_test.cc) demonstrates solving a Poisson
equation using a finite-element discretization based on bilinear elements. It
makes use of the [**poisson_fem**](poisson_fem.hh) problem class.

## Boundary conditions
Boundary conditions are included in the linear system by changing the matrix entries and
the source term at the edge of the grid. The way that this is done can have a large effect
on how quickly the V-cycles converge. The program [**bc_test**](bc_test.cc) solves
-&nabla;&sup2;u=f on the unit square, using a **tgmg_matrix**. With a grid spacing of h,
the diagonal entry is 4/h&sup2;, and the entries for the neighbors are -1/h&sup2;. The
program uses these types of boundary condition:

- **A known value g, at points that are not part of the grid.** Add g/h&sup2; to **b** at
  the grid point next to the boundary. If g is zero, then nothing needs to be done.
- **A known value g, at points that are part of the grid.** Set **a_cc** to be 4/h&sup2;,
  **b** to be 4g/h&sup2;, and the other entries to be zero.
- **A known normal derivative g.** Write the derivative in terms of the neighbors on each
  side of the boundary, and use this to remove the one that is outside the grid. The entry
  for the opposite neighbor is then -2/h&sup2;, and 2g/h is added to **b**. Multiply the
  whole equation by 1/2, or by 1/4 at a corner, since the grid cell is smaller there.
- **A Robin condition**, where the normal derivative plus &alpha;u is equal to g. This is
  the same as the previous case, with 2&alpha;/h added to **a_cc** before multiplying by
  1/2.

The program compares the solutions to an exact one, and prints the maximum error and the
number of digits of convergence per V-cycle:
```
Boundary              32 cells       64 cells       128 cells      256 cells
Value, not in grid   9.94e-05 1.07  2.49e-05 1.06  6.22e-06 1.05  1.55e-06 1.05
Value, in grid       9.94e-05 1.08  2.49e-05 1.08  6.22e-06 1.07  1.55e-06 1.07
Slope                8.09e-04 1.11  2.02e-04 1.12  5.06e-05 1.13  1.26e-05 1.14
Robin                5.91e-04 1.14  1.48e-04 1.15  3.70e-05 1.16  9.24e-06 1.16
One of each          4.45e-04 1.14  1.11e-04 1.17  2.78e-05 1.18  6.96e-06 1.18
```
The rest of the program shows what happens if the equations at the boundary are multiplied
by a different factor. This does not change the solution, but it changes how these
equations are combined with the others to make the coarse grids:

- If a grid point has a known value, then **a_cc** must not be much smaller than for the
  other points. If it is 0.4/h&sup2;, then each V-cycle only gains 0.18 digits, and the
  V-cycles diverge if it is 0.04/h&sup2; or if it is one. There is no problem if it is
  larger than 4/h&sup2;.
- The known values can also be moved to the source term in the equations for the neighbors,
  so that these grid points are not connected to any others. The V-cycles then converge
  well for any factor. This also makes the matrix symmetric.
- If the factor of 1/2 is not used for a known derivative or a Robin condition, then the
  number of digits per V-cycle falls from about 1.15 to about 0.3. With this factor, the
  matrix is also symmetric.

With the finite-element method, the equations at the boundary only contain contributions
from the elements inside the domain, so these factors are included automatically. If the
derivative is known on all sides, then the source term must [satisfy a
constraint](../README.md#singular-linear-systems).

## Predicting the number of V-cycles
The program [**predict_test**](predict_test.cc) solves the Poisson equation 400 times, with
a source term that moves by a different distance each time. Each solution is the starting
point for the next one. The program compares the default approach, which calculates the
residual after every four V-cycles, to doing this more often, and to using the
[**tgmg_predict**](../README.md#predicting-the-number-of-v-cycles) class. On a computer with
an Apple M4 Pro chip, using ten threads, some of the results are
```
Averages for each solution   V-cycles   Residuals   Time (ms)
Check every 1                5.22        5.22        9.52
Check every 4                6.73        1.68       11.42
Predict, mult=16, decay=32   5.29        1.16        8.91
```
The prediction needs almost the smallest possible number of V-cycles, and it takes 22% less
time than the default. The program also tries different values of **mult** and **decay**,
which only change the time by a few percent. If it is run as **predict_test list**, then it
prints the number of V-cycles for each solution, and the number that were needed.

## Simpler iterative methods
The program [**iter_test**](iter_test.cc) compares V-cycles to the Jacobi, Gauss–Seidel,
and successive over-relaxation (SOR) methods, which are described in these [lecture
notes](https://people.math.wisc.edu/~chr/am205/notes/iter_lecture.pdf). It first uses the
**solve_jacobi()**, **solve_gauss_seidel()**, and **solve_sor()** functions on a
65 &times; 65 grid. It then measures how many iterations are needed to reduce the error by a
factor of 10<sup>6</sup> on a sequence of grids, and compares this to the theory. These are
the results for one of the grids, using ten threads on an Apple M4 Pro chip:
```
Grid    Method        Iterations  Predicted   Time (ms)
 129^2  Jacobi        45847       45864       728
 129^2  Gauss-Seidel  22823       22932       428
 129^2  SOR           350         281         17.1
 129^2  V-cycles      4                       0.291
```
For an N by N grid, the number of iterations is proportional to N&sup2; for the Jacobi and
Gauss–Seidel methods, and to N for SOR with the best choice of its parameter. It does not
depend on the size of the grid for V-cycles.

## Full multigrid and W-cycles
The program [**cycle_test**](cycle_test.cc) compares V-cycles to [W-cycles and full
multigrid](../README.md#full-multigrid-and-w-cycles). The first part solves the equation
-&nabla;&middot;(c&nabla;u)=1 on a 1025 &times; 1025 grid, where the coefficient c is
larger inside several circles. It prints the digits of convergence per cycle, the time for
each cycle, and the digits per second. Full multigrid is followed by one V-cycle, as in the
**solve_full_multigrid()** function. On a computer with two Intel Xeon E5-2650L v4
processors, using 28 threads, the digits per second are

|Coefficient in the circles|V-cycles|W-cycles|Full multigrid|
|---|---|---|---|
|1|287|94|350|
|10|54|33|114|
|100|6.6|23|29|
|1000|0.4|9.4|2.4|

There is little to gain for the Poisson equation, but if the coefficient varies by a
moderate amount then full multigrid is around twice as fast. For larger variations, the
[preconditioned conjugate gradient method](#preconditioned-conjugate-gradient-method) is
better than all of these.

The second part solves the Poisson equation starting from zero, and prints the error
divided by the error that is due to the grid spacing. After using full multigrid once this
is 2.6, and after one more V-cycle it is 1.13, for all sizes of grid. V-cycles on their own
need between three and five to reach the same accuracy, and more as the grid becomes finer.

## Grid sizes
Many multigrid codes require grid sizes that are related to powers of two, but TGMG
can use [any size](../README.md#grid-sizes-and-threads). The program
[**size_test**](size_test.cc) shows this by solving the Poisson equation on square
grids with a range of sizes. It uses the **poisson_fd** class with a fixed value on the
boundary, and the **poisson_fem** class with either zero slope at the boundary, or
periodic boundaries. It prints the average number of digits of convergence per
V-cycle, for reducing the residual by a factor of 10<sup>8</sup>:
```
       Digits of convergence per V-cycle
 Size  Fixed value  Zero slope  Periodic
  128     1.025        1.176      1.179
  129     1.027        1.177      1.158
  130     1.024        1.175      1.152
  131     1.030        1.171      1.150
  132     1.033        1.155      1.165
  133     1.034        1.173      1.110
  134     1.037        1.084      1.106
```
The first and last sizes can be given as command line arguments. For all sizes from 128
to 257, the ranges are 1.01 to 1.04 with a fixed value, 0.95 to 1.18 with zero slope, and
1.08 to 1.19 with periodic boundaries. The slowest case is a size of 236 with zero slope,
where the last cell is between 0.34 and 0.75 times as wide as the others on all of the
coarser grids.

There is usually no need to change the size of a problem. If there is a choice, then a
good one is a multiple of 16 for periodic boundaries, or one more than this if the
boundary points are part of the grid. The first few grids are then evenly spaced, and with
the finite-element class these sizes all gain at least 1.14 digits per V-cycle, which is as
good as the powers of two.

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
preconditioned conjugate gradient algorithm [5], which gives better convergence. The
V-cycles use a [single-precision copy of the
matrix](../README.md#using-a-v-cycle-as-a-preconditioner), which makes them faster
without affecting the accuracy of the solution.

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

## Several source terms
The program [**multi_test**](multi_test.cc) solves the Poisson equation for eight
different source terms. Since the matrix is the same each time, all of the
solutions can be found together. The source term and solution use the
[**multi_vec**](multi_vec.hh) data type, which contains one number for each system,
and the matrix entries are still of type **double**:
```C++
template<class V>
struct poisson : public tgmg_five_point<poisson<V>,V,double> {
```
The V-cycles stop when the mean square residual, summed over all of the systems, is
below the threshold. The program also solves the systems one at a time to compare the
speed. Solving them together is faster because the processor can work on several
systems with a single instruction, and the matrices on the coarse grids are only read
from memory once. The gain depends on the computer: it was about three times as fast on
a laptop with an Apple M1 Max chip using eight threads, and about 1.4 times as fast on a
computer with two Intel Xeon E5-2650L v4 processors using 28 threads.

## Linear elasticity
The program [**elas_test**](elas_test.cc) solves the equations of linear elasticity
for the displacement, using the [**elasticity**](elasticity.hh) class. There are two
unknowns at each grid point, and so the source term and solution use a **vec** data
type with two components, and the matrix entries use a two by two **mat** data type.
Both are defined in [**vec_mat.hh**](vec_mat.hh). For an isotropic material with
Lam&eacute; parameters &lambda; and &mu;, the displacement (u,v) satisfies

(&lambda;+2&mu;)u<sub>xx</sub> + &mu;u<sub>yy</sub> + (&lambda;+&mu;)v<sub>xy</sub>
= -f,<br>
&mu;v<sub>xx</sub> + (&lambda;+2&mu;)v<sub>yy</sub> + (&lambda;+&mu;)u<sub>xy</sub>
= -g,

where (f,g) is the force per unit volume. The class uses a staggered grid, where the
stress is held at the centers of the cells between the grid points [6]. Given an
initial stress that is not in equilibrium, there are three steps:
```C++
    el.set_source();        // Set (f,g) to be the divergence of the stress
    mg.solve_v_cycle();     // Solve for the displacement
    el.update_stress();     // Add the stress due to the displacement
```
The total stress is then in equilibrium, up to the accuracy of the discretization.
This is similar to how the projection method for an incompressible fluid finds a
pressure that makes the velocity divergence-free, and it is the basis of a method for
simulating elastoplastic materials [6].

In the program, a small circular region tries to change its shape by a shear strain
&epsilon;, but is held in place by the material around it. Eshelby [7] showed that
the stress in the region is uniform if the surrounding material is infinite. For this
case the shear stress is -&mu;&epsilon;/(2-2&nu;), where &nu; is Poisson's ratio. The
program prints this next to the computed value, which differs by about one percent,
mainly because the material has a finite size. The displacement and shear stress are
saved to the files **sol.u**, **sol.v**, and **sol.sxy**, and can be plotted in
Gnuplot with
```
plot [-1:1] [-1:1] 'sol.sxy' matrix binary with image
```
Solving for the displacement takes more V-cycles than the Poisson equation, and the
number increases as the material becomes incompressible. V-cycles converge well for a
Poisson's ratio up to about 0.4, but are slow above 0.45.

## Extended precision
The program [**qd_test**](qd_test.cc) uses the **dd_real** and **qd_real** data types
from the [QD library](https://www.davidhbailey.com/dhbsoftware/) [8], which have
approximately 32 and 64 digits of precision. It is only built if the **qd_lflags**
variable is set in the [configuration
file](../README.md#compiling-the-examples-and-tests).

The program solves the Poisson equation on a sequence of grids, and uses [Richardson
extrapolation](https://en.wikipedia.org/wiki/Richardson_extrapolation) to improve the
accuracy of the solution at the center of the domain. It calculates the exact solution
there from a series, and prints the errors. These are the results for some of the grids:
```
         Error without  Error with extrapolation
  Grid   extrapolation  double    dd_real   qd_real
  8^2  6.3e-04        6.3e-04   6.3e-04   6.3e-04
 16^2  1.6e-04        7.6e-12   7.6e-12   7.6e-12
 32^2  3.9e-05        5.0e-15   1.7e-20   1.7e-20
 64^2  9.8e-06        1.6e-14   2.2e-29   2.4e-29
128^2  2.4e-06        3.9e-15   8.2e-31   1.7e-39
256^2  6.1e-07        6.4e-15   1.2e-30   2.6e-51
512^2  1.5e-07        1.5e-13   8.0e-30   6.9e-63
```
Without extrapolation, the error is caused by the grid spacing, and using more digits
would not help. With extrapolation, the errors for **double** and **dd_real** stop
decreasing once they reach the precision of the data type. With **qd_real**, the first 60
digits of the final value are correct:
```
qd_real  5.1808046815173394854132270773228492914292335614008576881572867715e-02
exact    5.1808046815173394854132270773228492914292335614008576881572874634e-02
```
The program takes around 20 seconds on a laptop with an Apple M1 Max chip.

The compiler option **-ffast-math** should not be used with the QD library, since its
algorithms rely on the exact rounding of each operation.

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

6. Chris H. Rycroft, Yi Sui, and Eran Bouchbinder, *An Eulerian projection
   method for quasi-static elastoplasticity*, J. Comput. Phys. **300**,
   136–166 (2015).
   [doi:10.1016/j.jcp.2015.06.046](https://doi.org/10.1016/j.jcp.2015.06.046)

7. J. D. Eshelby, *The determination of the elastic field of an ellipsoidal
   inclusion, and related problems*, Proc. R. Soc. Lond. A **241**, 376–396
   (1957). [doi:10.1098/rspa.1957.0133](https://doi.org/10.1098/rspa.1957.0133)

8. Yozo Hida, Xiaoye S. Li, and David H. Bailey, *Algorithms for quad-double
   precision floating point arithmetic*, in Proceedings of the 15th IEEE Symposium
   on Computer Arithmetic, 155–162 (2001).
   [doi:10.1109/ARITH.2001.930115](https://doi.org/10.1109/ARITH.2001.930115)

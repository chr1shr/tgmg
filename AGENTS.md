# TGMG: a guide for AI agents
TGMG is a header-only C++ library that solves linear systems on two-dimensional
rectangular grids using geometric multigrid. This file has the main points for using it
correctly, and for working on the library itself. The [README](README.md) has the full
documentation, and there are [worked examples](examples/README.md). Read the sections that
are linked here before using a feature for the first time.

## Using TGMG in a project

### Is it suitable?
- The grid must be an m by n rectangle. Each equation can only involve a grid point and
  its 3 by 3 square of neighbors. Each direction can be periodic or not.
- It works well for elliptic equations, such as the Poisson equation and linear elasticity.
  The matrix can be positive or negative definite.
- It is not for three dimensions, wider stencils, unstructured grids, or MPI.

### A complete program
This solves -&nabla;&sup2;u=f on the unit square with u=0 on the boundary, and compares
the result to an exact solution. Use it as a starting point.
```C++
#include <cmath>
#include <cstdio>
#include "tgmg.cc"
#include "tgmg_debug.cc"

// Problem class with the matrix entries. The grid only has the interior points.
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
    const double pi=3.14159265358979323846;
    for(int m=31;m<=255;m=2*m+1) {
        const int n=m;
        poisson p(m,n);
        tgmg<poisson> mg(p,p.b,p.z);
        mg.verbose=2;
        mg.setup();

        // Check the problem class. This is only needed during development, and it
        // clears the solution.
        if(!mg.check_consistent()) return 1;

        // Set the source term, and solve
        for(int j=0;j<n;j++) for(int i=0;i<m;i++)
            p.b[i+m*j]=2*pi*pi*sin(pi*(i+1.)/(m+1))*sin(pi*(j+1.)/(n+1));
        if(!mg.solve_v_cycle()) {puts("Did not converge");return 1;}

        // Find the maximum error, which should fall by a factor of four each time
        double e=0;
        for(int j=0;j<n;j++) for(int i=0;i<m;i++)
            e=fmax(e,fabs(p.z[i+m*j]-sin(pi*(i+1.)/(m+1))*sin(pi*(j+1.)/(n+1))));
        printf("%d by %d grid, maximum error %g\n",m,n,e);
    }
}
```
To compile it, first create **tgmg.cc**, which is not stored in the repository. The Perl
script writes it to the library's **src** directory:
```Shell
perl /path/to/tgmg/src/tgmg_compile.pl
g++ -fopenmp -O3 -march=native -I/path/to/tgmg/src -o program program.cc
```
On a Mac, use GCC, since the default compiler does not support OpenMP, although the library
also works without it. The output is explained in the [first
example](examples/README.md#finite-difference-example).

### Specifying the matrix
There are [three ways](README.md#specifying-a-linear-system) to do this:

1. Derive a class from **tgmg_five_point** or **tgmg_nine_point**, as above, if the
   entries come from a simple formula.
2. Fill in a **tgmg_matrix** if the entries are expensive to compute, or are assembled
   from elements. This is the simplest option if you are not sure.
3. Write a complete problem class if the matrix multiplication can be simplified.

The conventions are:

- Grid point (i,j) has index ij=i+m*j, with 0 &le; i &lt; m and 0 &le; j &lt; n.
- In names such as **a_dl**, the first letter is the row (d: j-1, c: j, u: j+1), and the
  second is the column (l: i-1, c: i, r: i+1). So **a_dc** is the neighbor below.
- An entry that refers to a point outside a non-periodic grid is ignored. This means that
  the solution is zero there. For any other boundary condition, follow the
  [example](examples/README.md#boundary-conditions), including how to scale the equations at
  the edge. A poor scaling does not change the solution, but the V-cycles can be several
  times less effective. If the grid includes points with known values, then using identity
  rows for them makes the V-cycles diverge, unless the matrix entries for their neighbors
  are of size one, or the known values are moved to the source term.
- The matrix and the source term must have the same sign and scaling. Decide between
  &nabla;&sup2;u and -&nabla;&sup2;u, and whether to multiply by the square of the grid
  spacing, and use the same choice for both.
- Vectors, complex numbers, and other [data types](README.md#data-types) can be used.

### Check these things
1. Call **check_consistent()** once for any new problem class. If **inv_cc**, **mul_a**, or
   **mul_a_rows** does not match the matrix entries, then the solver can converge to the
   wrong answer. If the matrix should be symmetric, also call **check_symmetric()**.
2. Compare to an exact solution on several grids, as above. Convergence of the V-cycles
   only shows that the linear system was solved, and not that it was the correct one.
3. Use the value returned by **solve_v_cycle()**, which is false if it did not converge.

### Common mistakes
- **Not calling setup() after changing the matrix.** The coarse grids are then out of
  date. It is not needed if only the source term changes.
- **Reading the residual as a norm.** The printed residual, **acc**, and **l2_error()** are
  all the mean *square* residual. The digits per iteration are for its square root, so if k
  V-cycles reduce it from r to s, they are log<sub>10</sub>(r/s)/(2k). To get the norm of
  b-Az relative to b, call **relative_residual()**.
- **Setting acc too small.** If it is below the rounding error, the solver does 4,000
  V-cycles before stopping. By default, **setup()** chooses a value that assumes the solution
  has a typical size of about one. If not, [set **acc**](README.md#when-to-stop).
- **Forgetting that the solver starts from the values in z.** This is useful for a sequence
  of similar problems. Otherwise, call **clear_z()** first.
- **Changing the pointers to the arrays.** The problem class, the solver, and the first
  coarse grid each have a copy. To apply a V-cycle to other arrays, use
  [**precondition()**](README.md#using-a-v-cycle-as-a-preconditioner).
- **Storing the original matrix in single precision.** This limits the accuracy, and is only
  safe for a preconditioner, using **tgmg_copy**.
- **Using single precision on the coarse grids for a large or difficult problem.** This is
  [an option](README.md#using-single-precision-for-the-coarse-grids) that makes V-cycles
  slightly faster on large grids. The V-cycles can converge slowly or diverge if the number of
  grid points, multiplied by the ratio of the largest to the smallest coefficient, is more
  than about 10<sup>7</sup>. The same limit applies to **tgmg_copy**. If in doubt, use double
  precision.
- **Using old object files.** The code is in the headers, so use the **-MMD** compiler flag.
- **Undefined symbols when linking.** Files that only include **tgmg.hh** need another file
  that includes **tgmg.cc** and explicitly instantiates the templates. See the end of
  [**elasticity.cc**](examples/elasticity.cc), or [**mpcg_fem.cc**](examples/mpcg_fem.cc) if
  using **tgmg_copy**. For a small project, include **tgmg.cc** everywhere.
- **Reading conv_rate when verbose is less than two.** This contains the digits per iteration
  of the last solve, but it is only correct if **verbose** is two or more.

### If the V-cycles converge slowly or diverge
Poisson problems gain about one digit per V-cycle. If a problem is much slower:

- Check the problem class first, using **check_consistent()** and a small grid.
- Check the [scaling of the equations](examples/README.md#boundary-conditions) at the
  boundary.
- If single precision is used anywhere, try double precision.
- If the coefficients vary by a factor of between 3 and 30, try **solve_full_multigrid()** in
  place of **solve_v_cycle()**. It takes the same arguments.
- If the coefficients vary by large factors, use a V-cycle as a
  [preconditioner](README.md#using-a-v-cycle-as-a-preconditioner) for the conjugate
  gradient method. The matrix must be symmetric. If it is not, use Bi-CGSTAB. Check the
  true residual b-Az at the end.
- If the problem has waves, strong advection, or small regions with much larger coefficients,
  [solve exactly on the coarsest grid](README.md#solving-exactly-on-the-coarsest-grid), which
  needs LAPACK. Try several limits, such as 1,100 and 4,300 points.
- If the solution is only defined up to a constant, such as with Neumann conditions on all
  sides, then the source term must [satisfy a constraint](README.md#singular-linear-systems).
- Make the grid spacings in x and y similar if possible, since this improves convergence.

### Speed
- Compile with **-O3 -march=native**. Judge changes by the digits of convergence per
  second of wall clock time, and not by the time or the number of V-cycles alone.
- Set OMP_NUM_THREADS to the number of physical cores, or fewer if other programs are running.
- Keep one **tgmg** object and reuse it, since the first call to **setup()** measures the
  speed of each operation to choose the number of threads.
- If many similar problems are solved, such as at each step of a simulation, then start from
  the previous solution, and [predict the number of
  V-cycles](README.md#predicting-the-number-of-v-cycles) by passing a **tgmg_predict** object
  to **solve_v_cycle()**. Keep a separate one for each type of linear system.
- Do not use **solve_jacobi()**, **solve_gauss_seidel()**, or **solve_sor()**, which are only
  for testing and [comparison](examples/README.md#simpler-iterative-methods).
- Any [grid size](examples/README.md#grid-sizes) works. If there is a choice, use a
  multiple of 16 in a periodic direction, and one more than this in one that is not, or one
  less if the boundary points are not part of the grid. Powers of two are not any better.

## Working on the library

### Layout
- **src** contains the library. **tgmg.in.cc** is the source for **tgmg.cc**. Never edit
  **tgmg.cc**, since it is overwritten by **tgmg_compile.pl**.
- **examples** and **tests** contain programs, which are built in **bin**.
- **config** contains templates for **config.mk**. Before using **make**, copy one to the
  *parent* directory of the repository, unless there is already a file there.

### Testing
Run **make** and then **make check** after any change to **src**, which takes a minute or
two. **op_test** compares every operation to dense matrices on hundreds of small grids, and
**direct_test** tests the exact solver. **debug_test** tests the checking functions, and so
it prints error messages deliberately. Add tests for new features.

Also check that:
- it compiles without warnings, and passes the tests, without OpenMP and LAPACK. To do this,
  run **make clean**, and then use **make** and **make check** with the extra arguments
  **cxx="g++ -Wno-unknown-pragmas" lp_lflags=** to replace the values in **config.mk**;
- results are exactly the same for any number of threads, apart from the locked sweeps
  when **gs_mode** is two or more. To calculate a sum, add up each row separately, and then
  add the rows in order, as in the **mds** function. Do not use an OpenMP reduction;
- code that only includes **tgmg.hh** still links. The examples only test this for the
  functions they use. Define new functions in **tgmg.in.cc**, since explicit instantiation
  may not provide the templates that inline functions call.

### Style and compatibility
- The code must compile with **-Wall -ansi -pedantic**, which is C++98. Do not use
  **auto**, **nullptr**, lambdas, or other newer features.
- Follow the existing style: four spaces, no spaces around operators, and Doxygen comments
  before each function and member.
- Custom data types can have operators that are not marked as **const**, so do not apply an
  operator to a **const V**. Do not require any operations that are not in the
  [list](README.md#data-types).
- Use either one thread or the maximum number in each parallel region, since changing the
  size of the thread team is much slower with some compilers.
- Describe new features in **README.md**, and update the other documentation if needed.
- Do not commit compiled programs, output files, or images.

### Performance
If the solver changes, compare to the previous version on the same computer using
**bin/pfd_time**. Alternate between the two, and take the best of several runs. Try several
types of processor if possible, since some changes were faster on one and slower on another.

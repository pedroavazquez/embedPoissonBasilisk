/**
# Two-dimensional embedded-boundary Poisson solve

This script solves a homogeneous Poisson problem for the scalar field
`phi` on a square two-dimensional domain containing an embedded circular
solid. The embedded geometry is built from a vertex level-set field and
converted to cell and face volume fractions (`cs`, `fs`) with
`fractions()`.

Boundary conditions prescribe `phi = 0` on the top, left, and right
domain boundaries, zero normal gradient on the bottom boundary, and
`phi = 1` on the embedded circular boundary. The right-hand side is zero,
so the solution corresponds to the Laplace problem around the embedded
solid.

The simulation runs for a short pseudo-time interval, repeatedly solves
the Poisson equation with embedded face metrics (`alpha = fm`), writes
`fields.dat` with `cs` and `phi`, and saves a rendered view of the final
solution to `phi.png`.
*/

#include "embed.h"
//#include "axi.h"
#include "navier-stokes/centered.h"
#include "poisson.h"
#include "timestep.h"
#include "run.h"
#include "view.h"

#define LEVEL 8
#define DTMAX 1e-3
#define TEND 5.e-3

scalar phi[], b[];

// Boundary conditions for the outer box and for the embedded solid.
phi[top] = dirichlet (0.0);
phi[left] = dirichlet (0.0);
phi[right] = dirichlet (0.0);
phi[bottom] = neumann (0.0);
phi[embed] = dirichlet ( 1.0) ;

int main()
{
    // Use a dimensionless unit box shifted so the circular solid is centered
    // at (x, y) = (0, 0), with only the upper part lying inside the domain.
    size (1. [0]); // dimensionless
    origin (-L0/2., 0.);
    init_grid ( 1 << LEVEL);

    // The run advances in pseudo-time only to trigger repeated events; the
    // field itself is obtained from the elliptic Poisson solve.
    DT = DTMAX;
    CFL = 0.5;

    // Enable third-order interpolation for boundary values of phi.
    phi.third = true;


    run();
}


event init (t = 0) {

    // Circle definition for the embedded solid. Negative values of phiV
    // are inside the solid and positive values are in the fluid.
    double xc = 0., yc = 0.;
    double Rc = 0.25;
    
    vertex scalar phiV[];
    foreach_vertex() {
      phiV[] = sq(x-xc) + sq(y-yc) - sq(Rc);
    }

    // Convert the vertex level-set into volume fractions: cs stores the
    // open-cell fraction and fs stores open-face fractions.
    fractions (phiV, cs, fs);  
#if TREE
    // Preserve a sharp embedded boundary under tree-grid refinement.
    cs.refine = cs.prolongation = fraction_refine;
#endif
    restriction ({cs,fs});

    // In Cartesian geometry the metric fields are just the embedded
    // fractions, so the Poisson operator sees the cut cells and faces.
    cm = cs;
    fm = fs;

  }

  event electric (i++) {

    // Homogeneous right-hand side. Multiplying by cs keeps solid cells at
    // zero if this expression is later replaced by a non-zero source.
    foreach() 
      b[] = 0.*cs[];
    
    // FIXME: need to set minlevel to 4
    // Solve div(alpha grad(phi)) = b using embedded face fractions as alpha.
    mgstats s = poisson (phi, b, alpha = fm, tolerance = 1e-6, minlevel = 4);

}

event stability (i++, t<=TEND) {
  // Limit the event time step and stop scheduling this event after TEND.
  dt = dtnext (DTMAX);
}

event logfile(i++; t <= TEND)
{
  // Simple progress log: step number, current pseudo-time, and time step.
  if (i == 0)
    fprintf(stdout, "# 1:step 2:t 3:dt\n");
  fprintf(stdout, "%d %g %g\n", i, t, dt);

}

event field ( t = end )
{
    // Write the final solid fraction and solution field for post-processing.
    FILE * fp = fopen("fields.dat", "w");
    output_field ({cs, phi}, fp);
    fclose(fp);

    // Render the final scalar field together with the embedded boundary.
    view (ty = -0.5, fov = 30);
    box();
    squares ("phi", spread = -1,cbar = true, pos = {0.5, -0.2}, levels = 10, mid = true);
    draw_vof ("cs", "fs");
    save ("phi.png");
}

/**
# Axisymmetric embedded-boundary Poisson solve

This script solves a homogeneous Poisson problem for the scalar field
`phi` in an axisymmetric domain with an embedded circular solid. It uses
Basilisk's embedded-boundary machinery together with `axi.h`, so the cell
and face metric fields are rebuilt with axisymmetric embedded metrics
after initialization and after every adaptive mesh update.

Boundary conditions prescribe `phi = 0` on the top, left, and right
domain boundaries, zero normal gradient on the symmetry-axis/bottom
boundary, and `phi = 1` on the embedded solid. The right-hand side is
zero, so the Poisson solve reduces to a Laplace problem around the
embedded object in axisymmetric coordinates.

The run starts from a maximum refinement level grid, adapts on the solid
fraction and solution field, solves the embedded Poisson problem with
`alpha = fm`, writes the final fields to `fields.dat`, samples `phi`
along the axis-normal line into `line.dat`, and saves a rendered view to
`phi.png`.
*/

#include "embed.h"
#include "axi.h"
#include "navier-stokes/centered.h"
#include "poisson.h"
#include "timestep.h"
#include "run.h"
#include "view.h"

#define H 1.0
#define DTMAX 1e-3
#define TEND 5.e-3

int    LEVELMAX = 7;
int    LEVELMIN = 3;
double xc = 0., yc = 0.;
double Rc = 0.25;

scalar phi[], b[];
scalar cmv[];
face vector fmv[];

// Boundary conditions for the outer domain and for the embedded solid.
// In the axisymmetric setup y is the radial coordinate, so bottom is the
// symmetry axis.
phi[top] = dirichlet (0.0);
phi[left] = dirichlet (0.0);
phi[right] = dirichlet (0.0);
phi[bottom] = neumann (0.0);
phi[embed] = dirichlet ( 1.0) ;
//phi[embed] = neumann ( 1.0) ;

int main()
{
    // Use a dimensionless meridional section of height H. The circle is
    // centered at (x, y) = (0, 0), with y = 0 as the symmetry axis.
    size (H [0]); // dimensionless
    origin (-L0/2., 0.);
    init_grid ( 1 << LEVELMAX);

    // The time loop is used to schedule repeated elliptic solves and mesh
    // adaptation; the Poisson equation itself is steady.
    DT = DTMAX;
    CFL = 0.5;

    // Enable third-order interpolation for embedded and physical boundary
    // values of phi.
    phi.third = true;


    run();
}

void build_solid() {

  // Rebuild the level-set representation of the circular embedded object.
  // This is called both at initialization and after mesh adaptation so the
  // cut-cell data remains consistent with the current grid.
  vertex scalar phiV[];
  foreach_vertex() {
  phiV[] = sq(x-xc) + sq(y-yc) - sq(Rc);
    }

    // Convert the vertex level-set into embedded volume/face fractions.
    fractions (phiV, cs, fs);  

    // Update axisymmetric cell and face metrics from the embedded
    // fractions. These metrics weight the finite-volume operator by radius.
    cm_update (cm, cs, fs);
    fm_update (fm, cs, fs);
#if TREE
    // Tree-grid refinement/prolongation rules for axisymmetric embedded
    // metrics and fractions.
    cm.refine = cm.prolongation = refine_cm_axi;
    cs.refine = cs.prolongation = fraction_refine;
    fm.x.refine = refine_face_x_axi;
    fm.y.refine = refine_face_y_axi;
    metric_embed_factor = axi_factor;
#endif
    // Synchronize coarse and fine levels after changing the geometry fields.
    restriction ({cs, fs, cm, fm});

}


event init (t = 0) {

  // Use local metric storage so the embedded and axisymmetric metrics can
  // be rebuilt explicitly by build_solid().
  cm = cmv;
  fm = fmv;

  build_solid();
}

event electric (i++) {

  // Homogeneous right-hand side for the Laplace problem.
  foreach() 
    b[] = 0.*cs[];
    
  // FIXME: need to set minlevel to 4
  // Solve the embedded axisymmetric Poisson problem using fm as alpha.
  mgstats s = poisson (phi, b, alpha = fm, tolerance = 1e-6, minlevel = 4);

}

event adapt(i++) {
  // Refine/coarsen around changes in the embedded geometry and solution.
  adapt_wavelet((scalar *){cs, phi}, (double[]){1e-3, 1e-3}, LEVELMAX, LEVELMIN);

  // Adaptation changes the mesh, so the embedded fractions and
  // axisymmetric metrics need to be reconstructed on the new grid.
  build_solid();
}

event stability (i++, t<=TEND) {
  // Limit the pseudo-time step and stop scheduling this event after TEND.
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
  {
    // Write the final solid fraction and solution field for post-processing.
    FILE * fp = fopen("fields.dat", "w");
    output_field ({cs, phi}, fp);
    fclose(fp);
  }

  {
    // Sample the solution on x = 0 from the embedded boundary outward.
    FILE * fp = fopen("line.dat", "w");
    double yy0 = Rc;
    double ddy = 0.01;
    while (yy0 <= H ) {
      fprintf(fp, "%g %g\n", yy0, interpolate(phi, 0, yy0));
      yy0 += ddy;
    }
    fclose(fp);
  }

    // Render the final scalar field together with the embedded boundary.
    view (ty = -0.5, fov = 30);
    box();
    squares ("phi", spread = -1,cbar = true, pos = {0.5, -0.2}, levels = 10, mid = true);
    draw_vof ("cs", "fs");
    save ("phi.png");
}

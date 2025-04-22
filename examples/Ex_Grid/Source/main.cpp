#include <AMReX_ParmParse.H>
#include <AMReX_TimeIntegrator.H>

#include "make_rhs.H"
#include "pde.H"

using namespace amrex;


// Declare the function here instead of in a separate .H file
void init_solution   (MultiFab& solution, Geometry const& geom, int test_case);
void write_plotfiles (const int identifier, const int step, MultiFab & solution, Geometry const& geom, const Real time);

int main (int argc, char* argv[])
{
    amrex::Initialize(argc,argv);

    // **********************************
    // SIMULATION PARAMETERS
    // **********************************

    //
    // Number of cells on each side of the domain
    //
    int n_cell_x;
    int n_cell_y;
#if (AMREX_SPACEDIM == 3)
    int n_cell_z = 1;
#endif

    //
    // Size of each box (or grid)
    //
    int max_grid_size_x;
    int max_grid_size_y;
#if (AMREX_SPACEDIM == 3)
    int max_grid_size_z = 1024;
#endif

    // total steps in simulation
    int nsteps;

    // how often to write a plotfile
    int plot_int;

    // test case
    int test_case;

    // output file identifier
    int identifier;

    Real phy_bb_x0;
    Real phy_bb_x1;
    Real phy_bb_y0;
    Real phy_bb_y1;

    // time step
    Real dt;

    // use adaptive time step (dt used to set output times)
    bool adapt_dt = false;

    // adaptive time step relative and absolute tolerances
    Real reltol = 1.0e-4;
    Real abstol = 1.0e-9;

    // inputs parameters
    {
        // ParmParse is way of reading inputs from the inputs file
        // pp.get means we require the inputs file to have it
        // pp.query means we optionally need the inputs file to have it - but we must supply a default here
        ParmParse pp;

        // Get the test case number -- see init_solution.H for the description
        test_case = 0;
        pp.get("test_case", test_case);

        identifier = 0;
        pp.query("identifier", identifier);

        // We need to get n_cell_x and n_cell_y from the inputs file - these are the number of cells
        //    along the x-side and y-side, respectively  
        pp.get("n_cell_x",n_cell_x);
        pp.get("n_cell_y",n_cell_y);

        // The domain will be broken into boxes no larger than size max_grid_size_x by max_grid_size_y in the x-y plane
        pp.get("max_grid_size_x",max_grid_size_x);
        pp.get("max_grid_size_y",max_grid_size_y);

        // Physical bounding box
        phy_bb_x0 = 0.;
        phy_bb_x1 = 1.;
        phy_bb_y0 = 0.;
        phy_bb_y1 = 1.;
        pp.query("phy_bb_x0",phy_bb_x0);
        pp.query("phy_bb_x1",phy_bb_x1);
        pp.query("phy_bb_y0",phy_bb_y0);
        pp.query("phy_bb_y1",phy_bb_y1);

        // Default nsteps to 10, allow us to set it to something else in the inputs file
        nsteps = 10;
        pp.query("nsteps",nsteps);

        // Default plot_int to -1, allow us to set it to something else in the inputs file
        //  If plot_int < 0 then no plot files will be written
        plot_int = -1;
        pp.query("plot_int",plot_int);

        // time step
        pp.get("dt",dt);

        // use adaptive step sizes
        pp.query("adapt_dt",adapt_dt);

        // adaptive step tolerances
        pp.query("reltol",reltol);
        pp.query("abstol",abstol);
    }

    // **********************************
    // SIMULATION SETUP

    // make BoxArray and Geometry
    // ba will contain a list of boxes that cover the domain
    // geom contains information such as the physical domain size,
    //               number of points in the domain, and periodicity
    BoxArray ba;
    Geometry geom;

    // AMREX_D_DECL means "do the first X of these, where X is the dimensionality of the simulation"
    IntVect dom_lo(AMREX_D_DECL(         0,          0,          0));
    IntVect dom_hi(AMREX_D_DECL(n_cell_x-1, n_cell_y-1, n_cell_z-1));

    // Make a single box that is the entire domain
    Box domain(dom_lo, dom_hi);

    // Initialize the boxarray "ba" from the single box "domain"
    ba.define(domain);

    // Break up boxarray "ba" into chunks no larger than size max_grid_size_x by max_grid_size_y in the x-y plane
    ba.maxSize(IntVect(AMREX_D_DECL(max_grid_size_x,max_grid_size_y,max_grid_size_z)));

    // This defines the physical box, [0,1] in each direction.
    RealBox real_box({AMREX_D_DECL( phy_bb_x0, phy_bb_y0, 0.)},
                     {AMREX_D_DECL( phy_bb_x1, phy_bb_y1, 1.)});

    // periodic in all direction
    Array<int,AMREX_SPACEDIM> is_periodic{AMREX_D_DECL(1,1,1)};

    // This defines a Geometry object
    geom.define(domain, real_box, CoordSys::cartesian, is_periodic);

    // extract dx from the geometry object
    GpuArray<Real,AMREX_SPACEDIM> dx = geom.CellSizeArray();

    // Nghost = number of ghost cells for each array
    int Nghost = 1;

    //
    // Ncomp = number of components for solution vector
    // component 0 is the water height h
    // then 1: mean of u (x-velocity)
    // then 2: linear profile of u (x-velocity)
    // then 3: mean of v (y-velocity)
    // then 4: linear profile of v (y-velocity)
    //  ...
    // the last component is the bottom topograhy b
    int Ncomp =  4;

    // How Boxes are distrubuted among MPI processes
    DistributionMapping dm(ba);

    // allocate phi MultiFab
    MultiFab solution(ba, dm, Ncomp, Nghost);

    // time = starting time in the simulation
    Real time = 0.0;

    // **********************************
    // INITIALIZE DATA
    // **********************************
    init_solution(solution,geom, test_case);

    // Write a plotfile of the initial data if plot_int > 0
    if (plot_int > 0)
    {
        int step = 0;
        write_plotfiles(identifier, step,solution,geom,time);
    }

    auto rhs_function = [&](MultiFab& S_rhs, MultiFab& S_data, const Real /* time */) {

        // fill periodic ghost cells
        S_data.FillBoundary(geom.periodicity());

        // loop over boxes
        auto& sol_data = S_data;
        auto& sol_rhs  = S_rhs;

        int ncomp = S_rhs.nComp();

        for ( MFIter mfi(sol_data); mfi.isValid(); ++mfi )
        {
            // We will loop over all cells in this box
            const Box& bx = mfi.validbox();

            // These define the pointers we can pass to the GPU
            const Array4<const Real>& sol_array     = sol_data.array(mfi);
            //const Array4<Real>& sol_array     = sol_data.array(mfi);
            const Array4<      Real>& sol_rhs_array = sol_rhs.array(mfi);

            // Fill the right-hand-side for the time integrator
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                VecLoc rhs = make_rhs(i, j, sol_array, dx[0], dx[1]);
                for (int n; n<ncomp; n++)
                {
                    sol_rhs_array(i,j,k,n) = rhs(n);
                }
            });
        } // mfi
    };

    TimeIntegrator<MultiFab> integrator(solution, time);
    integrator.set_rhs(rhs_function);
    if (adapt_dt) {
        integrator.set_adaptive_step();
        integrator.set_tolerances(reltol, abstol);
    } else {
        integrator.set_time_step(dt);
    }

    //
    // Start the timer for the whole loop
    //
    Real evolution_start_time = ParallelDescriptor::second();

    Real new_time;

    for (int step = 1; step <= nsteps; ++step)
    {
        //
        // Set time to evolve to
        //
        new_time = time + dt;

        //
        // Start the timer for each step
        //
        Real step_start_time = ParallelDescriptor::second();

        //
        // Advance to output time
        //


        integrator.evolve(solution, new_time);

        for ( MFIter mfi(solution); mfi.isValid(); ++mfi )
        {
            // We will loop over all cells in this box
            const Box& bx = mfi.validbox();

            // These define the pointers we can pass to the GPU
            const Array4<Real>& sol_array     = solution.array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                if (sol_array(i,j,k,0) < 0.){
                    sol_array(i,j,k,0) = 0.;
                    sol_array(i,j,k,1) = 0.;
                    sol_array(i,j,k,2) = 0.;
                    sol_array(i,j,k,3) = 0.;
                    sol_array(i,j,k,4) = 0.;
                    }
            });
        }


        //
        // Stop the timer for each step and compute the difference between stop_time and start_time
        //
        Real step_stop_time = ParallelDescriptor::second() - step_start_time;
        ParallelDescriptor::ReduceRealMax(step_stop_time);

        //
        // Tell the I/O Processor to write out which step we're doing, how long it took,
        //    with what dt and to what final time
        //
        amrex::Print() << "Advanced step " << step << " in " << step_stop_time << " seconds; dt = "
                       << dt << " time = " << new_time << "\n";

        //
        // Write a plotfile of the current data (plot_int was defined in the inputs file)
        //
        if (plot_int > 0 && step%plot_int == 0)
        {
            write_plotfiles(identifier, step,solution,geom,time);
        }

        time = new_time;
    }

    //
    // Stop the timer for the whole loop compute the difference between stop_time and start_time
    //
    Real evolution_stop_time = ParallelDescriptor::second() - evolution_start_time;
    ParallelDescriptor::ReduceRealMax(evolution_stop_time);

    //
    // Tell the I/O Processor to write out the total evolution time
    //
    amrex::Print() << "Total evolution time = " << evolution_stop_time << " seconds\n";

    amrex::Finalize();
    return 0;
}

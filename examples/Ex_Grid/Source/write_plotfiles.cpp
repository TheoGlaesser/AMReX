#include "plotfile_utils.H"
#include "AMReX_MultiFabUtil.H"

using namespace amrex;

void
write_plotfiles_2d (const int identifier, const int step, MultiFab const& solution, Geometry const& geom, const Real time)
{
    const std::string& pltfile = amrex::Concatenate(amrex::Concatenate("plt/plt_2d_", identifier),step,5);

    int ncomp = solution.nComp();
    //
    // These will be the names of the variables as they appear in the plotfile
    // These must be in the same order as the components in the solution MultiFab
    //
    Vector<std::string> var_names;
    var_names.push_back("h");
    var_names.push_back(amrex::Concatenate("hu",0,1));
    var_names.push_back(amrex::Concatenate("hv",0,1));
    var_names.push_back("b");

    // Define the topography on nodes -- this will be used to "warp by vector" in Paraview
    BoxArray nodal_grids(solution.boxArray()); nodal_grids.surroundingNodes();
    MultiFab mf_nd(nodal_grids, solution.DistributionMap(), 3, 0);

    // This is the component holding the topography -- we assume it is the last component of "solution"
    int b_comp = solution.nComp()-1;
    MultiFab   b(solution,make_alias,b_comp,1);

    // This is the component holding the height above the topography -- we will add this to b below
    MultiFab h(solution,make_alias,0,1);

    // Fill terrain distortion MF
    Real dz = geom.CellSizeArray()[2];
    for (MFIter mfi(mf_nd, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();

        Array4<Real>        mf_arr = mf_nd.array(mfi);
        Array4<Real const> b_arr = b.const_array(mfi);
        Array4<Real const> h_arr = h.const_array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) {

            mf_arr(i,j,k,0) = 0.0; // x-coordinates are not distorted
            mf_arr(i,j,k,1) = 0.0; // x-coordinates are not distorted
             
            // Average from cell centers to nodes to get z-distortion
            if (k == 0) {
               mf_arr(i,j,k,2) = 0.25 * (  b_arr(i  ,j,k) +   b_arr(i  ,j-1,k) +
                                           b_arr(i-1,j,k) +   b_arr(i-1,j-1,k) );
            } else if (k == 1) {
               mf_arr(i,j,k,2) = 0.25 * (b_arr(i  ,j,k) + b_arr(i  ,j-1,k) +
                                         b_arr(i-1,j,k) + b_arr(i-1,j-1,k) +
                                         h_arr(i  ,j,k) + h_arr(i  ,j-1,k) +
                                         h_arr(i-1,j,k) + h_arr(i-1,j-1,k) );
            }
            mf_arr(i,j,k,2) -= k * dz;
        });
    }

    WriteSingleLevelPlotfileWithTopo(pltfile, solution, mf_nd, var_names, geom, time, step);
}

void
write_plotfiles_3d (const int identifier, const int step, MultiFab const& solution, Geometry const& geom, const Real time)
{
    const std::string& pltfile = amrex::Concatenate(amrex::Concatenate("plt/plt_3d_", identifier),step,5);

    int ifac = 8;
    Real fac = static_cast<Real>(ifac);

    //
    // These must be in the same order as the components in the solution MultiFab solution_3d
    //
    Vector<std::string> var_names;
    var_names.push_back("u");
    var_names.push_back("v");

    BoxArray ba = solution.boxArray();

    // This defines a Geometry object
    Geometry geom_3d;

    //
    // Make the physical domain "fac" times taller in the vertical
    //
    Box domain_3d = geom.Domain();
    domain_3d.setBig(2,ifac);
    amrex::Print() << "3D Domain " << domain_3d << std::endl;

    RealBox rb = geom.ProbDomain();
    rb.setHi(2,fac*geom.ProbDomain().hi(2));
    amrex::Print() << "3D ProbSize " << rb << std::endl;

    geom_3d.define(domain_3d, rb, CoordSys::cartesian, geom.isPeriodic());

    int ncomp  = 2; // (u,v) as functions of (x,y,z)
    int nghost = 0;

    AMREX_ALWAYS_ASSERT (ncomp == var_names.size());

    // Here we arbitrarily set the fake 3D domain to have ifac cells in the vertical
    BoxList bl3d = BoxList(ba);
    for (auto& b : bl3d) {
        b.setBig(2,ifac);
    }
    BoxArray ba_3d(std::move(bl3d));
    amrex::Print() << "3D BoxArray " << ba_3d << std::endl;

    MultiFab solution_3d(ba_3d, solution.DistributionMap(), ncomp, nghost);

    Real z0 = 0.5 * geom_3d.ProbDomain().hi(2);
    amrex::Print() << "Setting z0 to " << z0 << std::endl; 

    // Loop over boxes
    for (MFIter mfi(solution_3d); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();

        const Array4<Real const>& sol_2d_arr = solution.const_array(mfi);
        const Array4<Real      >& sol_3d_arr = solution_3d.array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k)
        {
            Real z = (k+0.5); // We have arbitrarily set "dz" = 1 

            // u(x,y,z)
            sol_3d_arr(i,j,k,0) = sol_2d_arr(i,j,0,1);

            // v(x,y,z)
            sol_3d_arr(i,j,k,1) = sol_2d_arr(i,j,0,2);
        });
    } // mfi

    WriteSingleLevelPlotfile(pltfile, solution_3d, var_names, geom_3d, time, step);
}

void write_plotfiles (const int identifier, const int step, MultiFab& solution, Geometry const& geom, const Real time)
{
    // Note that this average from cell centers to nodes assumes that the ghost cells of the solution array
    //      have been filled
    solution.FillBoundary(geom.periodicity());

    //
    // Next we write the plotfile which interprets the results to create a full 3D field 
    // using what we know about the basis functions.  This arbitrarily is set to have 8 cells in the vertical
    //
    write_plotfiles_2d (identifier ,step, solution, geom, time);

    //
    // Next we write the plotfile which interprets the results to create a full 3D field 
    // using what we know about the basis functions.  This arbitrarily is set to have 8 cells in the vertical
    //
    //write_plotfiles_3d (identifier, step, solution, geom, time);
}

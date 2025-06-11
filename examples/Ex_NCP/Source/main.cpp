#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include "particles/MPMParticleContainer.H"

// This is just a dummy implementation
void momentum_predictor(amrex::MultiFab& mf_nodes) {
    for(amrex::MFIter mfi(mf_nodes); mfi.isValid(); ++mfi)
    {
      const amrex::Box& box = mfi.validbox();
      const amrex::Array4<amrex::Real>& mf_node_array = mf_nodes.array(mfi);

      amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    mf_node_array(i, j, k, 0) *= 2.0;
	    mf_node_array(i, j, k, 1) *= 2.0;
	    mf_node_array(i, j, k, 2) *= 2.0;
      });
    }
}


// I wish I had basis functions in here :)
void compute_div_u(amrex::MultiFab& mf_nodes, amrex::MultiFab& mf_cells){
    for(amrex::MFIter mfi(mf_cells); mfi.isValid(); ++mfi)
    {
      const auto cellbox = mfi.validbox();
      const amrex::Array4<amrex::Real>& na = mf_nodes.array(mfi);
      const amrex::Array4<amrex::Real>& ca = mf_cells.array(mfi);

      //TODO
      amrex::Real dx = 1.;

      amrex::ParallelFor(cellbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        // du_dx
	    ca(i, j, k, 1)  = 0.25 * (na(i+1, j  , k  , 0) - na(i, j  , k  , 0))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j+1, k  , 0) - na(i, j+1, k  , 0))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j  , k+1, 0) - na(i, j  , k+1, 0))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j+1, k+1, 0) - na(i, j+1, k+1, 0))/dx;

        // dv_dy
	    ca(i, j, k, 1) += 0.25 * (na(i  , j+1, k  , 1) - na(i  , j, k  , 1))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j+1, k  , 1) - na(i+1, j, k  , 1))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i  , j+1, k+1, 1) - na(i  , j, k+1, 1))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j+1, k+1, 1) - na(i+1, j, k+1, 1))/dx;

        // dw_dz
	    ca(i, j, k, 1)  = 0.25 * (na(i  , j  , k+1, 2) - na(i  , j  , k, 2))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j  , k+1, 2) - na(i+1, j  , k, 2))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i  , j+1, k+1, 2) - na(i  , j+1, k, 2))/dx;
	    ca(i, j, k, 1) += 0.25 * (na(i+1, j+1, k+1, 2) - na(i+1, j+1, k, 2))/dx;
      });
    }
}



void compute_dp_dx(amrex::MultiFab& mf_nodes, amrex::MultiFab& mf_cells){
    for(amrex::MFIter mfi(mf_cells); mfi.isValid(); ++mfi)
    {
      const amrex::Box& cellbox = mfi.validbox();
      // I want the box including ghost cells!!
      amrex::Box fullbox = mfi.fabbox();
      const amrex::Box& nodebox = amrex::surroundingNodes(cellbox);
      
      // shrink the box so the direction so that +1 is valid.
      fullbox.growHi(0, -1);
      fullbox.growHi(1, -1);
      fullbox.growHi(2, -1);
      // Intersect with the actual box for the nodal MultiFab in case there are ghost regions:
      //nodebox &= mf_nodes[mfi].box();

      const amrex::Array4<amrex::Real>& na = mf_nodes.array(mfi);
      const amrex::Array4<amrex::Real>& ca = mf_cells.array(mfi);

      //TODO
      amrex::Real dx = 1.;

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, 3)  = 0.25 * (ca(i+1, j, k, 0) - ca(i, j, k, 0))/dx;
	    na(i+1, j+1, k+1, 3) += 0.25 * (ca(i+1, j+1, k, 0) - ca(i, j+1, k, 0))/dx; 
	    na(i+1, j+1, k+1, 3) += 0.25 * (ca(i+1, j, k+1, 0) - ca(i, j, k+1, 0))/dx; 
	    na(i+1, j+1, k+1, 3) += 0.25 * (ca(i+1, j, k+1, 0) - ca(i, j, k+1, 0))/dx; 
      });
    }
}


void compute_dp_dy(amrex::MultiFab& mf_nodes, amrex::MultiFab& mf_cells){
    for(amrex::MFIter mfi(mf_cells); mfi.isValid(); ++mfi)
    {
      const amrex::Box& cellbox = mfi.validbox();
      // I want the box including ghost cells!!
      amrex::Box fullbox = mfi.fabbox();
      const amrex::Box& nodebox = amrex::surroundingNodes(cellbox);
      
      // shrink the box so the direction so that +1 is valid.
      fullbox.growHi(0, -1);
      fullbox.growHi(1, -1);
      fullbox.growHi(2, -1);
      // Intersect with the actual box for the nodal MultiFab in case there are ghost regions:
      //nodebox &= mf_nodes[mfi].box();

      const amrex::Array4<amrex::Real>& na = mf_nodes.array(mfi);
      const amrex::Array4<amrex::Real>& ca = mf_cells.array(mfi);

      //TODO
      amrex::Real dx = 1.;

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, 4)  = 0.25 * (ca(i  , j+1, k  , 0) - ca(i  , j  , k  , 0))/dx;
	    na(i+1, j+1, k+1, 4) += 0.25 * (ca(i+1, j+1, k  , 0) - ca(i+1, j  , k  , 0))/dx; 
	    na(i+1, j+1, k+1, 4) += 0.25 * (ca(i  , j+1, k+1, 0) - ca(i  , j  , k+1, 0))/dx; 
	    na(i+1, j+1, k+1, 4) += 0.25 * (ca(i+1, j+1, k+1, 0) - ca(i+1, j  , k+1, 0))/dx; 
      });
    }
}


void compute_dp_dz(amrex::MultiFab& mf_nodes, amrex::MultiFab& mf_cells){
    for(amrex::MFIter mfi(mf_cells); mfi.isValid(); ++mfi)
    {
      const amrex::Box& cellbox = mfi.validbox();
      // I want the box including ghost cells!!
      amrex::Box fullbox = mfi.fabbox();
      const amrex::Box& nodebox = amrex::surroundingNodes(cellbox);
      
      // shrink the box so the direction so that +1 is valid.
      fullbox.growHi(0, -1);
      fullbox.growHi(1, -1);
      fullbox.growHi(2, -1);
      // Intersect with the actual box for the nodal MultiFab in case there are ghost regions:
      //nodebox &= mf_nodes[mfi].box();

      const amrex::Array4<amrex::Real>& na = mf_nodes.array(mfi);
      const amrex::Array4<amrex::Real>& ca = mf_cells.array(mfi);

      //TODO
      amrex::Real dx = 1.;

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, 5)  = 0.25 * (ca(i  , j  , k+1, 0) - ca(i  , j  , k  , 0))/dx;
	    na(i+1, j+1, k+1, 5) += 0.25 * (ca(i+1, j  , k+1, 0) - ca(i+1, j  , k  , 0))/dx; 
	    na(i+1, j+1, k+1, 5) += 0.25 * (ca(i  , j+1, k+1, 0) - ca(i  , j+1, k  , 0))/dx; 
	    na(i+1, j+1, k+1, 5) += 0.25 * (ca(i+1, j+1, k+1, 0) - ca(i+1, j+1, k  , 0))/dx; 
      });
    }
}

//TODO how nice it would be if instead of this ugly stencil we could use basis functions :)
void compute_grad_p(amrex::MultiFab& mf_nodes, amrex::MultiFab& mf_cells){
    compute_dp_dx(mf_nodes, mf_cells);
    compute_dp_dy(mf_nodes, mf_cells);
    compute_dp_dz(mf_nodes, mf_cells);
}


int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    std::string output_file_name = "/grid/plt00000";
    int number_of_cells = 1;
    int box_array_max_size = 1;
    int number_of_particles = 1;

    int const number_of_components_cell = 2; // p, div u
    int const number_of_components_node = 6; // vx, vy, vz, dp_dx, dp_dy, dp_dz
    int const number_of_particle_components = 4; // m, ux, uy, uz
    int const number_of_ghost_cells = 1;

    amrex::ParmParse pp;
    pp.get("number_of_cells", number_of_cells);
    pp.get("box_array_max_size", box_array_max_size);
    pp.get("number_of_particles", number_of_particles);
    pp.query("output_file_name", output_file_name);


    amrex::IntVect lower_domain_bounds(0, 0, 0);
    amrex::IntVect higher_domain_bounds(number_of_cells-1, number_of_cells-1, number_of_cells-1);
    amrex::Box domain(lower_domain_bounds, higher_domain_bounds);

    amrex::BoxArray ba_cells(domain);
    ba_cells.maxSize(box_array_max_size);
    amrex::BoxArray ba_nodes = ba_cells;
    ba_nodes.convert(amrex::IntVect::TheNodeVector());

    amrex::DistributionMapping distribution_mapping(ba_cells);


    // Create Multifab
    amrex::MultiFab mf_cells(ba_cells, distribution_mapping, number_of_components_cell, number_of_ghost_cells);
    amrex::MultiFab mf_nodes(ba_nodes, distribution_mapping, number_of_components_node, number_of_ghost_cells);


    
    amrex::RealBox real_box({-1, -1, -1}, {1, 1, 1});
    amrex::Array<int,3> is_periodic{1, 1, 1};
    amrex::Geometry geometry(domain, &real_box, amrex::CoordSys::cartesian, is_periodic.data());
	
    amrex::GpuArray<amrex::Real, 3> cell_sizes = geometry.CellSizeArray();

    // Initialize MultiFabs
    mf_nodes.setVal(0.0);
    mf_cells.setVal(0.0);
    // Create Particles
    MPMParticleContainer container(geometry, distribution_mapping, ba_cells);
    container.InitParticles(number_of_particles);

    //=======================================================================
    //=======================TEST=Node and cell mesh interaction=============
    //=======================================================================
    for(amrex::MFIter mfi(mf_cells); mfi.isValid(); ++mfi)
    {
      const amrex::Box& box = mfi.validbox();
      const amrex::Array4<amrex::Real>& mf_array = mf_cells.array(mfi);

      amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        // linear function in x, y, z to test gradient
	    mf_array(i, j, k, 0) = i + 2*j + 3*k;
      });
    }

    // disable ParticleToGrid to test this IC
    for(amrex::MFIter mfi(mf_nodes); mfi.isValid(); ++mfi)
    {
      const amrex::Box& box = mfi.validbox();
      const amrex::Array4<amrex::Real>& mf_array = mf_nodes.array(mfi);

      amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        // linear function in x, y, z to test gradient
	    mf_array(i, j, k, 0) = i;
	    mf_array(i, j, k, 1) = 2*j;
	    mf_array(i, j, k, 2) = 3*k;
      });
    }


    //// Interpolation
    mf_nodes.FillBoundary(geometry.periodicity());
    compute_div_u(mf_nodes, mf_cells);
    mf_cells.FillBoundary(geometry.periodicity());
    compute_grad_p(mf_nodes, mf_cells);
    mf_nodes.FillBoundary(geometry.periodicity());
      
      
    // Save
    amrex::WriteSingleLevelPlotfile("cells/plt00000", mf_cells, {"p", "div_u"}, geometry, 0., 0);
    amrex::WriteSingleLevelPlotfile("nodes/plt00000", mf_nodes, {"u", "v", "w", "dpdx", "dpdy", "dpdz"}, geometry, 0., 0);
    container.writeParticles(0);


    ////=======================================================================
    ////========================MAIN ALGORITHM=================================
    ////=======================================================================

    //// Solve: Momentum Predictor (Velocity update)
    //momentum_predictor(mf_nodes);

    //// Solve: Pressure Corrector (Poisson equation)
    //compute_div_u(mf_nodes, mf_cells);
    //compute_grad_p(mf_nodes, mf_cells);
    ////TODO pressure_corrector(...)
    //
    //// Advect particles
    ////container.GridToParticle(mf_nodes);
    //amrex::Real dt = 0.1;
    //TODO not implemented
    ////container.advect(dt);
    // 

    //// Save Stuff to disk
    //amrex::WriteSingleLevelPlotfile("cells/plt00002", mf_cells, {"p", "div_u"}, geometry, 0., 0);
    //amrex::WriteSingleLevelPlotfile("nodes/plt00002", mf_nodes, {"u", "v", "w", "dpdx", "dpdy", "dpdz"}, geometry, 0., 0);
    //container.writeParticles(2);

  }
  amrex::Finalize();
  return 0;
}

#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include "particles/MPMParticleContainer.H"

int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    std::string output_file_name = "grid00000";
    int number_of_cells = 20;
    int box_array_max_size = 5;
    int number_of_particles = 10;

    int const number_of_components = 3;
    int const number_of_particle_components = 4;
    int const number_of_ghost_cells = 1;

    amrex::ParmParse pp;
    pp.get("number_of_cells", number_of_cells);
    pp.get("box_array_max_size", box_array_max_size);
    pp.get("number_of_particles", number_of_particles);
    pp.query("output_file_name", output_file_name);


    amrex::IntVect lower_domain_bounds(0, 0, 0);
    amrex::IntVect higher_domain_bounds(number_of_cells - 1, number_of_cells - 1, number_of_cells - 1);
    amrex::Box domain(lower_domain_bounds, higher_domain_bounds);

    amrex::BoxArray box_array(domain);
    box_array.maxSize(box_array_max_size);

    amrex::DistributionMapping distribution_mapping(box_array);


    // Create Multifab
    amrex::MultiFab multi_fab(box_array, distribution_mapping, number_of_components, number_of_ghost_cells);


    
    amrex::RealBox real_box({-1, -1, -1}, {1, 1, 1});
    amrex::Array<int,3> is_periodic{1, 1, 1};
    amrex::Geometry geometry(domain, &real_box, amrex::CoordSys::cartesian, is_periodic.data());

	
    amrex::GpuArray<amrex::Real, 3> cell_sizes = geometry.CellSizeArray();

    // Initialize Multifab
    for(amrex::MFIter mfi(multi_fab); mfi.isValid(); ++mfi)
    {
      const amrex::Box& box = mfi.validbox();
      const amrex::Array4<amrex::Real>& mf_array = multi_fab.array(mfi);

      amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      amrex::Real x = i * cell_sizes[0] - 1.0;
      amrex::Real y = j * cell_sizes[1] - 1.0;
      amrex::Real z = k * cell_sizes[2] - 1.0;
	    amrex::Real sqrdst = x*x+y*y+z*z;
          
	    mf_array(i, j, k, 0) = 1.0 + std::exp(-sqrdst);
	    mf_array(i, j, k, 1) = 0;//x;
	    mf_array(i, j, k, 2) = y + z;
      });
    }


    // Create Particles
    MPMParticleContainer container(geometry, distribution_mapping, box_array);
    container.InitParticles(number_of_particles);
    container.GridToParticle(multi_fab);
    container.ParticleToGrid(multi_fab);


    // Save Stuff to disk
    amrex::WriteSingleLevelPlotfile("grid00000", multi_fab, {"comp0", "comp1", "comp2"}, geometry, 0., 0);
    container.writeParticles(0);
  }
  amrex::Finalize();
  return 0;
}

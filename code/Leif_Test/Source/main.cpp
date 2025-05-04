#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Particles.H>

int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    int number_of_cells = 100;
    int box_array_max_size = 10;


    int number_of_components = 2;
    int number_of_ghost_cells = 0;


    amrex::IntVect lower_domain_bounds(0, 0);
    amrex::IntVect higher_domain_bounds(number_of_cells - 1, number_of_cells - 1);
    amrex::Box domain(lower_domain_bounds, higher_domain_bounds);

    amrex::BoxArray box_array(domain);
    box_array.maxSize(box_array_max_size);

    amrex::DistributionMapping distribution_mapping(box_array);


    // Create Multifab
    amrex::MultiFab multi_fab(box_array, distribution_mapping, number_of_components, number_of_ghost_cells);


    
    amrex::RealBox real_box({-1, -1}, {1, 1});
    amrex::Geometry geometry(domain, &real_box);

	
    amrex::GpuArray<amrex::Real, 2> cell_sizes = geometry.CellSizeArray();

    // Create Particles
    // amrex::ParticleContainer<number_of_components, 0>


    for(amrex::MFIter mfi(multi_fab); mfi.isValid(); ++mfi)
    {
      const amrex::Box& box = mfi.validbox();
      const amrex::Array4<amrex::Real>& mf_array = multi_fab.array(mfi);

      amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        amrex::Real x = i * cell_sizes[0] - 1.0;
        amrex::Real y = j * cell_sizes[1] - 1.0;
	amrex::Real sqrdst = x*x+y*y;

	mf_array(i, j, k, 0) = 1.0 + std::exp(-sqrdst);
	mf_array(i, j, k, 1) = x;
      });
    }

    // Save Multifab to disk
    amrex::WriteSingleLevelPlotfile("plt001", multi_fab, {"comp0", "comp1"}, geometry, 0., 0);
  }
  amrex::Finalize();
  return 0;
}

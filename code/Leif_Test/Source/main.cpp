#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Particles.H>
#include <AMReX_NeighborParticles.H>

int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    std::string output_file_name = "grid00000";
    std::string output_file_name_particle = "particles00000";
    int number_of_cells = 100;
    int box_array_max_size = 10;
    int number_of_particles = 1000;


    int const number_of_components = 3;
    int const number_of_particle_components = 4;
    int const number_of_ghost_cells = 0;


    amrex::IntVect lower_domain_bounds(0, 0, 0);
    amrex::IntVect higher_domain_bounds(number_of_cells - 1, number_of_cells - 1, number_of_cells - 1);
    amrex::Box domain(lower_domain_bounds, higher_domain_bounds);

    amrex::BoxArray box_array(domain);
    box_array.maxSize(box_array_max_size);

    amrex::DistributionMapping distribution_mapping(box_array);


    // Create Multifab
    amrex::MultiFab multi_fab(box_array, distribution_mapping, number_of_components, number_of_ghost_cells);


    
    amrex::RealBox real_box({-1, -1, -1}, {1, 1, 1});
    amrex::Geometry geometry(domain, &real_box);

	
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
	mf_array(i, j, k, 1) = x;
	mf_array(i, j, k, 2) = y + z;
      });
    }


    // Create Particles
    amrex::ParticleContainer<number_of_particle_components, 0> particle_container(geometry, distribution_mapping, box_array);
    auto& particle_tile = particle_container.GetParticles(0)[std::pair<int, int>(0, 0)];
    for(int i = 0; i < number_of_particles; i++)
    {
      amrex::ParticleContainer<number_of_particle_components, 0>::ParticleType p;
      p.id() = amrex::ParticleContainer<number_of_particle_components, 0>::ParticleType::NextID();
      p.pos(0) = amrex::Random()*2.0-1.0;
      p.pos(1) = amrex::Random()*2.0-1.0;
      p.pos(2) = amrex::Random()*2.0-1.0;

      p.rdata(0) = amrex::RandomNormal(0.0, 0.1);
      p.rdata(1) = amrex::RandomNormal(0.0, 0.1);
      p.rdata(2) = amrex::RandomNormal(0.0, 0.1);
	
      particle_tile.push_back(p);
    }
    particle_container.Redistribute();


    // Save Multifab to disk
    amrex::WriteSingleLevelPlotfile(output_file_name, multi_fab, {"x_force", "y_force", "z_force"}, geometry, 0., 0);
    particle_container.WriteAsciiFile(output_file_name_particle);
  }
  amrex::Finalize();
  return 0;
}

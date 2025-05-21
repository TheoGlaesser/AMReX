#include <AMReX_PlotFileUtil.H>

#include "particles/MPMParticleContainer.H"
#include "particles/SpawnParticles.h"
#include "Application.h"
#include "Time.h"

int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    Application application;
    application.loadProblem();

    amrex::Box domain = application.createDomain();
    amrex::BoxArray box_array = application.createBoxArray(domain);
    amrex::DistributionMapping distribution_mapping(box_array);

    amrex::RealBox real_box({-1, -1, -1}, {1, 1, 1});
    amrex::Geometry geometry(domain, &real_box, amrex::CoordSys::cartesian, application.getPeriodic().data());

    amrex::MultiFab multi_fab = application.createMultiFab(domain, box_array, distribution_mapping);

    // Create Particles
    MPMParticleContainer container(geometry, distribution_mapping, box_array);
    // container.SpawnParticlesCustom(application.getStartingPositions());
    container.SpawnParticlesRandom(1000);

    // Save Starting Position
    amrex::Vector<std::string> labels = {"m", "px", "py", "pz", "vx", "vy", "vz", "fx", "fy", "fz"};
    amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/plt", 0, 5), multi_fab, labels, geometry, 0., 0);
    container.writeParticles(0);


    amrex::Real time = 0.0;
    amrex::Real step = 0;
    while(step < application.max_step && time < application.stop_time)
    {

       amrex::Print() << "Step: " << step
                      << ", Time: " << time
                      << ", dt: " << application.dt << "\n";

      container.CalculateOnParticles();
      application.ClearGrid(multi_fab);
      container.ParticleToGrid(multi_fab);
      application.CalculateOnGrid(multi_fab, geometry);
      container.GridToParticle(multi_fab);
      container.updateParticles(application.dt, geometry);

      amrex::Vector<std::string> labels = {"m", "px", "py", "pz", "vx", "vy", "vz", "fx", "fy", "fz"};
      amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/plt", step+1, 5), multi_fab, labels, geometry, step+1, step+1);
      container.writeParticles(step+1);

      time += TIME::dt;
      step++;
    }
  }
  amrex::Finalize();
  return 0;
}

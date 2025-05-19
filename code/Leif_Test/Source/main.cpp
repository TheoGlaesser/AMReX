#include <AMReX.H>
#include <AMReX_MultiFab.H>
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
    // container.SpawnParticlesRandom(number_of_particles);
    //container.SpawnParticlesCustom(number_of_particles); //needs a vector of arrays
    container.SpawnParticlesCustom(application.getStartingPositions());

    double time = 0.0;
    double step = 0;
    while(step < TIME::max_step && time < TIME::stop_time) 
    {

       amrex::Print() << "Step: " << step
                      << ", Time: " << time
                      << ", dt: " << TIME::dt << "\n";

      container.GridToParticle(multi_fab);
      container.ParticleToGrid(multi_fab);
      container.moveParticles(TIME::dt);

      amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plt", step, 5), multi_fab, {"comp0", "comp1", "comp2"}, geometry, 0., 0);
      container.writeParticles(step);

      time += TIME::dt;
      step++;
    }


    // Save Stuff to disk
    //amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plt", 0, 5), multi_fab, {"comp0", "comp1", "comp2"}, geometry, 0., 0);
    //container.writeParticles(0);
  }
  amrex::Finalize();
  return 0;
}

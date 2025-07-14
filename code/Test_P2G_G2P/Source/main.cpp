#include <AMReX_PlotFileUtil.H>

#include "particles/MPMParticleContainer.H"
#include "particles/SpawnParticles.h"
#include "Application.h"

int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    Application application;
    application.loadProblem();
    application.initializeGrid(amrex::RealBox({-1, -1, -1}, {1, 1, 1}));


    // Create Particles
    MPMParticleContainer container(application.m_gm, application.m_dm, application.m_ba_node);
    container.SpawnParticlesCustom(application.getStartingPositions());

    // Save Starting Position
      container.GridToParticle(application.m_mf_node, application.m_mf_cell);          // interpolate forces
      container.ParticleToGrid(application.m_mf_node, application.m_mf_cell);          // interpolate mass and momentum
      


      amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/nodes", 0, 5), application.m_mf_node, NId::labels, application.m_gm, 0, 0);
      container.writeParticles(0);

  }
  amrex::Finalize();
  return 0;
}

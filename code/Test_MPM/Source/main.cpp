#include <AMReX_PlotFileUtil.H>
#include <chrono>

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
    amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/nodes", 0, 5), application.m_mf_node, NId::labels, application.m_gm, 0., 0);
    amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/cells", 0, 5), application.m_mf_cell, CId::labels, application.m_gm, 0., 0);
    container.writeParticles(0);


    amrex::Real time = 0.0;
    int step = 0;
    while(step < application.max_step && time < application.stop_time)
    {
      auto chrono_start = std::chrono::high_resolution_clock::now();

       amrex::Print() << "Step: " << step
                      << ", Time: " << time
                      << ", dt: " << application.dt << "\n";

      container.CalculateOnParticles();
      application.ClearGrid();
      container.ParticleToGrid(application.m_mf_node, application.m_mf_cell);          // interpolate mass and momentum
      application.CalculateOnGrid();                            /* Calculate Velocity
                                                                   Momentum Predictor
                                                                   Calculate u_star (intermediate velocity)
                                                                   Poisson for p_coorection
                                                                   update pressure
                                                                   calculate forces */
      container.GridToParticle(application.m_mf_node, application.m_mf_cell);          // interpolate forces
      container.updateParticles(application.dt, application.m_gm, application.get_bc_hi(), application.get_bc_lo()); // Calculate new velocity + position

      if((step+1) % application.m_save_every == 0)
      {
        amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/nodes", step+1, 5), application.m_mf_node, NId::labels, application.m_gm, step+1, step+1);
        amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/cells", step+1, 5), application.m_mf_cell, CId::labels, application.m_gm, step+1., step+1);
        container.writeParticles(step+1);
      }


      time += application.dt;
      step++;


      auto chrono_end = std::chrono::high_resolution_clock::now();
      std::chrono::duration<double> chrono_duration = chrono_end - chrono_start;
      amrex::Print() << "Timestep took " << chrono_duration.count() << " seconds." << std::endl;
    }
  }
  amrex::Finalize();
  return 0;
}

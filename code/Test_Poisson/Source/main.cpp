#include <AMReX_PlotFileUtil.H>

#include "Application.h"


int main (int argc, char* argv[])
{
  amrex::Initialize(argc,argv);
  {
    Application application;
    application.loadProblem();
    application.initializeGrid(amrex::RealBox({-1, -1, -1}, {1, 1, 1}));

    amrex::MultiFab mf_sol = application.SolvePressurePoisson();

    amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/solution", 0, 5), mf_sol, {"solution"}, application.m_gm, 0, 0);
    
  }
  amrex::Finalize();
  return 0;
}

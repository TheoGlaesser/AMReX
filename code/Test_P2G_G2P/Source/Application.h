#pragma once
#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>


#include "Indexes.h"

class Application
{ 
  public:
   Application() = default;

   void loadProblem();
   void initializeGrid(amrex::RealBox const &);
   std::vector<std::array<amrex::Real,3>> getStartingPositions() const {return starting_positions;}
   amrex::Array<int,3> getPeriodic() {return is_periodic;}

   amrex::Box createDomain();
   amrex::MultiFab createMultiFab(const amrex::Box& domain, const amrex::BoxArray box_array, const amrex::DistributionMapping& distribution_mapping); 
   amrex::BoxArray createBoxArray(const amrex::Box& domain);


   void ClearGrid();


  public:
    // Datatypes
    amrex::Box m_domain;
    amrex::DistributionMapping m_dm;
    amrex::Geometry m_gm;
    amrex::BoxArray m_ba_node;
    amrex::BoxArray m_ba_cell;
    amrex::MultiFab m_mf_node;
    amrex::MultiFab m_mf_cell;

  private:
    // Problem Definitions
    std::string problem_name = "none";
    std::string output_file_name = "plt00000";
    int number_of_cells = 10; //per dimension
    int box_array_max_size = 10;
    int number_of_particles = 10;
    amrex::Array<int,3> is_periodic = {0, 0, 0};
    std::vector<std::array<amrex::Real,3>> starting_positions = {{0, 0, 0}};

    // Constants
    int const number_of_components = NId::nattribs;
    int const number_of_particle_components = PIdx::nattribs;
    int const number_of_ghost_cells = 1;

    // time
    public:
    amrex::Real dt = 0.001;
    amrex::Real stop_time = 10;
    int max_step = 1000;

    // Problem Specific
    private:
    amrex::Real m_viscosity = 1.0;
    amrex::Real m_density = 10.0;
    amrex::Real m_reynolds = 100.0;
    amrex::Real m_gravity = 9.81;
};

void Application::initializeGrid(amrex::RealBox const & real_box)
{
  m_domain = createDomain();

  m_ba_node = amrex::BoxArray(m_domain);
  m_ba_node.maxSize(box_array_max_size);
  m_ba_node.convert(amrex::IntVect::TheNodeVector());

  m_ba_cell = amrex::BoxArray(m_domain);
  m_ba_cell.maxSize(box_array_max_size);
  m_ba_cell.convert(amrex::IntVect::TheCellVector());

  m_dm = amrex::DistributionMapping(m_ba_cell);

  m_gm = amrex::Geometry(m_domain, &real_box, amrex::CoordSys::cartesian, getPeriodic().data());

  m_mf_cell = amrex::MultiFab(m_ba_cell, m_dm, CId::nattribs, number_of_ghost_cells);
  m_mf_cell.setVal(0.0);
  m_mf_node = amrex::MultiFab(m_ba_node, m_dm, NId::nattribs, number_of_ghost_cells);
  m_mf_node.setVal(0.0);

  amrex::GpuArray<amrex::Real,3> dx = m_gm.CellSizeArray();


  for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi){

    const amrex::Box& bx = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = m_mf_node.array(mfi);

    amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k){

        amrex::Real x = (i+1.0) * dx[0];
        amrex::Real y = (j+1.0) * dx[1];
        amrex::Real z = (k+1.0) * dx[2];
/*         amrex::Real rsquared = ((x-1.0)*(x-1.0) + (y-1.0)*(y-1.0) + (z-1.0)*(z-1.0));
        mf_array(i,j,k, NId::comp1) = 1.0 + std::exp(-rsquared); */
        mf_array(i,j,k, NId::comp1) = x;

    });
}
}


amrex::Box Application::createDomain() 
{
    amrex::IntVect lower_domain_bounds(0, 0, 0);
    amrex::IntVect higher_domain_bounds(number_of_cells - 1, number_of_cells - 1, number_of_cells - 1);
    amrex::Box domain(lower_domain_bounds, higher_domain_bounds);
    return domain;
}



void Application::loadProblem()
{
  amrex::ParmParse pp;
  pp.query("problem_name", problem_name);
  pp.query("output_file_name", output_file_name);
  pp.query("dt", dt);
  pp.query("stop_time", stop_time);
  pp.query("max_step", max_step);
  pp.query("viscosity", m_viscosity);
  pp.query("reynolds", m_reynolds);
  pp.query("gravity", m_gravity);
  pp.query("density", m_density);
  if(problem_name == "none")
  {
    pp.query("number_of_cells", number_of_cells);
    pp.query("box_array_max_size", box_array_max_size);
    pp.query("number_of_particles", number_of_particles);
    pp.query("is_periodic", is_periodic);
  } 
  else if (problem_name == "ex_2p")
  {
    pp.get("is_periodic", is_periodic);
    number_of_cells = 1;
    box_array_max_size = 1;
    starting_positions = {{-0.1, -0.1, -0.1}, {0.1, 0.1, 0.1}};
  } 
  else if (problem_name == "ex_center")
  {
    pp.get("number_of_cells", number_of_cells);
    pp.get("box_array_max_size", box_array_max_size);
    pp.get("number_of_particles", number_of_particles);
    pp.get("is_periodic", is_periodic);
    amrex::RealBox domain({-0.5, -0.5, -0.5}, {0.5, 0.5, 0.5});
    starting_positions = ParticleListGrid(domain, {number_of_particles, number_of_particles, number_of_particles});
  }
  else if (problem_name == "ex_dambreak")
  {
    pp.get("number_of_cells", number_of_cells);
    pp.get("box_array_max_size", box_array_max_size);
    pp.get("number_of_particles", number_of_particles);
    pp.get("is_periodic", is_periodic);
    amrex::RealBox domain({-1.0, -1.0, -1.0}, {1.0, 1.0, 1.0});
    starting_positions = ParticleListGrid(domain, {number_of_particles, number_of_particles, number_of_particles});
  }
}



void Application::ClearGrid()
{
  m_mf_node.setVal(0.0);
  m_mf_cell.setVal(0.0);
}
#pragma once
#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include "GMRES_Poisson.H"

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

   void CalculateOnGrid();
   void compute_dp_dx(int pressure_index, int gradient_index);
   void compute_dp_dy(int pressure_index, int gradient_index);
   void compute_dp_dz(int pressure_index, int gradient_index);
   amrex::MultiFab SolvePressurePoisson();
   void ClearGrid();

   void apply_ranks();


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
    amrex::Real dt = 0.1;
    amrex::Real stop_time = 20;
    int max_step = 300;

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

amrex::MultiFab Application::SolvePressurePoisson()
{
  amrex::MultiFab rhs(m_ba_cell, m_dm, 1, 0); // div u
  amrex::MultiFab sol(m_ba_cell, m_dm, 1, 0); // p_correction

  rhs.setVal(0.0);
  sol.setVal(0.0);

  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> cell_sizes = m_gm.CellSizeArray();
  for(amrex::MFIter mfi(rhs); mfi.isValid(); ++mfi)
  {
    const amrex::Box& cellbox = mfi.validbox();
    const amrex::Array4<amrex::Real>& node_array = m_mf_node.array(mfi);
    const amrex::Array4<amrex::Real>& rhs_array = rhs.array(mfi);

    amrex::Real dx = m_gm.CellSizeArray()[0],
                dy = m_gm.CellSizeArray()[1],
                dz = m_gm.CellSizeArray()[2];

    // Calculate RHS of poisson Problem
    amrex::ParallelFor(cellbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      // du_dx
      rhs_array(i, j, k, 0)  = 0.25 * (node_array(i+1, j  , k  , NId::vx_star) - node_array(i, j  , k  , NId::vx_star))/dx;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j+1, k  , NId::vx_star) - node_array(i, j+1, k  , NId::vx_star))/dx;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j  , k+1, NId::vx_star) - node_array(i, j  , k+1, NId::vx_star))/dx;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j+1, k+1, NId::vx_star) - node_array(i, j+1, k+1, NId::vx_star))/dx;

      // dv_dy
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i  , j+1, k  , NId::vy_star) - node_array(i  , j, k  , NId::vy_star))/dy;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j+1, k  , NId::vy_star) - node_array(i+1, j, k  , NId::vy_star))/dy;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i  , j+1, k+1, NId::vy_star) - node_array(i  , j, k+1, NId::vy_star))/dy;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j+1, k+1, NId::vy_star) - node_array(i+1, j, k+1, NId::vy_star))/dy;

      // dw_dz
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i  , j  , k+1, NId::vz_star) - node_array(i  , j  , k, NId::vz_star))/dz;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j  , k+1, NId::vz_star) - node_array(i+1, j  , k, NId::vz_star))/dz;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i  , j+1, k+1, NId::vz_star) - node_array(i  , j+1, k, NId::vz_star))/dz;
      rhs_array(i, j, k, 0) += 0.25 * (node_array(i+1, j+1, k+1, NId::vz_star) - node_array(i+1, j+1, k, NId::vz_star))/dz;

      rhs_array(i, j, k, 0) *= m_density / dt;
    });
  }
  static int step = 0;
  amrex::WriteSingleLevelPlotfile(amrex::Concatenate("plots/rhs", step, 5), rhs, {"rhs"}, m_gm, step, step);
  step++;

  GMRESPOISSON gmres_poisson(m_ba_cell,m_dm,m_gm);
  // initial guess
  sol.setVal(0.);

  int use_precond = 0; // TODO make available in input file
  gmres_poisson.usePrecond(use_precond);
  gmres_poisson.setVerbose(2);
  gmres_poisson.solve(sol, rhs, 1.e-5, 0.);

  return sol;
}


void Application::CalculateOnGrid()
{
  // Calculate Velocity
  for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = m_mf_node.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      if (std::abs(mf_array(i, j, k, NId::m)) <= std::numeric_limits<amrex::Real>::epsilon()) return;
      mf_array(i, j, k, NId::vx) = mf_array(i, j, k, NId::Px) / mf_array(i, j, k, NId::m);
      mf_array(i, j, k, NId::vy) = mf_array(i, j, k, NId::Py) / mf_array(i, j, k, NId::m);
      mf_array(i, j, k, NId::vz) = mf_array(i, j, k, NId::Pz) / mf_array(i, j, k, NId::m);
    });
  }

  // Normalize pressure
  for(amrex::MFIter mfi(m_mf_cell); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_cell = m_mf_cell.array(mfi);
    const amrex::Array4<amrex::Real>& mf_node = m_mf_node.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      amrex::Real m = mf_node(i, j, k, NId::m) + mf_node(i+1, j, k, NId::m) + mf_node(i, j+1, k, NId::m) + mf_node(i, j, k+1, NId::m) +
                      mf_node(i+1, j+1, k, NId::m) + mf_node(i+1, j, k+1, NId::m) + mf_node(i, j+1, k+1, NId::m) + mf_node(i+1, j+1, k+1, NId::m);
      if (std::abs(m) <= std::numeric_limits<amrex::Real>::epsilon()) return;
      mf_cell(i, j, k, CId::p) /= 0.125*m;
    });
  }

  m_mf_node.FillBoundary();

  compute_dp_dx(CId::p, NId::dpdx);
  compute_dp_dy(CId::p, NId::dpdy);
  compute_dp_dz(CId::p, NId::dpdz);

  m_mf_node.FillBoundary();


  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> cell_sizes = m_gm.CellSizeArray();
  for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = m_mf_node.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {

      amrex::Real vx = mf_array(i, j, k, NId::vx);
      amrex::Real vy = mf_array(i, j, k, NId::vy);
      amrex::Real vz = mf_array(i, j, k, NId::vz);

      // First Derivatives of the velocities
      //the first derivatives do not consider the velocity at the point where we evaluate the derivative.
      //Therefore we could get problems for very specific problems
      amrex::Real vx_x = mf_array(i+1, j, k, NId::vx) - mf_array(i-1, j, k, NId::vx);
      vx_x = vx_x / (2*cell_sizes[0]);
      amrex::Real vx_y = mf_array(i, j+1, k, NId::vx) - mf_array(i, j-1, k, NId::vx);
      vx_y = vx_y / (2*cell_sizes[1]);
      amrex::Real vx_z = mf_array(i, j, k+1, NId::vx) - mf_array(i, j, k-1, NId::vx);
      vx_z = vx_z / (2*cell_sizes[2]);

      amrex::Real vy_x = mf_array(i+1, j, k, NId::vy) - mf_array(i-1, j, k, NId::vy);
      vy_x = vy_x / (2*cell_sizes[0]);
      amrex::Real vy_y = mf_array(i, j+1, k, NId::vy) - mf_array(i, j-1, k, NId::vy);
      vy_y = vy_y / (2*cell_sizes[1]);
      amrex::Real vy_z = mf_array(i, j, k+1, NId::vy) - mf_array(i, j, k-1, NId::vy);
      vy_z = vy_z / (2*cell_sizes[2]);

      amrex::Real vz_x = mf_array(i+1, j, k, NId::vz) - mf_array(i-1, j, k, NId::vz);
      vz_x = vz_x / (2*cell_sizes[0]);
      amrex::Real vz_y = mf_array(i, j+1, k, NId::vz) - mf_array(i, j-1, k, NId::vz);
      vz_y = vz_y / (2*cell_sizes[1]);
      amrex::Real vz_z = mf_array(i, j, k+1, NId::vz) - mf_array(i, j, k-1, NId::vz);
      vz_z = vz_z / (2*cell_sizes[2]);


      // Second Derivatives of the derivatives
      //divide by h² is instable
      amrex::Real vx_xx = mf_array(i-1, j, k, NId::vx) - 2 * mf_array(i, j, k, NId::vx) + mf_array(i+1, j, k, NId::vx);
      vx_xx = vx_xx / (cell_sizes[0]);
      amrex::Real vx_yy = mf_array(i, j-1, k, NId::vx) - 2 * mf_array(i, j, k, NId::vx) + mf_array(i, j+1, k, NId::vx);
      vx_yy = vx_yy / (cell_sizes[1]);
      amrex::Real vx_zz = mf_array(i, j, k-1, NId::vx) - 2 * mf_array(i, j, k, NId::vx) + mf_array(i, j, k+1, NId::vx);
      vx_zz = vx_zz / (cell_sizes[2]);

      amrex::Real vy_xx = mf_array(i-1, j, k, NId::vy) - 2 * mf_array(i, j, k, NId::vy) + mf_array(i+1, j, k, NId::vy);
      vy_xx = vy_xx / (cell_sizes[0]);
      amrex::Real vy_yy = mf_array(i, j-1, k, NId::vy) - 2 * mf_array(i, j, k, NId::vy) + mf_array(i, j+1, k, NId::vy);
      vy_yy = vy_yy / (cell_sizes[1]);
      amrex::Real vy_zz = mf_array(i, j, k-1, NId::vy) - 2 * mf_array(i, j, k, NId::vy) + mf_array(i, j, k+1, NId::vy);
      vy_zz = vy_zz / (cell_sizes[2]);

      amrex::Real vz_xx = mf_array(i-1, j, k, NId::vz) - 2 * mf_array(i, j, k, NId::vz) + mf_array(i+1, j, k, NId::vz);
      vz_xx = vz_xx / (cell_sizes[0]);
      amrex::Real vz_yy = mf_array(i, j-1, k, NId::vz) - 2 * mf_array(i, j, k, NId::vz) + mf_array(i, j+1, k, NId::vz);
      vz_yy = vz_yy / (cell_sizes[1]);
      amrex::Real vz_zz = mf_array(i, j, k-1, NId::vz) - 2 * mf_array(i, j, k, NId::vz) + mf_array(i, j, k+1, NId::vz);
      vz_zz = vz_zz / (cell_sizes[2]);

      //calculates the forces induced by the drag
      amrex::Real f_drag_x = m_viscosity * (vx_xx + vx_yy + vx_zz);
      amrex::Real f_drag_y = m_viscosity * (vy_xx + vy_yy + vy_zz);
      amrex::Real f_drag_z = m_viscosity * (vz_xx + vz_yy + vz_zz);

      ////// Calculate Momentum Predictor (H)
      mf_array(i, j, k, NId::Hx) = /*- mf_array(i, j, k, NId::dpdx) / m_density +*/ f_drag_x / m_reynolds;
      mf_array(i, j, k, NId::Hy) = /*- mf_array(i, j, k, NId::dpdy) / m_density + */f_drag_y / m_reynolds;
      mf_array(i, j, k, NId::Hz) = /*- mf_array(i, j, k, NId::dpdz) / m_density +*/ f_drag_z / m_reynolds /*- mf_array(i, j, k, NId::m) * m_gravity*/;


      ////// Calculate u*
      mf_array(i, j, k, NId::vx_star) = mf_array(i, j, k, NId::vx) + dt * mf_array(i, j, k, NId::Hx);
      mf_array(i, j, k, NId::vy_star) = mf_array(i, j, k, NId::vy) + dt * mf_array(i, j, k, NId::Hy);
      mf_array(i, j, k, NId::vz_star) = mf_array(i, j, k, NId::vz) + dt * mf_array(i, j, k, NId::Hz);


    });
  }

  m_mf_node.FillBoundary();

  //amrex::MultiFab mf_pressure_correction = SolvePressurePoisson();
  /*for(amrex::MFIter mfi(m_mf_cell); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& p_corr_poisson = mf_pressure_correction.array(mfi);
    const amrex::Array4<amrex::Real>& p_corr_multifab = m_mf_cell.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      p_corr_multifab(i, j, k, CId::p_corr) = p_corr_poisson(i, j, k, 0);
      p_corr_multifab(i, j, k, CId::p) += p_corr_multifab(i, j, k, CId::p_corr);
    });
  }*/

  m_mf_node.FillBoundary();

  compute_dp_dx(CId::p_corr, NId::dpdx_corr);
  compute_dp_dy(CId::p_corr, NId::dpdy_corr);
  compute_dp_dz(CId::p_corr, NId::dpdz_corr);

  m_mf_node.FillBoundary();

    for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = m_mf_node.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      mf_array(i, j, k, NId::fx) = mf_array(i, j, k, NId::Hx) /*- mf_array(i, j, k, NId::dpdx_corr)*/;
      mf_array(i, j, k, NId::fy) = mf_array(i, j, k, NId::Hy) /*- mf_array(i, j, k, NId::dpdy_corr)*/;
      mf_array(i, j, k, NId::fz) = mf_array(i, j, k, NId::Hz) /*- mf_array(i, j, k, NId::dpdz_corr)*/;
    });
  }
}

void Application::compute_dp_dx(int pressure_index, int gradient_index){
    for(amrex::MFIter mfi(m_mf_cell); mfi.isValid(); ++mfi)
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

      const amrex::Array4<amrex::Real>& na = m_mf_node.array(mfi);
      const amrex::Array4<amrex::Real>& ca = m_mf_cell.array(mfi);

      //TODO
      amrex::Real dx = m_gm.CellSizeArray()[0];

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, gradient_index)  = 0.25 * (ca(i+1, j, k, pressure_index) - ca(i, j, k, pressure_index))/dx;
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j+1, k, pressure_index) - ca(i, j+1, k, pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j, k+1, pressure_index) - ca(i, j, k+1, pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j, k+1, pressure_index) - ca(i, j, k+1, pressure_index))/dx; 
      });
    }
}


void Application::compute_dp_dy(int pressure_index, int gradient_index){
    for(amrex::MFIter mfi(m_mf_cell); mfi.isValid(); ++mfi)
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

      const amrex::Array4<amrex::Real>& na = m_mf_node.array(mfi);
      const amrex::Array4<amrex::Real>& ca = m_mf_cell.array(mfi);

      //TODO
      amrex::Real dx = m_gm.CellSizeArray()[1];

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, gradient_index)  = 0.25 * (ca(i  , j+1, k  , pressure_index) - ca(i  , j  , k  , pressure_index))/dx;
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j+1, k  , pressure_index) - ca(i+1, j  , k  , pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i  , j+1, k+1, pressure_index) - ca(i  , j  , k+1, pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j+1, k+1, pressure_index) - ca(i+1, j  , k+1, pressure_index))/dx; 
      });
    }
}


void Application::compute_dp_dz(int pressure_index, int gradient_index){
    for(amrex::MFIter mfi(m_mf_cell); mfi.isValid(); ++mfi)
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

      const amrex::Array4<amrex::Real>& na = m_mf_node.array(mfi);
      const amrex::Array4<amrex::Real>& ca = m_mf_cell.array(mfi);

      //TODO
      amrex::Real dx = m_gm.CellSizeArray()[2];

      amrex::ParallelFor(fullbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
	    na(i+1, j+1, k+1, gradient_index)  = 0.25 * (ca(i  , j  , k+1, pressure_index) - ca(i  , j  , k  , pressure_index))/dx;
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j  , k+1, pressure_index) - ca(i+1, j  , k  , pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i  , j+1, k+1, pressure_index) - ca(i  , j+1, k  , pressure_index))/dx; 
	    na(i+1, j+1, k+1, gradient_index) += 0.25 * (ca(i+1, j+1, k+1, pressure_index) - ca(i+1, j+1, k  , pressure_index))/dx; 
      });
    }
}

void Application::ClearGrid()
{
  m_mf_node.setVal(0.0);
  m_mf_cell.setVal(0.0);
}


void Application::apply_ranks()
{
  for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_node = m_mf_node.array(mfi);

    int rank = amrex::ParallelDescriptor::MyProc();
    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      mf_node(i, j, k, NId::rank) = rank;
    });
  }
}
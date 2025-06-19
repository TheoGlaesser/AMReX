#pragma once
#include <AMReX.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include "GMRES_Poisson.H"

struct NId // Node Centered Indexes
{
  enum {
    m = 0,
    Px, Py, Pz,
    vx, vy, vz,
    fx, fy, fz,
    nattribs
  };
};

struct CId // Cell Centered Indexes
{
  enum {
    p = 0,
    p_corr,
    nattribs
  };
};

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
   amrex::MultiFab SolvePressurePoisson();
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
    int const number_of_components = GIdx::nattribs;
    int const number_of_particle_components = PIdx::nattribs;
    int const number_of_ghost_cells = 1;

    // time
    public:
    amrex::Real dt = 0.001;
    amrex::Real stop_time = 10;
    int max_step = 1000;

    // Problem Specific
    private:
    amrex::Real material_mu = 1.0;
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
  m_mf_node = amrex::MultiFab(m_ba_node, m_dm, NId::nattribs, number_of_ghost_cells);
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
  pp.query("mu", material_mu);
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
    amrex::RealBox domain({-1.0, -1.0, -1.0}, {-0.5, 1.0, 0.5});
    starting_positions = ParticleListGrid(domain, {static_cast<int>(std::ceil(number_of_particles * 0.25)), number_of_particles, number_of_particles});
  }
}

amrex::MultiFab Application::SolvePressurePoisson()
{
  amrex::MultiFab rhs(m_ba_cell, m_dm, 1, 0);
  amrex::MultiFab sol(m_ba_cell, m_dm, 1, 0);

  std::cout << NId::vx << "\n";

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
      rhs_array(i, j, k, 1)  = 0.25 * (node_array(i+1, j  , k  , NId::vx) - node_array(i, j  , k  , NId::vx))/dx;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j+1, k  , NId::vx) - node_array(i, j+1, k  , NId::vx))/dx;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j  , k+1, NId::vx) - node_array(i, j  , k+1, NId::vx))/dx;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j+1, k+1, NId::vx) - node_array(i, j+1, k+1, NId::vx))/dx;

      // dv_dy
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i  , j+1, k  , NId::vy) - node_array(i  , j, k  , NId::vy))/dy;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j+1, k  , NId::vy) - node_array(i+1, j, k  , NId::vy))/dy;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i  , j+1, k+1, NId::vy) - node_array(i  , j, k+1, NId::vy))/dy;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j+1, k+1, NId::vy) - node_array(i+1, j, k+1, NId::vy))/dy;

      // dw_dz
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i  , j  , k+1, NId::vz) - node_array(i  , j  , k, NId::vz))/dz;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j  , k+1, NId::vz) - node_array(i+1, j  , k, NId::vz))/dz;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i  , j+1, k+1, NId::vz) - node_array(i  , j+1, k, NId::vz))/dz;
      rhs_array(i, j, k, 1) += 0.25 * (node_array(i+1, j+1, k+1, NId::vz) - node_array(i+1, j+1, k, NId::vz))/dz;
    });
  }

  GMRESPOISSON gmres_poisson(m_ba_cell,m_dm,m_gm);
  // initial guess
  sol.setVal(0.);

  int use_precond = 0; // TODO make available in input file
  gmres_poisson.usePrecond(use_precond);
  gmres_poisson.setVerbose(2);
  gmres_poisson.solve(sol, rhs, 1.e-12, 0.);

  return sol;
}


void Application::CalculateOnGrid()
{
  amrex::MultiFab & mf = m_mf_node;
  amrex::Real consts_mu = this->material_mu;

  // Calculate Velocity
  for(amrex::MFIter mfi(mf); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = mf.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      if (std::abs(mf_array(i, j, k, GIdx::m)) <= std::numeric_limits<amrex::Real>::epsilon()) return;
      mf_array(i, j, k, GIdx::vx) = mf_array(i, j, k, GIdx::Px) / mf_array(i, j, k, GIdx::m);
      mf_array(i, j, k, GIdx::vy) = mf_array(i, j, k, GIdx::Py) / mf_array(i, j, k, GIdx::m);
      mf_array(i, j, k, GIdx::vz) = mf_array(i, j, k, GIdx::Pz) / mf_array(i, j, k, GIdx::m);
    });
  }

  amrex::MultiFab mf_pressure_correction = SolvePressurePoisson();
  // DEBUG
  static int step = 0;
  amrex::Vector<std::string> labels = {"pressure_corr"};
  amrex::WriteSingleLevelPlotfile(amrex::Concatenate("poisson/plt", step, 5), mf_pressure_correction, labels, m_gm, step, step);
  step++;

  // Calculate Forces
  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> cell_sizes = m_gm.CellSizeArray();
  for(amrex::MFIter mfi(mf); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = mf.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {

      amrex::Real vx = mf_array(i, j, k, GIdx::vx);
      amrex::Real vy = mf_array(i, j, k, GIdx::vy);
      amrex::Real vz = mf_array(i, j, k, GIdx::vz);

      //First Derivatives of the mass
      //the first derivatives do not consider the masses at the point where we evaluate the derivative.
      //Therefore we could get problems for very specific problems
      amrex::Real m_x = mf_array(i+1, j, k, GIdx::m) - mf_array(i-1, j, k, GIdx::m);
      m_x = m_x / (2 * cell_sizes[0]);
      amrex::Real m_y = mf_array(i, j+1, k, GIdx::m) - mf_array(i, j-1, k, GIdx::m);
      m_y = m_y / (2 * cell_sizes[1]);
      amrex::Real m_z = mf_array(i, j, k+1, GIdx::m) - mf_array(i, j, k-1, GIdx::m);
      m_z = m_z / (2 * cell_sizes[2]);

      // First Derivatives of the velocities
      //the first derivatives do not consider the velocity at the point where we evaluate the derivative.
      //Therefore we could get problems for very specific problems
      amrex::Real vx_x = mf_array(i+1, j, k, GIdx::vx) - mf_array(i-1, j, k, GIdx::vx);
      vx_x = vx_x / (2*cell_sizes[0]);
      amrex::Real vx_y = mf_array(i, j+1, k, GIdx::vx) - mf_array(i, j-1, k, GIdx::vx);
      vx_y = vx_y / (2*cell_sizes[1]);
      amrex::Real vx_z = mf_array(i, j, k+1, GIdx::vx) - mf_array(i, j, k-1, GIdx::vx);
      vx_z = vx_z / (2*cell_sizes[2]);

      amrex::Real vy_x = mf_array(i+1, j, k, GIdx::vy) - mf_array(i-1, j, k, GIdx::vy);
      vy_x = vy_x / (2*cell_sizes[0]);
      amrex::Real vy_y = mf_array(i, j+1, k, GIdx::vy) - mf_array(i, j-1, k, GIdx::vy);
      vy_y = vy_y / (2*cell_sizes[1]);
      amrex::Real vy_z = mf_array(i, j, k+1, GIdx::vy) - mf_array(i, j, k-1, GIdx::vy);
      vy_z = vy_z / (2*cell_sizes[2]);

      amrex::Real vz_x = mf_array(i+1, j, k, GIdx::vz) - mf_array(i-1, j, k, GIdx::vz);
      vz_x = vz_x / (2*cell_sizes[0]);
      amrex::Real vz_y = mf_array(i, j+1, k, GIdx::vz) - mf_array(i, j-1, k, GIdx::vz);
      vz_y = vz_y / (2*cell_sizes[1]);
      amrex::Real vz_z = mf_array(i, j, k+1, GIdx::vz) - mf_array(i, j, k-1, GIdx::vz);
      vz_z = vz_z / (2*cell_sizes[2]);


      // Second Derivatives of the derivatives
      //divide by h² is instable
      amrex::Real vx_xx = mf_array(i-1, j, k, GIdx::vx) - 2 * mf_array(i, j, k, GIdx::vx) + mf_array(i+1, j, k, GIdx::vx);
      vx_xx = vx_xx / (cell_sizes[0]);
      amrex::Real vx_yy = mf_array(i, j-1, k, GIdx::vx) - 2 * mf_array(i, j, k, GIdx::vx) + mf_array(i, j+1, k, GIdx::vx);
      vx_yy = vx_yy / (cell_sizes[1]);
      amrex::Real vx_zz = mf_array(i, j, k-1, GIdx::vx) - 2 * mf_array(i, j, k, GIdx::vx) + mf_array(i, j, k+1, GIdx::vx);
      vx_zz = vx_zz / (cell_sizes[2]);

      amrex::Real vy_xx = mf_array(i-1, j, k, GIdx::vy) - 2 * mf_array(i, j, k, GIdx::vy) + mf_array(i+1, j, k, GIdx::vy);
      vy_xx = vy_xx / (cell_sizes[0]);
      amrex::Real vy_yy = mf_array(i, j-1, k, GIdx::vy) - 2 * mf_array(i, j, k, GIdx::vy) + mf_array(i, j+1, k, GIdx::vy);
      vy_yy = vy_yy / (cell_sizes[1]);
      amrex::Real vy_zz = mf_array(i, j, k-1, GIdx::vy) - 2 * mf_array(i, j, k, GIdx::vy) + mf_array(i, j, k+1, GIdx::vy);
      vy_zz = vy_zz / (cell_sizes[2]);

      amrex::Real vz_xx = mf_array(i-1, j, k, GIdx::vz) - 2 * mf_array(i, j, k, GIdx::vz) + mf_array(i+1, j, k, GIdx::vz);
      vz_xx = vz_xx / (cell_sizes[0]);
      amrex::Real vz_yy = mf_array(i, j-1, k, GIdx::vz) - 2 * mf_array(i, j, k, GIdx::vz) + mf_array(i, j+1, k, GIdx::vz);
      vz_yy = vz_yy / (cell_sizes[1]);
      amrex::Real vz_zz = mf_array(i, j, k-1, GIdx::vz) - 2 * mf_array(i, j, k, GIdx::vz) + mf_array(i, j, k+1, GIdx::vz);
      vz_zz = vz_zz / (cell_sizes[2]);


/*       //calculates the forces induced by the 
      amrex::Real volume=1;// cell_sizes[0]*cell_sizes[1]*cell_sizes[2];
      amrex::Real pressure_coefficent= 0;
      amrex::Real f_pressure_x = pressure_coefficent*m_x/volume;
      amrex::Real f_pressure_y = pressure_coefficent*m_y/volume;
      amrex::Real f_pressure_z = pressure_coefficent*m_z/volume;
      //f_pressure_x = 0;
      //f_pressure_y = 0;
      //f_pressure_z = 0; */

      //calculates the forces induced by the drag
      amrex::Real f_drag_x = consts_mu * (vx_xx + vx_yy + vx_zz);
      amrex::Real f_drag_y = consts_mu * (vy_xx + vy_yy + vy_zz);
      amrex::Real f_drag_z = consts_mu * (vz_xx + vz_yy + vz_zz);

/*       //calculates the forces induced by the convection of the momentum
      //may create instabilities with explicit timesteps -> consider CFL condition and maybe take smaller timesteps
      amrex::Real f_convection_x = vx * vx_x + vy * vx_y + vz * vx_z;
      amrex::Real f_convection_y = vx * vy_x + vy * vy_y + vz * vy_z;
      amrex::Real f_convection_z = vx * vz_x + vy * vz_y + vz * vz_z;
      //f_convection_x = 0;
      //f_convection_y = 0;
      //f_convection_z = 0; */

      mf_array(i, j, k, GIdx::fx) = f_drag_x;
      mf_array(i, j, k, GIdx::fy) = f_drag_y;
      mf_array(i, j, k, GIdx::fz) = f_drag_z; // - mf_array(i, j, k, GIdx::m) * consts_g;
    });
  }
}

void Application::ClearGrid()
{
  for(amrex::MFIter mfi(m_mf_node); mfi.isValid(); ++mfi)
  {
    const amrex::Box& box = mfi.validbox();
    const amrex::Array4<amrex::Real>& mf_array = m_mf_node.array(mfi);

    amrex::ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
      for(int l = 0; l < GIdx::nattribs; l++)
        mf_array(i, j, k, l) = 0;
    });
  }
}

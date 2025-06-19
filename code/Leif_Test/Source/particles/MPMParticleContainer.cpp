#include "particles/MPMParticleContainer.H"
#include "HatFunction.h"

#include <iomanip>

using namespace amrex;
//using HatFunction = std::function<amrex::Real(const amrex::Real&, const amrex::Real&, const amrex::Real&)>;
typedef amrex::Real (* HatFunction)(const amrex::Real&, const amrex::Real&, const amrex::Real&);

template <typename P>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void interpolate_grid_to_particle (P const& p, 
                      amrex::Real& particle_data, 
                      amrex::Array4<amrex::Real const> const& mf_array,
                      int component,
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> const& domain_coords_low, 
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM>const& inv_cell_sizes,
                      HatFunction hat_function, bool cell = false)
{
    amrex::Real coord_corr = 0.5 * cell; // shift if data is cell centerd
    amrex::Real lx = (p.pos(0) - domain_coords_low[0]) * inv_cell_sizes[0];
    amrex::Real ly = (p.pos(1) - domain_coords_low[1]) * inv_cell_sizes[1];
    amrex::Real lz = (p.pos(2) - domain_coords_low[2]) * inv_cell_sizes[2];

    int i = static_cast<int>(amrex::Math::floor(lx - coord_corr));
    int j = static_cast<int>(amrex::Math::floor(ly - coord_corr));
    int k = static_cast<int>(amrex::Math::floor(lz - coord_corr));

    amrex::Real wx_hi = lx - i;
    amrex::Real wy_hi = ly - j;
    amrex::Real wz_hi = lz - k;

    amrex::Real wx_lo = amrex::Real(1.0) - wx_hi;
    amrex::Real wy_lo = amrex::Real(1.0) - wy_hi;
    amrex::Real wz_lo = amrex::Real(1.0) - wz_hi;

    particle_data = hat_function(wx_lo,wy_lo,wz_lo)*mf_array(i,   j  ,k, component) +
                    hat_function(wx_lo,wy_hi,wz_lo)*mf_array(i,   j+1,k, component) +
                    hat_function(wx_hi,wy_lo,wz_lo)*mf_array(i+1, j  ,k, component) +
                    hat_function(wx_hi,wy_hi,wz_lo)*mf_array(i+1, j+1,k, component) +

                    hat_function(wx_lo,wy_lo,wz_hi)*mf_array(i,   j  ,k+1, component) +
                    hat_function(wx_lo,wy_hi,wz_hi)*mf_array(i,   j+1,k+1, component) +
                    hat_function(wx_hi,wy_lo,wz_hi)*mf_array(i+1, j  ,k+1, component) +
                    hat_function(wx_hi,wy_hi,wz_hi)*mf_array(i+1, j+1,k+1, component);
}

template <typename P>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void interpolate_particle_to_grid (P const& p, amrex::Real& particle_data,
                      amrex::Array4<amrex::Real> const& mf_array,
                      int component_index,
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> const& domain_coords_low,
                      amrex::GpuArray<amrex::Real,AMREX_SPACEDIM> const& inv_cell_sizes,
                      HatFunction hat_function, bool cell = false)
{
    amrex::Real coord_corr = 0.5 * cell; // shift if data is cell centerd
    amrex::Real lx = (p.pos(0) - domain_coords_low[0]) * inv_cell_sizes[0];
    amrex::Real ly = (p.pos(1) - domain_coords_low[1]) * inv_cell_sizes[1];
    amrex::Real lz = (p.pos(2) - domain_coords_low[2]) * inv_cell_sizes[2];

    int i = static_cast<int>(amrex::Math::floor(lx - coord_corr));
    int j = static_cast<int>(amrex::Math::floor(ly - coord_corr));
    int k = static_cast<int>(amrex::Math::floor(lz - coord_corr));

    amrex::Real wx_hi = lx - i;
    amrex::Real wy_hi = ly - j;
    amrex::Real wz_hi = lz - k;

    amrex::Real wx_lo = amrex::Real(1.0) - wx_hi;
    amrex::Real wy_lo = amrex::Real(1.0) - wy_hi;
    amrex::Real wz_lo = amrex::Real(1.0) - wz_hi;

    amrex::Real w[8] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}; 
    w[0] = hat_function(wx_lo, wy_lo, wz_lo);   // Index i,k,j = low, Index i+1,k+1,j+1 = high
    w[1] = hat_function(wx_hi, wy_lo, wz_lo);
    w[2] = hat_function(wx_lo, wy_hi, wz_lo);
    w[3] = hat_function(wx_hi, wy_hi, wz_lo);
    w[4] = hat_function(wx_lo, wy_lo, wz_hi);
    w[5] = hat_function(wx_hi, wy_lo, wz_hi);
    w[6] = hat_function(wx_lo, wy_hi, wz_hi);
    w[7] = hat_function(wx_hi, wy_hi, wz_hi);


    mf_array(i, j, k, component_index) += w[0] * particle_data;      //      1 ----- 3   Cell corners at k= k
    mf_array(i+1, j, k, component_index) += w[1] * particle_data;    //      |\      |\               /
    mf_array(i, j+1, k, component_index) += w[2] * particle_data;    //      | \     | \              /
    mf_array(i+1, j+1, k, component_index) += w[3] * particle_data;  //      2 -\--- 4  \                 /
                                                                 //     \  \    \   \                /
    mf_array(i, j, k+1, component_index) += w[4] * particle_data;      //      \  5 ---\- 7   Cell corners k = k+1
    mf_array(i+1, j, k+1, component_index) += w[5] * particle_data;    //       \ |     \ |
    mf_array(i, j+1, k+1, component_index) += w[6] * particle_data;    //        \|      \|
    mf_array(i+1, j+1, k+1, component_index) += w[7] * particle_data;  //         6 ----- 8 
}


void MPMParticleContainer::SpawnParticlesCustom (const std::vector<std::array<amrex::Real,3>>& custom_positions) {

    if ( ParallelDescriptor::MyProc() ==  ParallelDescriptor::IOProcessorNumber()  ) {

        for(int i = 0; i < custom_positions.size(); i++) {
            ParticleType p;

            p.id()   = ParticleType::NextID();
            p.cpu()  = ParallelDescriptor::MyProc();

            p.pos(0) = custom_positions[i][0];
            p.pos(1) = custom_positions[i][1];
            p.pos(2) = custom_positions[i][2];

            std::array<ParticleReal,PIdx::nattribs> attribs;
            attribs[PIdx::m]  = 1;
            attribs[PIdx::vx] = 1; // RandomNormal(0.0, 0.25);
            attribs[PIdx::vy] = 0; // RandomNormal(0.0, 0.25);
            attribs[PIdx::vz] = 0; // RandomNormal(0.0, 0.25);
            attribs[PIdx::fx] = 0;
            attribs[PIdx::fy] = 0;
            attribs[PIdx::fz] = 0;

            // Add to level 0, grid 0, and tile 0
            // Redistribute() will move it to the proper place.
            std::pair<int,int> key {0,0};
            ParticleTileType& particle_tile = GetParticles(0)[key];

            particle_tile.push_back(p);
            particle_tile.push_back_real(attribs);
        } 
        
    }

    Redistribute();
/*     const DistributionMapping& dmap = this->ParticleDistributionMap(0);
    // std::cout << "dmap= " <<dmap << std::endl;
    for (int i = 0; i < dmap.size(); ++i) {
        amrex::Print() << "Grid " << i << " assigned to rank " << dmap[i] << std::endl;
    } */
}



void
MPMParticleContainer::
GridToParticle (amrex::MultiFab &mf_node, amrex::MultiFab &mf_cell) {
    const Geometry& gm = m_gdb->Geom(0); // Get Geometry
    mf_node.FillBoundary(gm.periodicity());
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> domain_coords_low = gm.ProbLoArray();
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> inv_cell_sizes = gm.InvCellSizeArray();

    for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
        auto& particles = pti.GetArrayOfStructs();
        auto p_ptr = particles().data();
        const Long np  = pti.numParticles();

        auto& attribs = pti.GetAttribs();
        auto particle_data_array_fx = attribs[PIdx::fx].data();
        auto particle_data_array_fy = attribs[PIdx::fy].data();
        auto particle_data_array_fz = attribs[PIdx::fz].data();
        auto particle_data_array_p = attribs[PIdx::p].data();

        const auto& mf_array_node = mf_node[pti].array();
        const auto& mf_array_cell = mf_cell[pti].array();

        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
                                    interpolate_grid_to_particle(p_ptr[i], particle_data_array_fx[i],
                                        mf_array_node, NId::fx, domain_coords_low, inv_cell_sizes, linear_hat_function_3D);
                                    interpolate_grid_to_particle(p_ptr[i], particle_data_array_fy[i],
                                        mf_array_node, NId::fy, domain_coords_low, inv_cell_sizes, linear_hat_function_3D);
                                    interpolate_grid_to_particle(p_ptr[i], particle_data_array_fz[i],
                                        mf_array_node, NId::fz, domain_coords_low, inv_cell_sizes, linear_hat_function_3D);
                                    interpolate_grid_to_particle(p_ptr[i], particle_data_array_p[i],
                                        mf_array_cell, CId::p, domain_coords_low, inv_cell_sizes, linear_hat_function_3D, true);
        });
    }
}

void
MPMParticleContainer::
ParticleToGrid (amrex::MultiFab &mf_node, amrex::MultiFab &mf_cell) {
    const Geometry& gm = m_gdb->Geom(0); // Get Geometry
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> domain_coords_low = gm.ProbLoArray();
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> cell_sizes = gm.InvCellSizeArray();

    for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
        auto& particles = pti.GetArrayOfStructs();
        auto p_ptr = particles().data();
        const Long np  = pti.numParticles();

        auto& attribs = pti.GetAttribs();
        auto particle_data_array_m = attribs[PIdx::m].data();
        auto particle_data_array_Px = attribs[PIdx::Px].data();
        auto particle_data_array_Py = attribs[PIdx::Py].data();
        auto particle_data_array_Pz = attribs[PIdx::Pz].data();
        auto particle_data_array_p = attribs[PIdx::p].data();

        const auto& mf_array_node = mf_node[pti].array();
        const auto& mf_array_cell = mf_cell[pti].array();

        amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
              interpolate_particle_to_grid(p_ptr[i], particle_data_array_m[i],
              mf_array_node, NId::m, domain_coords_low, cell_sizes, linear_hat_function_3D);
              interpolate_particle_to_grid(p_ptr[i], particle_data_array_Px[i],
              mf_array_node, NId::Px, domain_coords_low, cell_sizes, linear_hat_function_3D);
              interpolate_particle_to_grid(p_ptr[i], particle_data_array_Py[i],
              mf_array_node, NId::Py, domain_coords_low, cell_sizes, linear_hat_function_3D);
              interpolate_particle_to_grid(p_ptr[i], particle_data_array_Pz[i],
              mf_array_node, NId::Pz, domain_coords_low, cell_sizes, linear_hat_function_3D);
              interpolate_particle_to_grid(p_ptr[i], particle_data_array_p[i],
              mf_array_cell, CId::p, domain_coords_low, cell_sizes, linear_hat_function_3D, true);
        });
    }
    mf_node.SumBoundary(1, 1, gm.periodicity());
}

void MPMParticleContainer::writeParticles(const int n)                                                                                         
{                                                   
    BL_PROFILE("MPMParticleContainer::writeParticles");
    const std::string& pltfile = amrex::Concatenate("plots/particle", n, 5);
    this->WritePlotFile(pltfile, "particles", PIdx::labels);
}


void MPMParticleContainer::updateParticles(amrex::Real dt, amrex::Geometry& gm, const amrex::Array<int,3>& bc_hi, const amrex::Array<int,3>& bc_lo) {
  amrex::Real consts_g = 9.81;
  std::cout << "bc_high: " << bc_hi << "\n" << "bc_lo: " << bc_lo << "\n";

  for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
    auto& particles = pti.GetArrayOfStructs();
    auto p_ptr = particles().data();
    const Long np  = pti.numParticles();

    auto& attribs = pti.GetAttribs();
    auto particle_m_array = attribs[PIdx::m].data();
    auto particle_vx_array = attribs[PIdx::vx].data();
    auto particle_vy_array = attribs[PIdx::vy].data();
    auto particle_vz_array = attribs[PIdx::vz].data();
    auto particle_fx_array = attribs[PIdx::fx].data();
    auto particle_fy_array = attribs[PIdx::fy].data();
    auto particle_fz_array = attribs[PIdx::fz].data();

/*     // Add Gravity Force
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
          particle_fz_array[i] -=  particle_m_array[i] * consts_g;
    }); */

    // Update Velocity
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
          particle_vx_array[i] += (particle_fx_array[i] / particle_m_array[i]) * dt;
          particle_vy_array[i] += (particle_fy_array[i] / particle_m_array[i]) * dt;
          particle_vz_array[i] += (particle_fz_array[i] / particle_m_array[i]) * dt;
    });

    // Clamp Velocity for Debug purposes
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
          amrex::Real max_velocity = 1;
          if(particle_vx_array[i] > max_velocity) {
            particle_vx_array[i] = max_velocity;
          }
          if(particle_vx_array[i] < -max_velocity) {
            particle_vx_array[i] = -max_velocity;
          }
          if(particle_vy_array[i] > max_velocity) {
            particle_vy_array[i] = max_velocity;
          }
          if(particle_vy_array[i] < -max_velocity) {
            particle_vy_array[i] = -max_velocity;
          }
          if(particle_vz_array[i] > max_velocity) {
            particle_vz_array[i] = max_velocity;
          }
          if(particle_vz_array[i] < -max_velocity) {
            particle_vz_array[i] = -max_velocity;
          }
    });

    // std::cout << "grid:" << pti.index() << "";
    // Update Positions
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
          p_ptr[i].pos(0) += (particle_vx_array[i] * dt);
          p_ptr[i].pos(1) += (particle_vy_array[i] * dt);
          p_ptr[i].pos(2) += (particle_vz_array[i] * dt);
    });

    // Bounce Code Here 
    const amrex::Real consts_bounce = 0.8;
    const amrex::Real eps = std::numeric_limits<amrex::Real>::epsilon() * 10;
    const amrex::Box& domain = gm.Domain();
    const amrex::RealBox& real_box = gm.ProbDomain();

    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
           Real vel_out[AMREX_SPACEDIM] = {particle_vx_array[i], particle_vy_array[i], particle_vz_array[i]};
           bool modify_pos = false;

            if (p_ptr[i].pos(0) < real_box.lo(0)) {
                modify_pos = apply_bc(bc_lo[0], vel_out, consts_bounce);

                if(modify_pos) {
                  p_ptr[i].pos(0) = real_box.lo(0) - eps;
                }
             }

            else if(p_ptr[i].pos(0) > real_box.hi(0)) {
                modify_pos = apply_bc(bc_hi[0], vel_out, consts_bounce);

                if(modify_pos) {
                  p_ptr[i].pos(0) = real_box.hi(0) - eps;
                }
            }

            if (p_ptr[i].pos(1) < real_box.lo(1)) {
                modify_pos = apply_bc(bc_lo[1], vel_out, consts_bounce);
                if(modify_pos) {
                  p_ptr[i].pos(1) = real_box.lo(1) - eps;
                }
            }

            else if(p_ptr[i].pos(1) > real_box.hi(1)) {
                modify_pos = apply_bc(bc_hi[1], vel_out, consts_bounce);
                if(modify_pos) {
                  p_ptr[i].pos(1) = real_box.hi(1) - eps;
                } 
            }

            if (p_ptr[i].pos(2) < real_box.lo(2)) {
                modify_pos = apply_bc(bc_lo[2], vel_out, consts_bounce);
                if(modify_pos) {
                  p_ptr[i].pos(2) = real_box.lo(2) - eps;
                } 
            }

            else if(p_ptr[i].pos(2) > real_box.hi(2)) {
                modify_pos = apply_bc(bc_hi[2], vel_out, consts_bounce);
                if(modify_pos) {
                  p_ptr[i].pos(2) = real_box.hi(2) - eps;
                }
            }
  
            particle_vx_array[i] = vel_out[0];
            particle_vy_array[i] = vel_out[1];
            particle_vz_array[i] = vel_out[2];
         });
  }


  // Check if NaN
  for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
    auto& particles = pti.GetArrayOfStructs();
    const int n = pti.numParticles();
    for (int i = 0; i < n; ++i) {
        auto& p = particles[i];
        if (std::isnan(p.pos(0)) || std::isnan(p.pos(1)) || std::isnan(p.pos(2))) {
            amrex::Abort("Ungültige Partikelposition (NaN) ( Unser Fehler ).");
        }
        if (!std::isfinite(p.pos(0)) || !std::isfinite(p.pos(1)) || !std::isfinite(p.pos(2))) {
            amrex::Abort("Ungültige Partikelposition (Inf) ( Unser Fehler ).");
        }
    }
  }

  Redistribute();
}  


AMREX_GPU_DEVICE AMREX_FORCE_INLINE
bool MPMParticleContainer::apply_bc(int bc, Real vel_out[AMREX_SPACEDIM], amrex::Real consts_bounce)
{
    bool modify_pos=false;

    if(bc==1) //NOSLIPWALL
    {
        modify_pos=true;
        vel_out[0]=0;
        vel_out[1]=0;
        vel_out[2]=0;
    }

    else if(bc==2) //SLIPWALL
    {
    	//normal is into the domain
        modify_pos=true;
        vel_out[0]*= - consts_bounce;
        vel_out[1]*= - consts_bounce;
        vel_out[2]*= - consts_bounce;
    }

    else if(bc==0) //nothing to do if periodic/outflow
    {
    }

    else
    {
    	amrex::Abort("\nUnknown boundary condition");
    }
    return modify_pos;
}


void MPMParticleContainer::CalculateOnParticles()
{
  for (MPMParIter pti(*this, 0); pti.isValid(); ++pti) {
    auto& particles = pti.GetArrayOfStructs();
    auto p_ptr = particles().data();
    const Long np  = pti.numParticles();

    auto& attribs = pti.GetAttribs();
    auto particle_m_array = attribs[PIdx::m].data();
    auto particle_vx_array = attribs[PIdx::vx].data();
    auto particle_vy_array = attribs[PIdx::vy].data();
    auto particle_vz_array = attribs[PIdx::vz].data();
    auto particle_Px_array = attribs[PIdx::Px].data();
    auto particle_Py_array = attribs[PIdx::Py].data();
    auto particle_Pz_array = attribs[PIdx::Pz].data();
    // auto particle_fx_array = attribs[PIdx::fx].data();
    // auto particle_fy_array = attribs[PIdx::fy].data();
    // auto particle_fz_array = attribs[PIdx::fz].data();

    // Calculate Impulse
    amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE (int i) noexcept {
          particle_Px_array[i] = (particle_vx_array[i] * particle_m_array[i]);
          particle_Py_array[i] = (particle_vy_array[i] * particle_m_array[i]);
          particle_Pz_array[i] = (particle_vz_array[i] * particle_m_array[i]);
    });
  }
}

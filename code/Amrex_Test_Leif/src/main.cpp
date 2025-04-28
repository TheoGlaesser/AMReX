#include <AMReX.H>
#include <AMReX_Particles.H>

int main(int argc, char **argv) {
  amrex::Initialize(argc, argv);

  amrex::Particle<4, 0> particle;
  amrex::ParticleContainer<4, 0, 0, 0> container;

  amrex::Finalize();
  return 0;
}

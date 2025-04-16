#include <AMReX.H>
#include <AMReX_Print.H>

int main(int argc, char **argv) {
  amrex::Initialize(argc, argv);
  amrex::Print() << "Hello from amrex the big t-rex with version " << amrex::Version() << "\n";
  amrex::Finalize();
  return 0;
}

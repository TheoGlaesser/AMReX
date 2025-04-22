cmake_minimum_required(VERSION 3.18)
project(MyAMReXProject LANGUAGES C CXX Fortran)


# Compile AMReX if not already compiled
if(NOT EXISTS "${CMAKE_SOURCE_DIR}/../amrex/installdir/lib/cmake/AMReX/AMReXConfig.cmake")
	message(STATUS "AMReX not found — configuring and building AMReX...")
	execute_process(COMMAND ${CMAKE_COMMAND} -S ${CMAKE_SOURCE_DIR}/../amrex -B ${CMAKE_SOURCE_DIR}/../amrex/build
                    -DCMAKE_INSTALL_PREFIX=${CMAKE_SOURCE_DIR}/../amrex/installdir
                    -DAMReX_SPACEDIM=3
                    -DAMReX_MPI=ON
                    -DAMReX_FORTRAN=ON
                    RESULT_VARIABLE AMREX_CONFIG_RESULT)
	if(AMREX_CONFIG_RESULT)
        	message(FATAL_ERROR "Failed to configure AMReX")
    	endif()

	execute_process(COMMAND ${CMAKE_COMMAND} --build ${CMAKE_SOURCE_DIR}/../amrex/build --target install
                    RESULT_VARIABLE AMREX_BUILD_RESULT)
	if(AMREX_BUILD_RESULT)
        	message(FATAL_ERROR "Failed to build/install AMReX")
    	endif()
endif()

# Set AMReX_DIR to point to the AMReX install path
set(AMReX_DIR "../amrex/installdir/lib/cmake/AMReX")

find_package(AMReX REQUIRED)

add_executable(main main.cpp)
target_include_directories(main PRIVATE ${CMAKE_SOURCE_DIR}../amrex)
target_link_libraries(main PRIVATE AMReX::amrex)

cpp_files = $(wildcard src/*.cpp)
hpp_files = $(wildcard src/*.hpp)
o_files = $(cpp_files:src/%.cpp=build/%.o)

cflags = -L../amrex/tmp_install_dir/lib -lamrex -I../amrex/tmp_install_dir/include

build/prog: $(o_files) ../amrex/tmp_install_dir/lib/libamrex.a:
	@mkdir -p build
	g++ $+ $(cflags) -o $@

build/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	g++ -c $< $(cflags) -o $@

../amrex/tmp_install_dir/lib/libamrex.a:
	cd ../amrex && ./configure
	cd ../amrex && make -j
	cd ../amrex && make install
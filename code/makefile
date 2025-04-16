cpp_files = $(wildcard src/*.cpp)
hpp_files = $(wildcard src/*.hpp)
o_files = $(cpp_files:src/%.cpp=build/%.o)

cflags = 	-L../amrex/tmp_install_dir/lib \
		-lamrex \
		-lpthread \
		-lgfortran \
		-I../amrex/tmp_install_dir/include
CC = mpic++

build/prog: ../amrex/tmp_install_dir/lib/libamrex.a $(o_files) 
	@mkdir -p build
	$(CC) $+ $(cflags) -o $@

build/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	$(CC) -c $< $(cflags) -o $@

../amrex/tmp_install_dir/lib/libamrex.a:
	cd ../amrex && ./configure
	cd ../amrex && make -j
	cd ../amrex && make install

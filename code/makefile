cpp_files = $(wildcard src/*.cpp)
hpp_files = $(wildcard src/*.hpp)
o_files = $(cpp_files:src/%.cpp=build/%.o)

build/prog: $(o_files)
	@mkdir -p build
	g++ $+ -o $@

build/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	g++ -c $< -o $@
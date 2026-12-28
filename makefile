# Windows: run 'gmake' (supplied with Strawberry Perl) or 'mingw32-make'.
# Linux  : run 'make' (requires the freeglut development package).

ifeq ($(OS),Windows_NT)
   # Link the C++ runtime statically, so that incompatible copies of its
   # DLLs elsewhere on the PATH (eg. those supplied with Git) are not used.
   TARGET = big_bang_simulator.exe
   LIBS   = -static -lglut -lglu32 -lopengl32
else
   TARGET = big_bang_simulator
   LIBS   = -lGL -lGLU -lglut
endif

$(TARGET): main.cpp universe.cpp universe.h lib_tom_cpp/vector.h lib_tom_cpp/misc.h
	g++ -Wall -O2 -o $@ main.cpp universe.cpp $(LIBS)

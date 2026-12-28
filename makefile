# Run 'gmake' (supplied with Strawberry Perl) or 'mingw32-make'.

# Link the C++ runtime statically, so that the program needs no DLLs except those supplied with
# Windows.  The option -mwindows prevents a console window from being opened.
TARGET      = big_bang_simulator.exe
SCREENSAVER = $(TARGET:.exe=.scr)
LIBS        = -static -mwindows -lglu32 -lopengl32 -lgdi32 -lwinmm

# A screensaver is an ordinary program with a different filename extension.
all: $(TARGET) $(SCREENSAVER)

$(TARGET) $(SCREENSAVER): main.cpp universe.cpp universe.h lib_tom_cpp/vector.h lib_tom_cpp/misc.h
	g++ -Wall -O2 -o $@ main.cpp universe.cpp $(LIBS)

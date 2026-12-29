# Run 'gmake' (supplied with Strawberry Perl) or 'mingw32-make'.

# Link the C++ runtime statically, so that the program needs no DLLs except those supplied with
# Windows.  The option -mwindows prevents a console window from being opened.
# The option -fopenmp allows calculations to be shared between processor cores.
TARGET      = big_bang_simulator.exe
SCREENSAVER = $(TARGET:.exe=.scr)
LIBS        = -static -mwindows -lglu32 -lopengl32 -lgdi32 -lwinmm -lcomctl32 -luxtheme

SOURCES = main.cpp range_slider.cpp scenarios.cpp settings.cpp universe.cpp
HEADERS = range_slider.h scenarios.h settings.h settings_ids.h universe.h lib_tom_cpp/vector.h \
          lib_tom_cpp/misc.h

# A screensaver is an ordinary program with a different filename extension.
all: $(TARGET) $(SCREENSAVER)

$(TARGET) $(SCREENSAVER): $(SOURCES) $(HEADERS) settings_rc.o
	g++ -Wall -O2 -fopenmp -o $@ $(SOURCES) settings_rc.o $(LIBS)

# The option --use-temp-file avoids relying on the environment variable COMSPEC being correct.
settings_rc.o: settings.rc range_slider.h settings_ids.h
	windres --use-temp-file -o $@ settings.rc

# In Windows, run 'gmake' (supplied with Strawberry Perl) or 'mingw32-make'.
# In Linux, run 'make', or 'make deb' to create a package that can be installed.

# The option -fopenmp allows calculations to be shared between processor cores.
# The option -fno-math-errno allows square roots to be calculated two at a time.
# The option -mtune=corei7 favours processors made since 2008, but the program still runs on others.
CXXFLAGS = -Wall -O2 -fopenmp -fno-math-errno -mtune=corei7

SOURCES = gravity_grid.cpp scenarios.cpp settings.cpp universe.cpp view.cpp
HEADERS = gravity_grid.h scenarios.h settings.h universe.h view.h lib_tom_cpp/vector.h \
          lib_tom_cpp/misc.h

ifeq ($(OS),Windows_NT)

# Link the C++ runtime statically, so that the program needs no DLLs except those supplied with
# Windows.  The option -mwindows prevents a console window from being opened.
TARGET      = big_bang_simulator.exe
SCREENSAVER = $(TARGET:.exe=.scr)
LIBS        = -static -mwindows -lopengl32 -lgdi32 -lwinmm -lcomctl32 -luxtheme

SOURCES += main.cpp range_slider.cpp settings_window.cpp
HEADERS += range_slider.h settings_ids.h settings_window.h

# A screensaver is an ordinary program with a different filename extension.
all: $(TARGET) $(SCREENSAVER)

$(TARGET) $(SCREENSAVER): $(SOURCES) $(HEADERS) settings_rc.o
	g++ $(CXXFLAGS) -o $@ $(SOURCES) settings_rc.o $(LIBS)

# The option --use-temp-file avoids relying on the environment variable COMSPEC being correct.
settings_rc.o: settings.rc range_slider.h settings_ids.h
	windres --use-temp-file -o $@ settings.rc

else

TARGET   = big-bang-simulator
PACKAGES = gtk+-3.0 gio-2.0 x11 xrandr gl freetype2 fontconfig

SOURCES += main_linux.cpp desktop_linux.cpp font_linux.cpp settings_window_linux.cpp
HEADERS += desktop_linux.h font_linux.h settings_window_linux.h

all: $(TARGET)

$(TARGET): $(SOURCES) $(HEADERS)
	g++ $(CXXFLAGS) $(shell pkg-config --cflags $(PACKAGES)) -o $@ $(SOURCES) \
	$(shell pkg-config --libs $(PACKAGES))

VERSION      = 1.0
ARCHITECTURE = $(shell dpkg --print-architecture)
PACKAGE      = big-bang-simulator_$(VERSION)_$(ARCHITECTURE).deb

# The package can be installed on the version of Ubuntu on which it was built, or any later one.
deb: $(PACKAGE)

$(PACKAGE): $(TARGET) $(wildcard linux/*)
	rm -rf package
	install -D -s -t package/usr/bin $(TARGET)
	install -D -m 644 linux/big-bang-simulator.desktop -t package/usr/share/applications
	install -D -m 644 linux/big-bang-simulator.svg -t package/usr/share/icons/hicolor/scalable/apps
	mkdir package/DEBIAN
	sed 's/VERSION/$(VERSION)/; s/ARCHITECTURE/$(ARCHITECTURE)/' linux/control > package/DEBIAN/control
	dpkg-deb --root-owner-group --build package $@
	rm -r package

.PHONY: all deb

endif

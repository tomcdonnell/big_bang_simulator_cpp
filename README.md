big_bang_simulator_cpp
======================

Original version of billiard-ball physics model of the universe.  Many particles attract each other gravitationally.  Particles remain distinct but tend to clump together to form planets due to gravity.  Note that bugs exist in collision model.

Note also that this is C++ code designed to be run in Windows back in ~2005.

Building and running under Windows
----------------------------------

Requires g++, which is supplied with [Strawberry Perl](https://strawberryperl.com).

    git submodule update --init
    gmake
    .\big_bang_simulator.exe

Using as a screensaver
----------------------

`gmake` also builds `big_bang_simulator.scr`, which is the same program with the filename extension that Windows uses for screensavers.  Right-click it in File Explorer and choose *Test* to try it, or *Install* to select it in the Windows screensaver settings.

It fills every monitor, each with a different universe, and ends when a key is pressed or the mouse is used.  There are no settings yet.

Each run starts differently.  Particles may leave the window, and still attract and collide with the others while outside it.  Once all the visible particles have settled into one clump (or after two minutes), the universe fades out and a new one begins.

The number of particles, gravity strength etc. are set by the default values in the `universe` constructor in `universe.h`.

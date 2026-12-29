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

It fills every monitor, each with a different universe, and ends when a key is pressed or the mouse is used.

Windows runs the screensaver from wherever the file was when it was installed, so do not move or delete the file afterwards.

Settings
--------

The number of particles, their size, maximum initial velocity, initial rotation, gravity, bounciness and speed can be changed by clicking *Settings* in the Windows screensaver settings, by right-clicking `big_bang_simulator.scr` and choosing *Configure*, or by running:

    .\big_bang_simulator.exe /c

If *Wrap edges* is selected, opposite edges of the window are joined, so that a particle leaving through one edge returns through the opposite edge.  Gravity and collisions then act by the shortest route between particles, across the edges or not.

If *Gravity acts in all directions* is also selected, gravity acts by every possible route instead of only the shortest, as if the window were surrounded by endless copies of itself.

The settings apply to both the screensaver and the ordinary program, from the next time each is started.

*Initial rotation* starts all the particles turning together about the centre, like a wheel.  At 100% the rotation is, on average, fast enough to balance gravity.  It has no effect if *Wrap edges* is selected.

Each run starts differently.  Unless *Wrap edges* is selected, particles may leave the window, and still attract and collide with the others while outside it.  Once all the visible particles have settled into one clump (or after two minutes), the universe fades out and a new one begins.

The defaults for the settings (except speed) are the default values in the `universe` constructor in `universe.h`.  Settings that have not been changed in the settings window always use these.

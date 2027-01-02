big_bang_simulator_cpp
======================

Original version of billiard-ball physics model of the universe.  Many particles attract each other gravitationally.  Particles remain distinct but tend to clump together to form planets due to gravity.  Note that bugs exist in collision model.

Note also that this is C++ code designed to be run in Windows back in ~2005.  It now also runs in Ubuntu.

Building and running under Windows
----------------------------------

Requires g++, which is supplied with [Strawberry Perl](https://strawberryperl.com).

    git submodule update --init
    gmake
    .\big_bang_simulator.exe

Using as a screensaver in Windows
---------------------------------

`gmake` also builds `big_bang_simulator.scr`, which is the same program with the filename extension that Windows uses for screensavers.  Right-click it in File Explorer and choose *Test* to try it, or *Install* to select it in the Windows screensaver settings.

It fills every monitor, each with a different universe, and ends when a key is pressed or the mouse is used.

Windows runs the screensaver from wherever the file was when it was installed, so do not move or delete the file afterwards.

Building and running under Ubuntu
---------------------------------

    git submodule update --init
    sudo apt install g++ make pkg-config libgtk-3-dev libxrandr-dev libgl-dev libfreetype-dev libfontconfig-dev
    make deb
    sudo apt install ./big-bang-simulator_1.0_amd64.deb

Big Bang Simulator is then among the other applications.  Right-click its icon for *Fill the Screen* and *Settings*.  The package can be copied to other computers that have the same version of Ubuntu or a later one (24.04 or later).

To run it without installing it, use `make` and then `./big-bang-simulator`.  The option `--help` lists the other options.

Using as a screensaver in Ubuntu
--------------------------------

Ubuntu's desktop no longer has screensavers, so the program can wait in the background and start itself when the computer is not being used.  To turn this on, open *Settings* as above, and use the *Screensaver* tab.  (This is the only tab that the Windows version does not have.)

It must start before Ubuntu turns the screen off, which by default is after 5 minutes (see *Power* in Ubuntu's own settings).  It does not lock the screen or prevent Ubuntu from doing so, and it ends when the screen is locked.  It does not start while another program, such as a video player, is keeping the screen on.

This relies on the GNOME desktop, which is the standard one in Ubuntu.  In other desktops the program still runs, but cannot start itself.

Settings
--------

In Windows, the settings can be changed by clicking *Settings* in the Windows screensaver settings, by right-clicking `big_bang_simulator.scr` and choosing *Configure*, or by running:

    .\big_bang_simulator.exe /c

The settings apply to both the screensaver and the ordinary program, from the next time each is started.  Ubuntu saves them in `~/.config/big-bang-simulator.conf`.

They are grouped under six tabs:

- *Scenarios*: selecting one sets values in the other tabs (except *Display*), which can then be changed.  It then remains selected, marked *(changed)*, and selecting it again undoes the changes.  *Custom* means that the values were not based on any of the others, as for those saved by earlier versions of this program.
- *Particles*: number, mass, radius, initial velocity and initial angular velocity.
- *Physics*: gravity, collisions, merging and boundary conditions.
- *Stars*: stellar evolution, and the central body and the gas around it.
- *Galaxy*: whether the particles form a galaxy, and its number of stars and type.
- *Display*: time scale, refresh period and masses.  These are the only ones used if *Randomize settings on each restart* is checked.

All the sliders except *Number of particles* can select values between whole numbers.  The left and right arrow keys move the selected slider by the smallest possible amount, for when the mouse is not precise enough.

| Setting | Meaning |
|---|---|
| *Number of particles* | The time needed for the calculations grows with roughly the square of this number, so high values are too slow for most computers.  The calculations are shared between all the processor cores.  If they cannot keep up, events are shown in slow motion, but the physics is not affected. |
| *Particle mass* | The initial mass of each particle (except the central body, if there is one) is random and between the values selected by the two handles of the slider.  Small masses are more likely than large ones: the number of particles of mass *m* is proportional to *m*^(−11/6), as expected for bodies that repeatedly collide and break up, such as asteroids.  If the handles are together, all the particles are the same size. |
| *Radius of 1 kg particle* | All particles have the same density, so the radius of each is this multiplied by the cube root of its mass in kg.  For example, that of a mass of 20 kg is 2.7 times larger.  The window shows an area of about 1920 m x 1080 m, so large values are best with few particles.  Any for which there is no room are left out, and the strength of gravity is increased to compensate. |
| *Max initial velocity* | The x and y components of each particle's initial velocity are random, and between plus and minus this value, in m/s. |
| *Initial angular velocity* | Rotation of all the particles together about their centre of mass, like a wheel, as a percentage of the angular velocity at which rotation would, on average, balance gravity.  If there is a central body, each particle instead circles it at a speed that depends on its distance, and at 100% the orbits are circular, except for the effects of the random initial velocities and of the particles on each other.  Has no effect when the 'Periodic boundary conditions' checkbox is checked. |
| *Central body mass* | Mass of a body at the centre, as a multiple of the total mass of all the other particles.  It replaces one of the particles, and is free to move.  As for bodies that form from particles (see *Stellar evolution*), it is a black hole if its mass is 3000 kg or more, a star if it is 600 kg or more, and otherwise an ordinary particle.  A star ages, and absorbs particles, only if *Stellar evolution* is checked.  A black hole absorbs any particle that touches it, gaining its mass and momentum.  Every black hole is 30 times as dense as the other particles, so its radius grows with the cube root of its mass.  (That of a real one is proportional to its mass.)  The gas around it glows only when it absorbs something, with a brightness that depends on the logarithm of the fraction of the total mass that it absorbed.  At other times it cannot be seen, except for its mass (see *Show the masses of planets, stars and black holes*).  0 means no such body. |
| *Gas drag* | Drag force on each particle for each m/s of its velocity relative to a gas that orbits the central body, like the gas from which the planets formed around the young Sun.  This gradually makes orbits circular, so that fewer, larger bodies form if particles merge.  The force is proportional to the cross-sectional area of the particle, and this value is for a particle with a mass of 1 kg.  The gas extends to any distance.  Has no effect if there is no central body, or when the 'Periodic boundary conditions' checkbox is checked. |
| *Gas half-life* | Simulated time in which the gas drag halves, as the gas disperses like that around the young Sun.  0 means that it never disperses.  At a time scale of 100%, one minute is simulated every second, so a half-life of 30 min is 30 s of real time.  Has no effect if there is no gas drag. |
| *Gravitational constant* | *G* in *F = Gm₁m₂/r²*, in Nm²/kg², if the total mass is 100 kg.  *G* varies inversely with the total mass, so that the total gravity does not depend on it. |
| *Coefficient of restitution* | Speed at which particles separate after a collision, divided by the speed at which they approached.  0 is perfectly inelastic, and 1 is perfectly elastic.  Impacts slower than 1 m/s never rebound, so that particles can come to rest against each other. |
| *Time scale* | Rate at which simulated time passes.  At 100%, one minute is simulated every second.  Changes only how quickly events are shown, not the physics. |
| *Refresh period* | Time after which a new universe replaces the current one, in minutes of real time (not affected by the time scale).  This happens sooner if all the particles in the window have settled into one clump. |
| *Merge overlapping particles (accretion)* | Particles that meet at less than 1 m/s pass into each other instead of being held apart, and merge into one, with their total mass and momentum, when the smaller is entirely inside the larger (or very nearly so).  Until then they can separate again, or orbit each other.  The radius of the new particle is proportional to the cube root of its mass, as for a sphere of the same density.  Particles that meet faster than this collide as usual.  If the coefficient of restitution is 0 they do not rebound, so they usually pass into each other immediately afterwards. |
| *Stellar evolution* | Particles begin as dark dust.  They brighten once a clump has a mass of 200 kg.  At 600 kg the heaviest particle in the clump becomes a star, and gradually absorbs the others.  The star changes from blue through white, yellow and orange to red as it ages.  Heavier stars age faster: the lifetime is inversely proportional to *m*^2.5.  At the end of its life, a star of 1500 kg or more explodes as a supernova.  A third of its mass remains, as a small and dense neutron star, or as a black hole if the star was 3000 kg or more.  The rest is thrown outwards as dust, from which new planets and stars can form.  A neutron star absorbs particles slowly, and if it grows to 1500 kg also becomes a black hole.  A black hole absorbs any particle that touches it, and is sized in the same way as one at the centre (see *Central body mass*).  Lighter stars stay red.  The total mass and momentum do not change, and the energy of the explosion represents that released by the collapse of the core of the star.  A new universe does not begin while a star that will explode remains (unless the *Refresh period* has passed). |
| *Galaxy* | Each particle stands for a large group of stars, and all have the same mass.  Stars almost never collide, so particles pass through each other, and the gravity between particles that are close together is weaker than that of points.  They pass the black hole at the centre for the same reason, instead of being absorbed.  They begin as a smooth rotating disc around that light black hole, inside a halo of dark matter that (except in type Sa) has three times the mass of the disc within the same distance.  The halo cannot be seen, and is not affected by the particles.  Without it the disc would break into clumps.  Gas drag slowly removes the random motion of the stars, without which the arms would soon fade.  The spiral arms are not part of the initial state.  They form, dissolve and form again because gravity amplifies any part of the disc that is slightly denser than the rest.  They are clearest during the first eight or so turns.  Only the *Number of stars*, the *Galaxy type*, the radius of the particles and the *Gravitational constant* affect a galaxy, as well as the settings on the *Display* tab. |
| *Number of stars* | Takes the place of *Number of particles* for a galaxy.  (Each "star" is a particle, so stands for many.)  The more there are, the clearer the arms, but the longer they take to form, as a smoother disc gives gravity less to amplify.  Many more are possible than in the other scenarios because gravity is calculated from the mass near each point of a grid, instead of for every pair (see `gravity_grid.h`).  The result is almost the same, as the gravity of a group of stars is spread over a distance three times that between the points.  If there are more than 2000, they are drawn smaller. |
| *Galaxy type* | Four types from the [Hubble sequence](https://en.wikipedia.org/wiki/Hubble_sequence).  The more the mass is concentrated at the centre, the more the inner disc outpaces the outer disc as they turn, and so the tighter the arms.  **S0** (lenticular) has a bulge, which is a round swarm of old stars that move randomly, and no gas to keep the disc's own random motion low, so that no lasting arms form.  **Sa** has a bulge with six times the mass of the disc, and arms that tilt at about 20° from a circle.  To make them that tight all of its dark matter is in the bulge, unlike that of real galaxies.  **Sb** has a bulge with about the mass of the disc, and arms that tilt at about 30°.  **Sc** has no bulge, and arms that tilt at about 35°.  Most of the mass of each bulge has no particles, and only pulls the others towards the centre, as too few particles would be left for the disc.  Sa turns fastest, as it is the heaviest. |
| *Periodic boundary conditions* | Opposite edges of the window are joined, so that a particle leaving through one edge returns through the opposite edge.  Gravity and collisions act by the shortest path between particles, across the edges or not. |
| *Gravity from all periodic images* | Gravity acts by every path across the edges instead of only the shortest, as if the window were surrounded by endless copies (images) of itself.  Available only if *Periodic boundary conditions* is selected. |
| *Show the masses of planets, stars and black holes* | Each black hole (including the central body), and each other particle with a mass of 20 kg or more, displays its mass in kg, if it is large enough to hold the number.  Masses of 1000 kg or more are shortened with the suffixes k (thousand), M (million) and G (billion), so 89k means 89,000 kg. |
| *Randomize settings on each restart* | Each restart chooses one of the scenarios on the *Scenarios* tab at random, never the same one twice in a row.  Instead of the typical values that the tab selects, its settings are random, within ranges that suit that scenario (see `scenarios.cpp`).  *Stellar evolution* is on in three out of four (except galaxies), at random.  The other settings are kept but not used, except the *Time scale*, *Refresh period* and *Show the masses of planets, stars and black holes*. |

Each run starts differently.  Unless *Periodic boundary conditions* is selected, particles may leave the window, and still attract and collide with the others while outside it.  Once all the visible particles have settled into one clump, or merged into one particle (or after the *Refresh period*), the universe fades out and a new one begins.

The defaults for the settings (except the time scale and the number of stars) are the default values in the `universe` constructor in `universe.h`.  Settings that have not been changed in the settings window always use these.

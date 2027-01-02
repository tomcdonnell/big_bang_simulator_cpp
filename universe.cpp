/**************************************************************************************************\
*
* "universe.cpp" - Member function definitions for class universe ("universe.h")
*
*         Author - Tom McDonnell 2005
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "universe.h"

#ifdef _WIN32
#include <windows.h>
#endif

#include <GL/gl.h>

#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>

#include <assert.h>
#include <emmintrin.h>
#include <omp.h>
#include <stdio.h>
#include <string.h>

// File Scope Constants and Functions //////////////////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   const double worldArea = 1920.0 * 1080.0; // (m^2) Area of the visible part of the universe.

   const double stepsPerMinute = 3600.0; // Calls to simulate().

   // All durations are in calls to simulate().
   const int
   fadeInDuration    =   60, // Time taken for a new universe to appear.
   fadeOutDuration   =  120, // Time taken for an old universe to disappear.
   settledDuration   =  300, // Time for which to show a universe after it has become one clump.
   clumpTestInterval =   30; // Time between tests for having become one clump.

   // Part of the radius of a particle that may be outside another when they overlap 'entirely'.
   const double maxProtrusion = 0.5;

   // The gas around a black hole glows only when matter is being absorbed.  Its brightness depends
   // on the logarithm of the fraction of the total mass of the universe that was recently absorbed.
   const double
   faintestFraction = 0.00003, // Fraction that is only just visible.  If this is reduced, small
                               // particles cause a brighter glow.
   glowHalfLife     = 13.0;    // (calls to simulate()) Time in which absorbedMass halves.

   // Stages of the evolution of a clump of particles (see evolveStars()).
   const double
   brightMass       =  200.0, // (kg) Dust becomes bright.
   starMass         =  600.0, // (kg) A star forms.
   supernovaMass    = 1500.0, // (kg) A star this heavy explodes at the end of its life.
   blackHoleMass    = 3000.0, // (kg) A star this heavy leaves a black hole when it explodes.
   neutronStarLimit = 1500.0; // (kg) A neutron star that grows this heavy becomes a black hole.

   // The lifetime of a star is inversely proportional to pow(mass, lifetimeExponent), as for real
   // stars, since heavy ones are so much brighter that they use up their fuel sooner.
   const double
   starLifetime     = 20000.0, // (s) Lifetime of a star with a mass of 1000 kg.
   lifetimeExponent =     2.5;

   const double
   starGrowthRate   =  0.8, // (particles/s) Rate at which a star absorbs the others in its clump.
   colourChangeTime = 60.0; // (s) Time taken for most of any change of colour.

   // Rate at which a neutron star absorbs particles, as a fraction of starGrowthRate.  It is so
   // small that the light from matter falling onto it pushes most away (the Eddington limit).
   const double neutronStarGrowth = 0.05;

   // Supernovas (see explode()).
   const double
   remnantFraction     = 1.0 / 3.0, // Part of the mass of the star that is not thrown outwards.
   blastSpeed          = 1.2,       // Greatest initial speed of the dust, as a fraction of its
                                   // escape velocity.  Most dust is slower, and loses energy in
                                   // collisions, so much of it falls back.
   innerBlastSpeed     = 0.75,      // Initial speed of the innermost dust, as a fraction of that of
                                   // the outermost.  If this is too low, most falls back.
   blastVariation      = 0.1,       // Greatest random change in either of the above.
   neutronStarDensity  = 20.0,      // Density of a neutron star / that of other particles.
   blackHoleDensity    = 30.0,      // As above, for a black hole.  This should be greater than
                                    // that of a neutron star.  (The radius of a real black hole is
                                    // proportional to its mass, but then a heavy one would fill the
                                    // window.)
   flashHalfLife       = 25.0;      // (calls to simulate()) Time in which the flash fades by half.

   const double
   dustBrightness = 0.40, // Fraction of the brightness of other particles.
   starGlowWidth  = 0.5;  // Width of the blurred edge of a star, as a fraction of its radius.
   const colour
   hotDustColour     = {1.00, 0.80, 0.50},
   neutronStarColour = {0.85, 0.93, 1.00},
   flashColour       = {1.00, 0.97, 0.90};

   // Particles are considered to be touching if the gap between them is less than this fraction of
   // the radius of the lightest.
   const double maxTouchingGap = 0.2;

   // The number of particles of each mass is initially proportional to pow(mass, -massExponent), so
   // small masses are more likely than large ones.  This value is that expected for bodies that
   // repeatedly collide and break up, such as asteroids (Dohnanyi 1969).  It must not be 1.0 or 2.0.
   const double massExponent = 11.0 / 6.0;

   // Galaxies (see universe::createHalo()).  The distances are fractions of the radius of the disc.
   const double
   galaxySize         = 0.78, // Radius of the disc / distance from the centre to the nearest edge.
   discScaleLength    = 0.38, // The density of the disc falls by a factor of e in this distance.
   discHoleRadius     = 0.07, // No particles begin this near to the central black hole.
   haloCoreSize       = 0.19, // See universe::haloCoreRadius.
   starGroupSize      = 0.095, // See universe::minGravityDistance.  If this is too small, the arms
                              // break up into clumps.
   bulgeScaleLength   = 0.10, // Radius that contains half of the particles of the bulge.
   bulgeHoleRadius    = 0.03, // As for discHoleRadius.
   bulgeRadius        = 0.40, // No particles of the bulge begin further than this from the centre.
   bulgeCoreSize      = 0.08, // See universe::bulgeCoreRadius.
   gridSize           = 2.0;  // Distance from the centre to the edge of the grid that is used to
                              // calculate gravity.  Very few stars go further than this.

   // If a galaxy has more particles than this, they are drawn smaller, so that the total area that
   // they cover is the same.
   const double maxFullSizeStars = 2000.0;

   const double maxPointSize = 8.0; // (pixels) Larger points might not be round, or not be allowed.

   // The masses are multiples of that of the disc.
   struct galaxyInfo
   {
      double bulgeMass,       // Of the particles of the bulge, a round swarm of stars.
             unseenBulgeMass, // The rest of the bulge.  Like the halo, this has no particles,
                              //   as too few would be left for the disc.
             haloMass,        // Only that inside the radius of the disc.
             discStability,   // Toomre's Q.  Below 1, gravity breaks the disc into clumps.  If this
                              //   is much greater, the random motion of the stars prevents arms.
             dragPerTurn;     // Fraction (approximately) of its random motion that a particle
                              //   with a mass of 1 kg loses to gas drag in each turn of the disc.
                              //   Without this arms soon fade, and if it is too great they become
                              //   clumps.
   };

   // Some of the types in the Hubble sequence.  The more the mass is concentrated at the centre,
   // the more the inner disc outpaces the outer disc as they turn, and so the tighter the arms.
   // That is why all the unseen mass of an Sa galaxy is in its bulge.  Its arms tilt at about 20
   // degrees from a circle, those of Sb at 30, and those of Sc at 35.
   const galaxyInfo galaxyTypes[] =
   {
      {0.3, 1.0, 3.0, 2.2, 0.0}, // S0 (lenticular).  No gas, so no arms.
      {0.2, 6.0, 0.0, 1.5, 1.0}, // Sa.
      {0.2, 0.8, 3.0, 1.2, 0.7}, // Sb.
      {0.0, 0.0, 3.0, 1.2, 0.7}  // Sc.  No bulge.
   };

   // These are used when creating a universe.
   const int maxPlacementAttempts = 500, // For each particle.
             nPlacementColumns    = 128; // See universe::init().

   // Dimensions of the characters drawn by the display lists (see createCharacters() in
   // "main.cpp").  The widths include the space between characters.
   const double
   digitWidth  = 0.498, // Also that of 'k'.
   pointWidth  = 0.249,
   megaWidth   = 0.746, // Of 'M'.
   gigaWidth   = 0.697, // Of 'G'.
   digitHeight = 0.643;

   const double
   numberSize      = 15.0, // (pixels) Font size of the numbers displayed on particles.
   minNumberedMass = 20.0, // (kg) Least mass for which a particle displays it.
   maxNumberWidth  = 1.21; // Of a number, as a multiple of the diameter of the particle.  (More than
                           // 1.0 since the width includes space, and the corners may protrude.)

   const int
   minParticlesForThreads = 200, // With fewer than this, starting the threads is not worthwhile.
   minContactsForThreads  = 400, // As above.
   particlesPerThread     =  50, // With fewer than this, more threads give no improvement in speed.
   particlesPerBatch      =  16; // Number given to a thread at a time.

   /*
    * Return the number of processor cores.  Many cores can run two threads at once, and the
    * operating system usually counts such a core as two processors, but the two share the parts that
    * do arithmetic.
    */
   int countCores(void)
   {
      const int nProcessors = omp_get_num_procs();
      int       nCores      = 0;

#ifdef _WIN32
      DWORD size = 0;

      GetLogicalProcessorInformation(NULL, &size); // Finds only the size needed.

      std::vector<SYSTEM_LOGICAL_PROCESSOR_INFORMATION>
         infos(size / sizeof(SYSTEM_LOGICAL_PROCESSOR_INFORMATION));

      if (infos.empty() || !GetLogicalProcessorInformation(&infos[0], &size)) return nProcessors;

      for (unsigned int i = 0; i < infos.size(); ++i)
      {
         if (infos[i].Relationship == RelationProcessorCore) ++nCores;
      }
#else
      // Processors that belong to the same core have the same list.
      std::set<std::string> lists;

      for (int i = 0; true; ++i)
      {
         std::ostringstream filename;
         filename << "/sys/devices/system/cpu/cpu" << i << "/topology/thread_siblings_list";

         std::ifstream file(filename.str().c_str());
         std::string   list;

         if (!(file >> list)) break;

         lists.insert(list);
      }

      if (lists.empty()) return nProcessors;

      nCores = lists.size();
#endif

      // The program might not be allowed to use all the processors.
      return std::max(1, std::min(nCores, nProcessors));
   }

   /*
    * Return the number of threads that should share the calculations for the given number of
    * particles.  Changing the number often would be slow, since threads would have to be created.
    */
   int chooseNumberOfThreads(int nParticles)
   {
      static const int nCores = countCores();

      if (nParticles < minParticlesForThreads) return 1;

      return std::min(nCores, nParticles / particlesPerThread);
   }

   /*
    * Write a mass (kg) as text, with a suffix for thousands (k), millions (M) or billions (G).
    * There is a decimal point only if there would otherwise be just one digit (eg. 950, 1.5k, 89k).
    */
   void writeMass(double mass, char text[16])
   {
      const char *const suffixes = "kMG";

      if (mass < 999.5)
      {
         sprintf(text, "%.0f", mass);
         return;
      }

      int i = 0;

      for (mass /= 1000.0; mass >= 999.5 && suffixes[i + 1] != '\0'; mass /= 1000.0) ++i;

      sprintf(text, (mass < 9.95)? "%.1f%c": "%.0f%c", mass, suffixes[i]);
   }

   /*
    * Return the width of text written by writeMass(), as a multiple of the font size.
    */
   double widthOfText(const char *text)
   {
      double width = 0.0;

      for (; *text != '\0'; ++text)
      {
         switch (*text)
         {
          case '.': width += pointWidth; break;
          case 'M': width += megaWidth;  break;
          case 'G': width += gigaWidth;  break;
          default : width += digitWidth; break;
         }
      }

      return width;
   }

   /*
    * Return a random mass between minMass and maxMass, distributed as described at massExponent.
    */
   double randomMass(double minMass, double maxMass)
   {
      if (minMass >= maxMass) return minMass;

      // The fraction of particles lighter than a given mass varies linearly with pow(mass, k).
      const double k    = 1.0 - massExponent,
                   mass = pow(random(pow(maxMass, k), pow(minMass, k)), 1.0 / k);

      return std::max(minMass, std::min(mass, maxMass)); // Prevent rounding errors.
   }

   /*
    * Return a random number from the normal distribution with mean 0.0 and standard deviation 1.0.
    */
   double randomNormal(void)
   {
      // (The Box-Muller method.)
      return sqrt(-2.0 * log(random(1.0e-9, 1.0))) * cos(random(0.0, 2.0 * M_PI));
   }

   /*
    * Return the colour that is the given fraction of the way from c1 to c2.
    */
   colour mixColours(const colour &c1, const colour &c2, double fraction)
   {
      const colour c =
      {
         c1.red   + fraction * (c2.red   - c1.red  ),
         c1.green + fraction * (c2.green - c1.green),
         c1.blue  + fraction * (c2.blue  - c1.blue )
      };

      return c;
   }

   /*
    * Return a colour like those of the planets, given a position in the range [0.0, 1.0] in the
    * list below.  Positions between two of the planets give a mixture of their colours.
    */
   colour colourOfPlanet(double position)
   {
      const colour colours[] =
      {
         {0.56, 0.53, 0.50}, // Mercury (brownish grey).
         {0.70, 0.69, 0.66}, // Moon    (pale grey).
         {0.85, 0.76, 0.58}, // Venus   (cream).
         {0.80, 0.68, 0.46}, // Saturn  (pale gold).
         {0.74, 0.57, 0.42}, // Jupiter (tan).
         {0.68, 0.38, 0.25}, // Mars    (rust).
         {0.52, 0.50, 0.50}, // (Grey, to avoid purple.)
         {0.30, 0.43, 0.62}, // Earth   (ocean blue).
         {0.34, 0.49, 0.74}, // Neptune (blue).
         {0.60, 0.77, 0.80}  // Uranus  (pale blue-green).
      };

      const int nIntervals = sizeof(colours) / sizeof(colours[0]) - 1;

      position = std::max(0.0, std::min(position, 1.0)) * nIntervals;

      const int i = std::min((int)position, nIntervals - 1);

      return mixColours(colours[i], colours[i + 1], position - i);
   }

   /*
    * Return the colour of a star, given its age in the range [0.0, 1.0].
    * The colours are those of hot objects as they cool, so they include white but not green.
    */
   colour colourOfStar(double age)
   {
      const colour colours[] =
      {
         {0.50, 0.72, 1.00}, // Light blue.
         {1.00, 1.00, 1.00}, // White.
         {1.00, 0.90, 0.35}, // Yellow.
         {1.00, 0.55, 0.15}, // Orange.
         {1.00, 0.20, 0.10}  // Red.
      };

      const int    nIntervals = sizeof(colours) / sizeof(colours[0]) - 1;
      const double position   = std::max(0.0, std::min(age, 1.0)) * nIntervals;
      const int    i          = std::min((int)position, nIntervals - 1);

      return mixColours(colours[i], colours[i + 1], position - i);
   }

   /*
    * Return the colour that a particle gradually becomes, given the mass of its clump.
    */
   colour evolvedColour(const particle &p, double clumpMass)
   {
      const colour planet = colourOfPlanet(p.colourPosition),
                   black  = {0.0, 0.0, 0.0};

      if (p.isStar       ) return colourOfStar(p.age);
      if (p.isNeutronStar) return neutronStarColour;

      if (clumpMass < brightMass)
      {
         // Dust is greyish, and dull.
         const double grey = (planet.red + planet.green + planet.blue) / 3.0;
         const colour c    = {grey, grey, grey};

         return mixColours(black, mixColours(planet, c, 0.6), dustBrightness);
      }

      // The other particles in a star's clump keep their own colours until they are absorbed.
      return planet;
   }

   /*
    *
    */
   void setColour(particle &p, const colour &c)
   {
      p.red   = c.red;
      p.green = c.green;
      p.blue  = c.blue;
   }

   /*
    * Set the colour of the particle to orange, for the hot gas around a black hole.
    */
   void setBlackHoleColour(particle &p)
   {
      p.red   = 1.0;
      p.green = 0.6;
      p.blue  = 0.2;
   }

   /*
    * Draw a filled circle, shaded from a highlight at upper left to a dark edge at lower right so
    * that it looks like a ball.
    */
   void drawBall(const particle &p, double radius, double brightness)
   {
      const int    nSides    = 32;
      const double highlight = 0.35; // Distance from centre as a fraction of radius.

      // The highlight is paler than the particle, but less so if the particle is dull.
      const double brightest = std::max(p.red, std::max(p.green, p.blue)),
                   white     = 0.5 * std::min(1.0, brightest / 0.8);

      glBegin(GL_TRIANGLE_FAN);

      glColor3f
      (
         brightness * (white + 0.5 * p.red  ),
         brightness * (white + 0.5 * p.green),
         brightness * (white + 0.5 * p.blue )
      );
      glVertex2f(p.pos.x - highlight * radius, p.pos.y + highlight * radius);

      for (int i = 0; i <= nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides,
                      shade = brightness * (0.4 + 0.25 * cos(angle - 0.75 * M_PI));

         glColor3f(shade * p.red, shade * p.green, shade * p.blue);
         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));
      }

      glEnd();
   }

   /*
    * Draw a group of stars in a galaxy, which is too far away for its parts to be seen.  It gives
    * out its own light, so it is not shaded.
    */
   void drawStarGroup(const particle &p, double radius, double brightness)
   {
      const int nSides = 24;

      glColor3f(brightness * p.red, brightness * p.green, brightness * p.blue);
      glBegin(GL_POLYGON);

      for (int i = 0; i < nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides;

         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));
      }

      glEnd();
   }

   /*
    * Return true if the particle gives out its own light (except for the gas around a black hole).
    */
   bool isLuminous(const particle &p)
   {
      return p.isStar || p.isNeutronStar;
   }

   /*
    * Draw a ring of glowing gas that fades away at its outer edge.
    */
   void drawGlow(const particle &p, double radius, double ringRadius, double brightness)
   {
      const int nSides = 48;

      // Add the light of the gas to that of anything behind it, since it is transparent.
      glEnable(GL_BLEND);
      glBlendFunc(GL_ONE, GL_ONE);
      glBegin(GL_TRIANGLE_STRIP);

      for (int i = 0; i <= nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides;

         glColor3f(brightness * p.red, brightness * p.green, brightness * p.blue);
         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));

         glColor3f(0.0, 0.0, 0.0);
         glVertex2f(p.pos.x + ringRadius * cos(angle), p.pos.y + ringRadius * sin(angle));
      }

      glEnd();
      glDisable(GL_BLEND);
   }

   /*
    * Draw a black circle, surrounded by a ring of hot gas that fades away at its outer edge.
    */
   void drawBlackHole(const particle &p, double radius, double ringRadius, double brightness)
   {
      const int nSides = 48;

      // The circle itself must be drawn, to hide any particles behind it.
      glColor3f(0.0, 0.0, 0.0);
      glBegin(GL_POLYGON);

      for (int i = 0; i < nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides;

         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));
      }

      glEnd();

      drawGlow(p, radius, ringRadius, brightness);
   }

   /*
    * Draw a star.  It gives out its own light, so unlike other particles it is not darker on one
    * side, and is surrounded by a ring of gas so that it has no definite edge.
    */
   void drawStar(const particle &p, double radius, double ringRadius, double brightness)
   {
      const int nSides = 48;

      glBegin(GL_TRIANGLE_FAN);

      // The centre is paler.
      glColor3f
      (
         brightness * (0.5 + 0.5 * p.red  ),
         brightness * (0.5 + 0.5 * p.green),
         brightness * (0.5 + 0.5 * p.blue )
      );
      glVertex2f(p.pos.x, p.pos.y);

      glColor3f(brightness * p.red, brightness * p.green, brightness * p.blue);

      for (int i = 0; i <= nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides;

         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));
      }

      glEnd();

      drawGlow(p, radius, ringRadius, brightness);
   }
}

// Class Universe Member Function Definitions //////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Start a new universe.
    * All particles start inside the window.  They are free to leave it (and to return), unless
    * wrapEdges is true.  If there is a central body, it is particle 0.
    *
    * Particles for which there is no room are left out.  If they were allowed to overlap, they
    * might never separate, and attempting to separate them in every step would take extremely long.
    * (If galaxy is true they may overlap, since they do not collide.)
    */
   void universe::init(void)
   {
      unsigned int i;
      bool placed;

      nSteps        = 0;
      nSettledSteps = 0;
      nFadeOutSteps = 0;
      gasLeft       = 1.0;

      previousTimeStep = 0.0;
      isEvolving       = false;
      flashes.clear();
      absorptionsDue   = 0.0;

      pVectorOld.resize(nParticles);

      setRandomMasses();

      double othersMass = 0.0; // Total mass of the particles other than the central body.

      for (i = (centralMass > 0.0)? 1: 0; i < nParticles; ++i) othersMass += pVectorOld[i].mass;

      if (galaxy) createHalo(othersMass);

      // The particles that have been placed, in columns from left to right so that each new
      // particle need be compared only with those near it.
      std::vector<std::vector<outline> > columns(nPlacementColumns);

      unsigned int nPlaced     = 0;
      double       plannedMass = 0.0,
                   totalMass   = 0.0,
                   maxRadius   = 0.0;

      for (i = 0; i < nParticles; ++i)
      {
         const bool isCentral = (i == 0 && centralMass > 0.0);

         if (isCentral) pVectorOld[i] = newCentralBody(centralMass * othersMass);

         particle p = pVectorOld[i];
         outline  o = {p.pos, p.radius, -1};

         plannedMass += p.mass;
         placed       = isCentral || galaxy;

         if (galaxy && !isCentral) o.pos = randomGalaxyPosition(isInBulge(i));

         for (int attempt = 0; attempt < maxPlacementAttempts && !placed; ++attempt)
         {
            // Initialise particle positions to random within the window (the origin is its centre).
            o.pos.x = random(-1.0, 1.0) * (halfWorldDim.x - p.radius);
            o.pos.y = random(-1.0, 1.0) * (halfWorldDim.y - p.radius);

            placed = isFree(o, columns, maxRadius);
         }

         if (!placed) continue;

         if (!isCentral)
         {
            p.pos = o.pos;

            // Initialise particle velocities to random within range [maxInitialV, -maxInitialV].
            p.vel.x = random(-maxInitialV, maxInitialV);
            p.vel.y = random(-maxInitialV, maxInitialV);

            p.colourPosition = random(0.0, 1.0);

            setColour
            (
               p,
               (galaxy          )? randomGalaxyColour(p.pos, isInBulge(i)):
               (stellarEvolution)? evolvedColour(p, p.mass): colourOfPlanet(p.colourPosition)
            );
         }

         pVectorOld[nPlaced++] = p;
         columns[columnOfX(o.pos.x)].push_back(o);
         totalMass += p.mass;
         maxRadius  = std::max(maxRadius, p.radius);
      }

      if (nPlaced < nParticles)
      {
         pVectorOld.resize(nPlaced);

         // Increase G so that the total gravity is as intended.
         G *= plannedMass / totalMass;

         if (wrapEdges && wrapGravity) findCopiesForces(); // They depend on G.
      }

      // Make the centre of mass stationary and at the centre of the window.  Otherwise the
      // particles would gradually drift out of view together, as there are no walls to stop them.
      rec2vector meanPos(0.0, 0.0), meanVel(0.0, 0.0);

      for (i = 0; i < pVectorOld.size(); ++i)
      {
         meanPos += pVectorOld[i].mass * pVectorOld[i].pos / totalMass;
         meanVel += pVectorOld[i].mass * pVectorOld[i].vel / totalMass;
      }

      for (i = 0; i < pVectorOld.size(); ++i)
      {
         pVectorOld[i].vel -= meanVel;

         // If the edges are joined no position is special, so there is no centre of mass.
         if (!wrapEdges) pVectorOld[i].pos -= meanPos;
      }

      if (galaxy) addGalaxyRotation();

      // If the edges are joined there is no centre to rotate about.
      else if (!wrapEdges && initialRotation > 0.0)
      {
         if (centralMass > 0.0) addOrbitalMotion(); else addRotation();
      }

/*
      // Override with test values.
      pVectorOld[0].pos = rec2vector(50.0, -440.0);
      pVectorOld[0].vel = rec2vector( 0.0,    4.0);
      pVectorOld[1].pos = rec2vector( 0.0,    0.0);
      pVectorOld[1].vel = rec2vector( 0.0,   -2.0);
*/
      // Both arrays must be valid, since draw() may be called before the first simulate().
      pVectorNew = pVectorOld;

      contacts.clear();
      if (!galaxy) findClosePairs(pVectorOld); // Stars do not collide.
      findForces();
   }

   /*
    * Return the index of the column (see init()) that contains an x coordinate inside the window.
    */
   int universe::columnOfX(double x) const
   {
      const int column = (int)floor((x / halfWorldDim.x + 1.0) / 2.0 * nPlacementColumns);

      return std::max(0, std::min(column, nPlacementColumns - 1));
   }

   /*
    * Return true if a particle with outline o would not overlap any of those in the columns, none
    * of which has a radius of more than maxRadius.
    */
   bool universe::isFree
   (
      const outline                            &o,
      const std::vector<std::vector<outline> > &columns,
      double                                    maxRadius
   )
   const
   {
      // Find how many columns to the left and right an overlapping particle could be.
      const double columnWidth = 2.0 * halfWorldDim.x / nPlacementColumns;
      const int    column      = columnOfX(o.pos.x),
                   reach       = (int)((o.radius + maxRadius) / columnWidth) + 1,
                   nToCheck    = std::min(2 * reach + 1, nPlacementColumns);

      for (int k = 0; k < nToCheck; ++k)
      {
         // The columns at opposite edges are neighbours, in case wrapEdges is true.
         const int index = (column + nPlacementColumns - nToCheck / 2 + k) % nPlacementColumns;
         const std::vector<outline> &others = columns[index];

         for (unsigned int j = 0; j < others.size(); ++j)
         {
            if (outlinesOverlap(o, others[j])) return false;
         }
      }

      return true;
   }

   /*
    * Give the visible part of the universe the same shape as the window (aspectRatio = width /
    * height), so that particles are always drawn round.
    * Its area is constant, so the particles fit no matter how small the window is.
    */
   void universe::setShape(double aspectRatio)
   {
      const rec2vector oldHalfWorldDim = halfWorldDim;

      halfWorldDim.x = sqrt(worldArea * aspectRatio) / 2.0;
      halfWorldDim.y = sqrt(worldArea / aspectRatio) / 2.0;

      if (!wrapEdges) return;

      if (wrapGravity) findCopiesForces();

      // The edges have moved, so spread the particles over the new shape.
      // (There are no particles the first time that this function is called.)
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         pVectorOld[i].pos.x *= halfWorldDim.x / oldHalfWorldDim.x;
         pVectorOld[i].pos.y *= halfWorldDim.y / oldHalfWorldDim.y;
      }

      if (!pVectorOld.empty()) findClosePairs(pVectorOld);
   }

   /*
    * Give each particle except the central body, if there is one, a random mass and the
    * corresponding radius.
    */
   void universe::setRandomMasses(void)
   {
      for (unsigned int i = (centralMass > 0.0)? 1: 0; i < pVectorOld.size(); ++i)
      {
         pVectorOld[i] = newParticle(randomMass(minMass, maxMass));
      }
   }

   /*
    * Return an ordinary particle with the given mass.  Its position, velocity and colour must then
    * be set.
    */
   particle universe::newParticle(double mass) const
   {
      particle p;
      p.mass          = mass;
      p.radius        = radiusOfMass(mass);
      p.spin          = 0.0;
      p.nParts        = 1;
      p.isStar        = false;
      p.isNeutronStar = false;
      p.isBlackHole   = false;
      p.age           = 0.0;
      p.absorbedMass  = 0.0;

      return p;
   }

   /*
    * Return a stationary central body with the given mass.  Its nature is what it would be if it
    * had formed from particles (see evolveStars()): a black hole if it is as heavy as a star that
    * leaves one, or else a star, or else (if it is too light to be a star) an ordinary particle.
    * That of a galaxy is always a black hole.
    */
   particle universe::newCentralBody(double mass) const
   {
      particle p = newParticle(mass);
      p.pos      = rec2vector(0.0, 0.0);
      p.vel      = rec2vector(0.0, 0.0);

      p.colourPosition = 0.5;

      if (mass >= blackHoleMass || galaxy)
      {
         becomeBlackHole(p);
         p.absorbedMass = 0.0;

         return p;
      }

      // If it explodes, limit the number of particles of dust, so that the simulation stays fast.
      const double maxParts = std::max(200.0, 1000.0 - nParticles),
                   nParts   = std::min(mass / averageMass(minMass, maxMass), maxParts);

      p.nParts = (unsigned int)std::max(1.0, nParts);
      p.isStar = (mass >= starMass);

      setColour
      (
         p,
         (stellarEvolution || p.isStar)? evolvedColour(p, mass): colourOfPlanet(p.colourPosition)
      );

      return p;
   }

   /*
    * Add to each particle a velocity at right angles to its direction from the centre of mass (the
    * origin), and proportional to its distance.  All the particles then rotate together like a wheel.
    */
   void universe::addRotation(void)
   {
      // At the rate that balances gravity, the total over all particles of (distance * force needed to
      // move in a circle) is equal to the total over all pairs of (distance apart * attraction).
      double sumGravity = 0.0,
             sumInertia = 0.0;

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         const particle &p1 = pVectorOld[i];

         sumInertia += p1.mass * vectDotProduct(p1.pos, p1.pos);

         for (unsigned int j = i + 1; j < pVectorOld.size(); ++j)
         {
            const particle   &p2 = pVectorOld[j];
            const rec2vector  d  = displacement(p1, p2);

            sumGravity +=
               vectDotProduct(d, gravForce(d, p1.mass * p2.mass, p1.radius + p2.radius));
         }
      }

      if (sumInertia == 0.0) return;

      const double rate = initialRotation * sqrt(sumGravity / sumInertia); // (radians / s)

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         pVectorOld[i].vel += rec2vector(-rate * pVectorOld[i].pos.y, rate * pVectorOld[i].pos.x);
      }
   }

   /*
    * Add to each particle a velocity at right angles to its direction from the central body.  If
    * initialRotation is 1.0 this is the velocity of a circular orbit, so (unlike the parts of a
    * wheel) particles nearer to the central body move faster.
    */
   void universe::addOrbitalMotion(void)
   {
      findForces();

      const particle   sun             = pVectorOld[0];
      const rec2vector sunAcceleration = forces[0] / sun.mass;
      rec2vector       momentum(0.0, 0.0);
      double           totalMass       = sun.mass;

      for (unsigned int i = 1; i < pVectorOld.size(); ++i)
      {
         particle         &p = pVectorOld[i];
         const rec2vector  d = displacement(sun, p),
                           a = forces[i] / p.mass - sunAcceleration;

         // In a circular orbit, (speed * speed) is equal to (inward acceleration * distance).
         const double     speed = sqrt(std::max(0.0, -vectDotProduct(a, d))) * initialRotation;
         const rec2vector v     = rec2vector(-d.y, d.x) * (speed / magnitude(d));

         p.vel     += v;
         momentum  += p.mass * v;
         totalMass += p.mass;
      }

      // The total momentum must remain zero, so that the particles do not all drift out of view.
      // Subtracting the same velocity from every particle does not affect their relative velocities.
      for (unsigned int i = 0; i < pVectorOld.size(); ++i) pVectorOld[i].vel -= momentum / totalMass;
   }

   /*
    * Choose the size of the galaxy, and of the halo of dark matter that surrounds it, and how many
    * of the particles are in its bulge.  The visible mass is that of all those particles.
    *
    * Real galaxies rotate too fast to be held together by the gravity of their stars and gas, so are
    * thought to be inside much heavier halos.  The halo does not rotate with the disc, or change, so
    * it only adds to the force towards the centre (see unseenPull()).  Without it, or a
    * heavy bulge, the gravity of the disc's own particles would soon break the disc into a few
    * large clumps.
    */
   void universe::createHalo(double visibleMass)
   {
      const galaxyInfo &type     = galaxyTypes[galaxyType];
      const double      r        = galaxySize * std::min(halfWorldDim.x, halfWorldDim.y),
                        discMass = visibleMass / (1.0 + type.bulgeMass);

      // All the particles have the same mass.
      nBulgeParticles =
         (unsigned int)((nParticles - 1) * type.bulgeMass / (1.0 + type.bulgeMass) + 0.5);

      galaxyRadius       = r;
      haloCoreRadius     = haloCoreSize  * r;
      bulgeCoreRadius    = bulgeCoreSize * r;
      unseenBulgeMass    = type.unseenBulgeMass * discMass;
      minGravityDistance = starGroupSize * r;

      // Make the pull at the edge of the disc equal to that of a mass of (haloMass * discMass).
      haloSpeedSquared =
         type.haloMass * G * discMass * (r * r + haloCoreRadius * haloCoreRadius) / (r * r * r);
   }

   /*
    * Return the acceleration (m/s^2) towards the centre due to the halo, and the part of the bulge
    * that has no particles.  Beyond the halo's core, its pull is inversely proportional to
    * distance, so that (as in real galaxies) stars at every distance orbit at about the same speed.
    * That of the bulge is as for a mass that is denser towards its centre (Plummer 1911).
    */
   double universe::unseenPull(double distance) const
   {
      const double d = distance * distance + bulgeCoreRadius * bulgeCoreRadius;

      return
         haloSpeedSquared * distance / (distance * distance + haloCoreRadius * haloCoreRadius) +
         G * unseenBulgeMass * distance / (d * sqrt(d));
   }

   /*
    * Return the speed of a circular orbit, given the total mass of the particles inside it.
    */
   double universe::orbitalSpeed(double distance, double innerMass) const
   {
      return sqrt(G * innerMass / distance + unseenPull(distance) * distance);
   }

   /*
    * Return a random position in the bulge or the disc.  The density of the disc decreases
    * exponentially with distance from the centre, as for the discs of real galaxies.
    */
   rec2vector universe::randomGalaxyPosition(bool inBulge) const
   {
      const double angle = random(0.0, 2.0 * M_PI);
      double       r;

      if (inBulge)
      {
         // The density is proportional to pow(r * r + bulgeScaleLength * bulgeScaleLength, -2).
         do
         {
            const double fraction = random(0.0, 1.0); // Of the bulge, that is closer than r.

            r = bulgeScaleLength * sqrt(fraction / (1.0 - fraction));
         }
         while (!(r > bulgeHoleRadius && r < bulgeRadius));
      }
      else
      {
         // The sum of two exponentially distributed distances has the distribution needed.
         do
         {
            r = -discScaleLength * (log(random(1.0e-9, 1.0)) + log(random(1.0e-9, 1.0)));
         }
         while (r < discHoleRadius || r > 1.0);
      }

      return rec2vector(cos(angle), sin(angle)) * (r * galaxyRadius);
   }

   /*
    * Return the colour of a group of stars.  Those near the centre of a galaxy are mostly old, and
    * so are yellow to orange.  Stars form mostly in the outer parts, where the light is mostly from
    * those that are young and blue.  The stars of the bulge are old, and so are most of those in a
    * galaxy that has no gas from which to form new ones.
    */
   colour universe::randomGalaxyColour(const rec2vector &pos, bool inBulge) const
   {
      const bool   hasGas = (galaxyTypes[galaxyType].dragPerTurn > 0.0);
      const double r      =
      (
         (inBulge)? 0.0: magnitude(pos) / galaxyRadius * ((hasGas)? 1.0: 0.5)
      );

      return colourOfStar(0.6 * (1.0 - r) + random(-0.15, 0.15));
   }

   /*
    * Give each particle of the disc the velocity of a circular orbit, plus enough random motion to
    * prevent the disc from immediately breaking into clumps (Toomre 1964).  Those of the bulge have
    * only random motion.  Also choose the gas drag.
    *
    * Nothing here causes spiral arms.  They form because gravity amplifies any part of the disc that
    * is slightly denser than the rest, while the inner parts of the disc overtake the outer.
    */
   void universe::addGalaxyRotation(void)
   {
      std::vector<std::pair<double, unsigned int> > distances;
      sortByDistance(distances);
      addBulgeMotion(distances);

      const galaxyInfo &type = galaxyTypes[galaxyType];

      const double scale       = discScaleLength * galaxyRadius,
                   edge        = 1.0 / discScaleLength,
                   visibleMass = pVectorOld[0].mass / centralMass,
                   discMass    = visibleMass / (1.0 + type.bulgeMass),

                   // (kg/m^2) What the density of the disc would be at the centre.
                   density     =
                      discMass / (2.0 * M_PI * scale * scale * (1.0 - (1.0 + edge) * exp(-edge)));

      double     innerMass = pVectorOld[0].mass,
                 totalMass = innerMass + visibleMass,
                 turnTime  = 0.0; // (s) Duration of an orbit at half the radius of the disc.
      rec2vector momentum(0.0, 0.0);

      for (unsigned int k = 0; k < distances.size(); ++k)
      {
         const double r = distances[k].first;
         particle    &p = pVectorOld[distances[k].second];

         if (r == 0.0) continue; // There is no direction in which to orbit.

         innerMass += p.mass;

         const rec2vector outwards = (p.pos - pVectorOld[0].pos) / r,
                          forwards = rec2vector(-outwards.y, outwards.x);
         const double     speed    = orbitalSpeed(r, innerMass),

                          // Where speed does not depend on distance, stars move in and out at this
                          // rate (radians/s), and their random motion is less in the direction of
                          // the orbit by a factor of sqrt(2).
                          rate     = sqrt(2.0) * speed / r,
                          spread   = std::min
                          (
                             0.5 * speed,
                             type.discStability * 3.36 * G * density * exp(-r / scale) / rate
                          );

         if (r < 0.5 * galaxyRadius) turnTime = 2.0 * M_PI * r / speed;

         if (!isInBulge(distances[k].second))
         {
            p.vel +=
               outwards * (spread * randomNormal()) +
               forwards * (spread * randomNormal() / sqrt(2.0) + speed);
         }

         momentum += p.mass * p.vel;
      }

      for (unsigned int i = 0; i < pVectorOld.size(); ++i) pVectorOld[i].vel -= momentum / totalMass;

      gasDrag = (turnTime > 0.0)? type.dragPerTurn / turnTime: 0.0;
   }

   /*
    * Give each particle of the bulge a random velocity, such that random motion alone balances
    * gravity, as pressure does in a gas (Jeans 1915).
    */
   void universe::addBulgeMotion(const std::vector<std::pair<double, unsigned int> > &distances)
   {
      const int           n         = distances.size();
      const double        scale     = bulgeScaleLength * galaxyRadius,
                          bulgeMass = nBulgeParticles * minMass; // (kg) Of its particles.
      double              innerMass = pVectorOld[0].mass,
                          outerR    = bulgeRadius * galaxyRadius,
                          pressure  = 0.0, // (kg/s^2) Since this is in two dimensions.
                          energy    = 0.0; // (m^2/s^2) Needed, per kg, to reach the bulge's edge.
      std::vector<double> pulls(n, 0.0);   // (m/s^2)

      for (int k = 0; k < n; ++k)
      {
         const double r = distances[k].first;

         innerMass += pVectorOld[distances[k].second].mass;

         if (r > 0.0) pulls[k] = pow(orbitalSpeed(r, innerMass), 2.0) / r;
      }

      // The pressure at each distance is the weight of everything outside it.
      for (int k = n - 1; k >= 0; --k)
      {
         const double r = distances[k].first;

         if (r == 0.0 || r >= outerR) continue;

         energy += pulls[k] * (outerR - r);
         outerR  = r;

         if (!isInBulge(distances[k].second)) continue;

         particle &p = pVectorOld[distances[k].second];

         pressure += p.mass * pulls[k] / (2.0 * M_PI * r);

         // The variance of the velocity in each direction is that for a balance.  The speed has the
         // distribution that this implies, but without those that would take it out of the bulge.
         const double d        = r * r + scale * scale,
                      density  = bulgeMass * scale * scale / (M_PI * d * d), // (kg/m^2)
                      variance = pressure / density,
                      fraction = 1.0 - exp(-energy / variance), // That are slow enough.
                      speed    = sqrt(-2.0 * variance * log(1.0 - random(0.0, fraction))),
                      angle    = random(0.0, 2.0 * M_PI);

         p.vel += rec2vector(cos(angle), sin(angle)) * speed;
      }
   }

   /*
    * Find the distance from the central body to each of the others, and its index, nearest first.
    */
   void universe::sortByDistance(std::vector<std::pair<double, unsigned int> > &distances) const
   {
      distances.clear();

      for (unsigned int i = 1; i < pVectorOld.size(); ++i)
      {
         distances.push_back(std::make_pair(magnitude(pVectorOld[i].pos - pVectorOld[0].pos), i));
      }

      std::sort(distances.begin(), distances.end());
   }

   /*
    * Calculate the grid of forces used by sumGravityOfCopies().
    */
   void universe::findCopiesForces(void)
   {
      const int    n = nCopiesForcesIntervals;
      const double w = 2.0 * halfWorldDim.x,
                   h = 2.0 * halfWorldDim.y;

      // Add the forces due to copies out to a large distance in every direction.
      const double maxDistance = 5.0 * std::max(w, h);
      const int    nx          = (int)ceil(maxDistance / w),
                   ny          = (int)ceil(maxDistance / h);

      // Copies further away are so distant that they can be treated as a continuous sheet of matter
      // with a rectangular hole.  Each component of the force due to the sheet is proportional to
      // that component of the displacement, and in the opposite direction.
      const double x = (nx + 0.5) * w,
                   y = (ny + 0.5) * h,
                   k = -4.0 * G / (w * h * sqrt(x * x + y * y));

      copiesForcesScale = rec2vector(n / w, n / h);
      copiesForces.resize((n + 1) * (n + 1));

      // Calculate one quarter of the grid.  The other three quarters are mirror images of it.
      for (int j = 0; j <= n / 2; ++j)
      {
         for (int i = 0; i <= n / 2; ++i)
         {
            const rec2vector d(w * i / n, h * j / n);
            rec2vector       sum(d.x * k * y / x, d.y * k * x / y);

            for (int row = -ny; row <= ny; ++row)
            {
               for (int col = -nx; col <= nx; ++col)
               {
                  if (row != 0 || col != 0) sum += gravForce(d + rec2vector(col * w, row * h), 1.0, 0.0);
               }
            }

            const int left  = n / 2 - i, top    = (n / 2 - j) * (n + 1),
                      right = n / 2 + i, bottom = (n / 2 + j) * (n + 1);

            copiesForces[top    + left ] = rec2vector(-sum.x, -sum.y);
            copiesForces[top    + right] = rec2vector( sum.x, -sum.y);
            copiesForces[bottom + left ] = rec2vector(-sum.x,  sum.y);
            copiesForces[bottom + right] = rec2vector( sum.x,  sum.y);
         }
      }
   }

   /*
    * Draw universe in new position.
    */
   void universe::draw(double metresPerPixel)
   {
      if (galaxy)
      {
         drawGalaxy(metresPerPixel);
         return;
      }

      // Draw the stars first, so that the particles touching them are in front of the glow.
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         if (isLuminous(pVectorOld[i])) drawParticle(pVectorOld[i], metresPerPixel);
      }

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         if (!isLuminous(pVectorOld[i])) drawParticle(pVectorOld[i], metresPerPixel);
      }

      for (unsigned int i = 0; i < flashes.size(); ++i) drawFlash(flashes[i]);

      if (!showMasses) return;

      // Do this last, so that no number is hidden by another particle.
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         if (pVectorOld[i].isBlackHole || pVectorOld[i].mass >= minNumberedMass)
         {
            drawMass(pVectorOld[i], metresPerPixel);
         }
      }
   }

   /*
    * Draw the black hole at the centre of a galaxy, and then the groups of stars.  Those that are
    * small enough are drawn as points, which is much faster than drawing circles.
    */
   void universe::drawGalaxy(double metresPerPixel)
   {
      const double scale    = sqrt(std::min(1.0, maxFullSizeStars / pVectorOld.size())),
                   radius   = unitRadius * scale,
                   diameter = 2.0 * radius / metresPerPixel, // (pixels)
                   light    = brightness();

      drawParticle(pVectorOld[0], metresPerPixel);

      if (diameter > maxPointSize)
      {
         for (unsigned int i = 1; i < pVectorOld.size(); ++i)
         {
            drawStarGroup(pVectorOld[i], radius, light);
         }
      }
      else drawPoints(std::max(1.0, diameter), light);

      if (showMasses) drawMass(pVectorOld[0], metresPerPixel);
   }

   /*
    * Draw every particle except the first as a point, with the given diameter in pixels.
    */
   void universe::drawPoints(double diameter, double light)
   {
      glPointSize(diameter);
      glBegin(GL_POINTS);

      for (unsigned int i = 1; i < pVectorOld.size(); ++i)
      {
         const particle &p = pVectorOld[i];

         glColor3f(light * p.red, light * p.green, light * p.blue);
         glVertex2f(p.pos.x, p.pos.y);
      }

      glEnd();
   }

   /*
    * Display the mass of the particle (kg) at its centre, if it is large enough to hold the number.
    */
   void universe::drawMass(const particle &p, double metresPerPixel)
   {
      char text[16];
      writeMass(p.mass, text);

      // Just large enough to be read comfortably, whatever the size of the particle.
      const double size = numberSize * metresPerPixel;

      const double width = widthOfText(text) * size;

      // In a very small window (eg. the Windows screensaver preview) it would hide too much.
      if (width > 0.2 * halfWorldDim.x) return;

      if (width > maxNumberWidth * 2.0 * p.radius) return;

      const int nCopies = (wrapEdges)? 1: 0; // See drawParticle().

      for (int x = -nCopies; x <= nCopies; ++x)
      {
         for (int y = -nCopies; y <= nCopies; ++y)
         {
            particle copy = p;
            copy.pos.x += x * 2.0 * halfWorldDim.x;
            copy.pos.y += y * 2.0 * halfWorldDim.y;

            drawNumber(text, copy, size, metresPerPixel);
         }
      }
   }

   /*
    * Draw the number in black with an outline the colour of the particle, so that it can be read
    * even on the dark side of the particle, or where it extends past the edge.  If the colour is too
    * dark for black to be seen against it (eg. blue), the outline is paler.
    * On a black hole the number is instead in the pale colour, with a black outline.
    */
   void universe::drawNumber
   (
      const char *text, const particle &p, double size, double metresPerPixel
   )
   {
      const int    length  = strlen(text);
      const double left    = p.pos.x - 0.5 * size * widthOfText(text),
                   bottom  = p.pos.y - 0.5 * size * digitHeight,
                   outline = metresPerPixel;

      // Find the fraction of white that must be mixed with the colour.
      const double minLuminance = 0.8,
                   luminance    = 0.30 * p.red + 0.59 * p.green + 0.11 * p.blue,
                   white        = std::max(0.0, (minLuminance - luminance) / (1.0 - luminance));

      glListBase(firstCharList - firstChar);

      // Draw the outline by moving the number slightly in each of eight directions.
      for (int i = 0; i <= 8; ++i)
      {
         const bool   isOutline = (i < 8);
         const double angle     = i * M_PI / 4.0,
                      shift     = (isOutline)? outline: 0.0,
                      shade     = (isOutline != p.isBlackHole)? brightness(): 0.0;

         glColor3f
         (
            shade * (white + (1.0 - white) * p.red  ),
            shade * (white + (1.0 - white) * p.green),
            shade * (white + (1.0 - white) * p.blue )
         );
         glPushMatrix();
         glTranslated(left + shift * cos(angle), bottom + shift * sin(angle), 0.0);
         glScaled(size, size, 1.0);
         glCallLists(length, GL_UNSIGNED_BYTE, text);
         glPopMatrix();
      }
   }

   /*
    * Return the brightness of the gas around a black hole, in the range [0.0, 1.0].
    * A logarithmic scale is used so that even one small particle has a visible effect, but the
    * greatest brightness would be reached only if the entire universe were absorbed at once.
    */
   double universe::glowBrightness(const particle &blackHole)
   {
      double totalMass = 0.0;

      for (unsigned int i = 0; i < pVectorOld.size(); ++i) totalMass += pVectorOld[i].mass;

      const double fraction = blackHole.absorbedMass / totalMass;

      return log(1.0 + fraction / faintestFraction) / log(1.0 + 1.0 / faintestFraction);
   }

   /*
    * If the edges are joined, a particle crossing an edge must also be drawn at the opposite edge
    * (and one in a corner must be drawn at all four corners).
    * Particles with a radius of less than one pixel are drawn at that size, so that they can always
    * be seen.
    */
   void universe::drawParticle(const particle &p, double metresPerPixel)
   {
      const double radius     = std::max(p.radius, metresPerPixel),
                   ringRadius =
                      (p.isStar)?
                      radius * (1.0 + starGlowWidth):
                      radius + std::max(0.5 * radius, 3.0 * metresPerPixel),
                   drawRadius = (p.isBlackHole || isLuminous(p))? ringRadius: radius,
                   glow       = (p.isBlackHole)? glowBrightness(p): 0.0;

      const int nCopies = (wrapEdges)? 1: 0; // Number of copies to consider in each direction.

      for (int x = -nCopies; x <= nCopies; ++x)
      {
         for (int y = -nCopies; y <= nCopies; ++y)
         {
            particle copy = p;
            copy.pos.x += x * 2.0 * halfWorldDim.x;
            copy.pos.y += y * 2.0 * halfWorldDim.y;

            if
            (
               fabs(copy.pos.x) < halfWorldDim.x + drawRadius &&
               fabs(copy.pos.y) < halfWorldDim.y + drawRadius
            )
            {
               if      (p.isBlackHole) drawBlackHole(copy, radius, ringRadius, brightness() * glow);
               else if (isLuminous(p)) drawStar(copy, radius, ringRadius, brightness());
               else                    drawBall(copy, radius, brightness());
            }
         }
      }
   }

   /*
    * Draw a disc of light that is brightest at its centre.
    */
   void universe::drawFlash(const flash &f)
   {
      const int nCopies = (wrapEdges)? 1: 0; // See drawParticle().

      for (int x = -nCopies; x <= nCopies; ++x)
      {
         for (int y = -nCopies; y <= nCopies; ++y)
         {
            particle centre;
            centre.pos.x = f.pos.x + x * 2.0 * halfWorldDim.x;
            centre.pos.y = f.pos.y + y * 2.0 * halfWorldDim.y;
            setColour(centre, flashColour);

            drawGlow(centre, 0.0, f.radius, brightness() * f.brightness);
         }
      }
   }

   /*
    * Advance the universe by timeStep.
    */
   void universe::simulate(double timeStep)
   {
      const int nSubSteps = nSubStepsNeeded(timeStep);

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         if (pVectorOld[i].isBlackHole) pVectorOld[i].absorbedMass *= pow(0.5, 1.0 / glowHalfLife);

         pVectorNew[i] = pVectorOld[i];
      }

      for (int i = 0; i < nSubSteps; ++i)
      {
         moveParticles(timeStep / nSubSteps);
         mergeParticles();
         resolveCollisions();

         if (wrapEdges)
         {
            for (unsigned int j = 0; j < pVectorOld.size(); ++j) wrap(pVectorNew[j].pos);
         }

         // The new state of the universe is now legal so we can swap the new and old arrays.
         pVectorOld.swap(pVectorNew);
      }

      if (stellarEvolution) evolveStars(timeStep);

      updateLifeCycle();
   }

   /*
    * Return the number of smaller steps into which timeStep must be divided to be accurate.
    * The smaller steps must be no larger than 1.0, and must be small enough that the fastest particle
    * moves no more than a quarter of the least diameter.  Otherwise fast particles would be deep
    * inside each other, or would even have passed through each other, before their collision was
    * detected.
    * The same limit applies to the distance that gravity could move a particle from rest.
    */
   int universe::nSubStepsNeeded(double timeStep)
   {
      double maxSpeed = 0.0;

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         maxSpeed = std::max(maxSpeed, magnitude(pVectorOld[i].vel));
      }

      // In a galaxy there are no collisions to detect, and gravity varies only over long distances.
      const double maxDistance = (galaxy)? minGravityDistance / 2.0: radiusOfMass(minMass) / 2.0;

      const double rate = std::max(maxSpeed / maxDistance, sqrt(maxAcceleration / maxDistance));

      return std::max(1, (int)ceil(timeStep * std::max(1.0, rate)));
   }

   /*
    * Once all the visible particles have settled into one clump, or the universe has become too old,
    * fade out.
    */
   void universe::updateLifeCycle(void)
   {
      ++nSteps;

      if (nFadeOutSteps > 0)
      {
         ++nFadeOutSteps;
         return;
      }

      if (nSteps % clumpTestInterval == 0)
      {
         nSettledSteps =
            (!isEvolving && allVisibleInOneClump())? nSettledSteps + clumpTestInterval: 0;
      }

      if (nSettledSteps >= settledDuration || nSteps >= refreshPeriod * stepsPerMinute)
      {
         nFadeOutSteps = 1;
      }
   }

   /*
    * Return true once the universe has completely faded out.
    */
   bool universe::hasEnded(void) const
   {
      return nFadeOutSteps > fadeOutDuration;
   }

   /*
    * Return true if any part of the particle is inside the window.
    */
   bool universe::isVisible(const particle &p)
   {
      return
      (
         fabs(p.pos.x) < halfWorldDim.x + p.radius &&
         fabs(p.pos.y) < halfWorldDim.y + p.radius
      );
   }

   /*
    * Return true if every visible particle is connected to every other by a chain of particles that
    * are touching (or very nearly so).  Particles outside the window are not required to be in the
    * clump, since some may have escaped its gravity and will never return.
    */
   bool universe::allVisibleInOneClump(void)
   {
      if (galaxy) return false; // Stars do not form clumps, as they do not collide.

      const double maxGap = maxTouchingGap * radiusOfMass(minMass);

      std::vector<bool>         found(pVectorOld.size(), false);
      std::vector<unsigned int> clump;

      // Start with the first visible particle.
      for (unsigned int i = 0; i < pVectorOld.size() && clump.empty(); ++i)
      {
         if (isVisible(pVectorOld[i]))
         {
            found[i] = true;
            clump.push_back(i);
         }
      }

      // Repeatedly add the neighbours of the particles found so far.

      for (unsigned int i = 0; i < clump.size(); ++i)
      {
         for (unsigned int j = 0; j < pVectorOld.size(); ++j)
         {
            const particle &p1  = pVectorOld[clump[i]],
                           &p2  = pVectorOld[j];
            const double    gap = magnitude(displacement(p1, p2)) - p1.radius - p2.radius;

            if (!found[j] && gap < maxGap)
            {
               found[j] = true;
               clump.push_back(j);
            }
         }
      }

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         if (!found[i] && isVisible(pVectorOld[i])) return false;
      }

      return true;
   }

   /*
    * Return the brightness at which to draw the universe (range [0.0, 1.0]).
    */
   double universe::brightness(void)
   {
      const double fadeIn  = (double)nSteps / fadeInDuration,
                   fadeOut = 1.0 - (double)nFadeOutSteps / fadeOutDuration;

      return std::max(0.0, std::min(1.0, std::min(fadeIn, fadeOut)));
   }

   /*
    * For each particle j in the OLD array, find the displacement to it from particle i, and the
    * strength of the gravity between them, which is the force divided by the distance.  (The
    * displacement is zero for particle i itself, so there is no force.)
    *
    * This does the same as displacement() and gravForce(), but the loops are simple enough for the
    * compiler to use instructions that process two particles at once.
    */
   void universe::findGravity(int i, gravityData &data) const
   {
      const int           n         = pVectorOld.size();
      const double *const xs        = &positionsX[0],
                   *const ys        = &positionsY[0],
                   *const ms        = &masses[0],
                   *const rs        = &radii[0];
      double       *const dx        = &data.dx[0],
                   *const dy        = &data.dy[0],
                   *const strengths = &data.strengths[0];
      const double        x         = xs[i],
                          y         = ys[i],
                          m         = ms[i],
                          r         = rs[i],
                          g         = G,
                          least     = minGravityDistance;

      #pragma omp simd
      for (int j = 0; j < n; ++j)
      {
         dx[j] = xs[j] - x;
         dy[j] = ys[j] - y;
      }

      if (wrapEdges)
      {
         const double halfW = halfWorldDim.x, w = 2.0 * halfW,
                      halfH = halfWorldDim.y, h = 2.0 * halfH;

         #pragma omp simd
         for (int j = 0; j < n; ++j)
         {
            const double a = dx[j],
                         b = dy[j];

            dx[j] = a - ((a > halfW)? w: 0.0) + ((a < -halfW)? w: 0.0);
            dy[j] = b - ((b > halfH)? h: 0.0) + ((b < -halfH)? h: 0.0);
         }
      }

      #pragma omp simd
      for (int j = 0; j < n; ++j)
      {
         const double d           = sqrt(dx[j] * dx[j] + dy[j] * dy[j]),
                      touching    = r + rs[j],
                      minDistance = (touching < least)? least: touching,
                      limited     = (d < minDistance)? minDistance: d,
                      divisor     = limited * limited * d;

         strengths[j] = (g * (m * ms[j])) / ((divisor > 0.0)? divisor: 1.0);
      }
   }

   /*
    * Return the total force on particle i due to the gravity found by findGravity().
    */
   rec2vector universe::sumGravity(int i, const gravityData &data) const
   {
      const int  n = pVectorOld.size();
      rec2vector sum(0.0, 0.0);

      for (int j = 0; j < n; ++j)
      {
         if (j != i) sum += rec2vector(data.dx[j], data.dy[j]) * data.strengths[j];
      }

      return sum;
   }

   /*
    * As for sumGravity(), but for when wrapGravity is true.
    *
    * A particle is then attracted to another not only by the shortest route, but by every route
    * that crosses the edges of the window any number of times.  This is the same as if the window
    * were surrounded by endless copies of itself.  The force due to all the copies of a particle except
    * the nearest varies smoothly with the displacement to the nearest, so can be found accurately
    * from the nearest values in the grid (see findCopiesForces()).
    */
   rec2vector universe::sumGravityOfCopies(int i, gravityData &data) const
   {
      const int           n       = pVectorOld.size(),
                          nCells  = nCopiesForcesIntervals; // In each row and column of the grid.
      const double *const dx      = &data.dx[0],
                   *const dy      = &data.dy[0];
      double       *const us      = &data.us[0],
                   *const vs      = &data.vs[0];
      int          *const corners = &data.corners[0];
      const double        halfW   = halfWorldDim.x,
                          halfH   = halfWorldDim.y,
                          scaleX  = copiesForcesScale.x,
                          scaleY  = copiesForcesScale.y;

      // Find the grid square that contains each displacement, and the position within that square.
      #pragma omp simd
      for (int j = 0; j < n; ++j)
      {
         const double x = (dx[j] + halfW) * scaleX,
                      y = (dy[j] + halfH) * scaleY;

         int col = (int)x,
             row = (int)y;

         col = (col < nCells - 1)? col: nCells - 1;
         row = (row < nCells - 1)? row: nCells - 1;
         col = (col > 0)? col: 0;
         row = (row > 0)? row: 0;

         us[j]      = x - col;
         vs[j]      = y - row;
         corners[j] = row * (nCells + 1) + col;
      }

      // Each variable of type __m128d holds both the x and y components of a vector, so that one
      // instruction can process both.
      __m128d sum = _mm_setzero_pd();

      for (int j = 0; j < n; ++j)
      {
         if (j == i) continue;

         // Find the weighted mean of the values at the four corners of the grid square.
         const double *const f1 = &copiesForces[corners[j]].x,
                      *const f2 = &copiesForces[corners[j] + nCells + 1].x;
         const double        u  = us[j],
                             v  = vs[j];

         const __m128d
         v11     = _mm_mul_pd(_mm_set1_pd((1.0 - u) * (1.0 - v)), _mm_loadu_pd(f1    )),
         v12     = _mm_mul_pd(_mm_set1_pd(       u  * (1.0 - v)), _mm_loadu_pd(f1 + 2)),
         v21     = _mm_mul_pd(_mm_set1_pd((1.0 - u) *        v ), _mm_loadu_pd(f2    )),
         v22     = _mm_mul_pd(_mm_set1_pd(       u  *        v ), _mm_loadu_pd(f2 + 2)),
         mean    = _mm_add_pd(_mm_add_pd(_mm_add_pd(v11, v12), v21), v22),
         nearest = _mm_mul_pd(_mm_set1_pd(data.strengths[j]), _mm_set_pd(dy[j], dx[j])),
         copies  = _mm_mul_pd(_mm_set1_pd(masses[i] * masses[j]), mean);

         sum = _mm_add_pd(_mm_add_pd(sum, nearest), copies);
      }

      double components[2];
      _mm_storeu_pd(components, sum);

      return rec2vector(components[0], components[1]);
   }

   /*
    * Calculate the gravitational force on each particle in the OLD array.
    */
   void universe::findForces(void)
   {
      forces.resize(pVectorOld.size());

      if (galaxy) findGalaxyForces(); else findPairForces();

      maxAcceleration = 0.0;

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         maxAcceleration = std::max(maxAcceleration, magnitude(forces[i]) / pVectorOld[i].mass);
      }
   }

   /*
    * Find the gravity between every pair of particles.
    */
   void universe::findPairForces(void)
   {
      // Sum the forces on each particle.  The particles are shared between several threads, each of
      // which must change only the forces on its own particles.  Therefore the force between each
      // pair is calculated twice, once for each particle.  The result does not depend on nThreads.
      const int n        = pVectorOld.size(),
                nThreads = chooseNumberOfThreads(n);

      // The processor can do each calculation for two particles at once if the data is in separate
      // arrays.  This is also faster because the rest of each particle need not be read.
      positionsX.resize(n);
      positionsY.resize(n);
      masses    .resize(n);
      radii     .resize(n);

      for (int i = 0; i < n; ++i)
      {
         positionsX[i] = pVectorOld[i].pos.x;
         positionsY[i] = pVectorOld[i].pos.y;
         masses    [i] = pVectorOld[i].mass;
         radii     [i] = pVectorOld[i].radius;
      }

      #pragma omp parallel num_threads(nThreads)
      {
         gravityData data(n);

         // Small batches are used because some processors have both fast and slow cores.
         #pragma omp for schedule(dynamic, particlesPerBatch)
         for (int i = 0; i < n; ++i)
         {
            findGravity(i, data);

            forces[i] =
               (wrapEdges && wrapGravity)? sumGravityOfCopies(i, data): sumGravity(i, data);
         }
      }
   }

   /*
    * Find the gravity in a galaxy, including that of its unseen mass.
    *
    * There are too many stars to consider every pair.  Gravity does not become stronger within
    * minGravityDistance, so it varies little between the points of a grid, and can be found from
    * those.  Pairs that include the black hole, as it is so heavy, or any of the few stars that
    * leave the grid are considered exactly.
    */
   void universe::findGalaxyForces(void)
   {
      const int         n = pVectorOld.size();
      std::vector<bool> onGrid(n, false);

      grid.setShape(gridSize * galaxyRadius, minGravityDistance);
      grid.clear();

      for (int i = 1; i < n; ++i)
      {
         const particle &p = pVectorOld[i];

         onGrid[i] = grid.contains(p.pos.x, p.pos.y);

         if (onGrid[i]) grid.addMass(p.pos.x, p.pos.y, p.mass);
      }

      grid.findGravity(chooseNumberOfThreads(n));

      for (int i = 0; i < n; ++i)
      {
         const particle &p = pVectorOld[i];
         const double    d = magnitude(p.pos);

         forces[i] = rec2vector(0.0, 0.0);

         if (onGrid[i]) forces[i] += grid.gravityAt(p.pos.x, p.pos.y) * (G * p.mass);
         if (d > 0.0  ) forces[i] -= p.pos * (p.mass * unseenPull(d) / d);
      }

      for (int i = 0; i < n; ++i)
      {
         if (onGrid[i]) continue;

         for (int j = 0; j < n; ++j)
         {
            // Consider each pair once.
            if (j == i || (!onGrid[j] && j < i)) continue;

            const particle  &p1    = pVectorOld[i],
                            &p2    = pVectorOld[j];
            const rec2vector force = gravForce
            (
               p2.pos - p1.pos, p1.mass * p2.mass,
               std::max(minGravityDistance, p1.radius + p2.radius)
            );

            forces[i] += force;
            forces[j] -= force;
         }
      }
   }

   /*
    * Calculate new position and velocity for all particles,
    * resulting from their acceleration due to the gravitational
    * force between them and all other particles over the small period timeStep.
    * Data from the OLD array is used to produce new data for particle i in the NEW array.
    * This may result in overlap, as collisions are not detected here.
    */
   void universe::moveParticles(const double &timeStep)
   {
      assert(timeStep >= 0.0);

      findForces();

      // Each velocity is that at the middle of a step, so must be changed by the acceleration
      // during the time from the middle of the previous step to the middle of this one.  Otherwise
      // orbits that are not circular would shrink, since steps are shorter when particles move
      // faster.
      const double velTimeStep =
         (previousTimeStep > 0.0)? (previousTimeStep + timeStep) / 2.0: timeStep;

      previousTimeStep = timeStep;

      // Set new velocities.
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         pVectorNew[i].vel = pVectorOld[i].vel + (forces[i] / pVectorOld[i].mass) * velTimeStep;
      }

      if (gasDrag > 0.0 && centralMass > 0.0 && !wrapEdges)
      {
         applyGasDrag(timeStep);

         if (gasHalfLife > 0.0) gasLeft *= pow(0.5, timeStep / gasHalfLife);
      }

      // If accretion is true, particles that would rest against each other instead overlap.
      if (!accretion && !galaxy) supportTouchingParticles(timeStep);

      // Set new positions.
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         pVectorNew[i].pos = pVectorOld[i].pos + pVectorNew[i].vel * timeStep;
      }
   }

   /*
    * Change the velocities in the NEW array to include the drag of the gas that surrounded the young
    * Sun, from which the planets formed.  The gas moves in circular orbits about the central body,
    * so drag gradually makes the orbits of the particles circular.
    *
    * The drag force is proportional to the velocity of the particle relative to the gas, and to the
    * area that it presents to the gas.  (This is true of particles smaller than the mean free path
    * of the gas molecules.)  Heavy particles are therefore slowed less than light ones.
    *
    * The gas is held by the gravity of the central body, so any momentum that it gains is passed on
    * to the central body.  The total momentum is therefore unchanged.
    */
   void universe::applyGasDrag(double timeStep)
   {
      const particle                                 &sun = pVectorOld[0];
      std::vector<std::pair<double, unsigned int> >   distances;
      sortByDistance(distances);

      const rec2vector sunVel     = pVectorNew[0].vel;
      double           innerMass  = sun.mass; // Total mass as close or closer to the centre.
      rec2vector       momentum(0.0, 0.0);    // Gained by the particles.

      for (unsigned int k = 0; k < distances.size(); ++k)
      {
         const double       r = distances[k].first;
         const unsigned int i = distances[k].second;
         const particle    &p = pVectorOld[i];

         if (r == 0.0) continue; // There is no direction in which to orbit.

         innerMass += p.mass;

         if (isInBulge(i)) continue; // The gas of a galaxy is in its disc.

         // Find the velocity of a circular orbit.  The NEW velocities are those at the middle of the
         // time step, so the position at that time must be used, or orbits would slowly expand.
         // The mass of the particle itself also affects its speed in a circular orbit, so must be
         // included, or orbits would slowly shrink.
         const rec2vector d      = p.pos - sun.pos + (pVectorNew[i].vel - sunVel) * (0.5 * timeStep),
                          gasVel = sunVel + rec2vector(-d.y, d.x) * (orbitalSpeed(r, innerMass) / r);

         // The relative velocity decreases exponentially with time.
         const double     area     = (p.radius * p.radius) / (unitRadius * unitRadius),
                          fraction = 1.0 - exp(-gasDrag * gasLeft * area / p.mass * timeStep);
         const rec2vector change   = fraction * (gasVel - pVectorNew[i].vel);

         pVectorNew[i].vel += change;
         momentum          += p.mass * change;
      }

      pVectorNew[0].vel -= momentum / sun.mass;
   }

   /*
    * Return the average of the masses returned by randomMass().
    */
   double universe::averageMass(double minMass, double maxMass)
   {
      if (minMass >= maxMass) return minMass;

      // The integral of (mass * number) divided by the integral of number.
      const double k = 1.0 - massExponent;

      return (pow(maxMass, k + 1.0) - pow(minMass, k + 1.0)) / (k + 1.0)
           / ((pow(maxMass, k      ) - pow(minMass, k      )) /  k       );
   }

   /*
    * Return the radius of a particle, given its mass.
    * All particles except black holes have the same density, so volume is proportional to mass.
    */
   double universe::radiusOfMass(double mass) const
   {
      return unitRadius * pow(mass, 1.0 / 3.0);
   }

   /*
    * Merge particles in the NEW array that are touching, if either is a black hole, or that
    * overlap entirely, if accretion is true.
    */
   void universe::mergeParticles(void)
   {
      if (galaxy) return; // A group of stars is much too large for a black hole to absorb.

      std::vector<bool> absorbed(pVectorNew.size(), false),
                        merged(pVectorNew.size(), false);

      for (unsigned int i = 0; i < pVectorNew.size(); ++i)
      {
         if (!pVectorNew[i].isBlackHole || absorbed[i]) continue;

         const bool isCentral = (i == 0 && centralMass > 0.0);

         for (unsigned int j = 0; j < pVectorNew.size(); ++j)
         {
            if (j == i || absorbed[j]) continue;

            if (!detectParticleOverlap(pVectorNew[i], pVectorNew[j])) continue;

            // Of two black holes, the heavier absorbs the lighter (unless one is the central body).
            if (pVectorNew[j].isBlackHole && !isCentral)
            {
               if (j == 0 && centralMass > 0.0)             continue;
               if (pVectorNew[j].mass > pVectorNew[i].mass) continue;
            }

            absorbParticle(pVectorNew[i], pVectorNew[j]);
            absorbed[j] = true;

            if (replaceCentralBody(pVectorNew, absorbed, i, j))
            {
               pVectorOld[j] = pVectorNew[j];
               break;
            }
         }

         pVectorOld[i] = pVectorNew[i];
      }

      if (accretion)
      {
         updateClosePairs();

         for (unsigned int k = 0; k < closePairs.size(); ++k)
         {
            const unsigned int i = closePairs[k].first,
                               j = closePairs[k].second;

            // A particle merges no more than once in each step, since its OLD position then no
            // longer applies.
            if (absorbed[i] || absorbed[j] || merged[i] || merged[j]) continue;

            if (!canOverlap(i, j) || !overlappedEntirely(i, j)) continue;

            absorbParticle(pVectorNew[i], pVectorNew[j]);
            pVectorOld[i] = pVectorNew[i];
            merged[i]     = true;
            absorbed[j]   = true;
         }
      }

      removeParticles(absorbed);
   }

   /*
    * Given that particle i has absorbed particle j, if j was the central body then make i the
    * central body instead, by moving it to j.  Return true if this was done.
    */
   bool universe::replaceCentralBody
   (
      std::vector<particle> &particles,
      std::vector<bool>     &absorbed,
      unsigned int           i,
      unsigned int           j
   )
   {
      if (j != 0 || centralMass <= 0.0) return false;

      particles[j] = particles[i];
      absorbed[j]  = false;
      absorbed[i]  = true;

      return true;
   }

   /*
    * Return true if particles i and j can pass into each other instead of colliding.  This is so if
    * accretion is true, unless they are only now meeting, and fast enough to rebound.
    */
   bool universe::canOverlap(unsigned int i, unsigned int j)
   {
      if (!accretion) return false;

      const particle &p1 = pVectorOld[i],
                     &p2 = pVectorOld[j];

      if (detectParticleOverlap(p1, p2)) return true;

      // The OLD velocities must be used, since strong gravity can make even resting particles
      // approach each other faster than this in the NEW array.
      const rec2vector d = displacement(p1, p2);

      return vectDotProduct(p1.vel - p2.vel, d) < restingSpeed * magnitude(d);
   }

   /*
    * Return true if the smaller of particles i and j was entirely inside the larger at any time
    * during the current step.  (Allow it to protrude slightly, since otherwise particles of equal
    * size would have to be at exactly the same position.)
    */
   bool universe::overlappedEntirely(unsigned int i, unsigned int j)
   {
      const double r1          = pVectorNew[i].radius,
                   r2          = pVectorNew[j].radius,
                   maxDistance = fabs(r1 - r2) + maxProtrusion * std::min(r1, r2);

      // Find the shortest distance between them, given that they moved in straight lines.
      const rec2vector start  = displacement(pVectorOld[i], pVectorOld[j]),
                       change = displacement(pVectorNew[i], pVectorNew[j]) - start;
      const double     square = vectDotProduct(change, change),
                       t      = (square > 0.0)? -vectDotProduct(start, change) / square: 0.0;

      return magnitude(start + std::max(0.0, std::min(1.0, t)) * change) <= maxDistance;
   }

   /*
    * Add particle p2 to p1.  (Particle p2 must then be removed.)
    *
    * This is a perfectly inelastic collision, so the total mass, the total momentum, and the centre
    * of mass are unchanged.  The kinetic energy lost would become heat, and the angular momentum lost
    * would become rotation of the particle about its own axis.  Neither of these is simulated.
    */
   void universe::absorbParticle(particle &p1, const particle &p2)
   {
      const double     share  = p2.mass / (p1.mass + p2.mass);
      const rec2vector d      = displacement(p1, p2),
                       relVel = p2.vel - p1.vel;

      // Include the angular momentum of their motion about each other.
      p1.spin += p2.spin + share * p1.mass * (d.x * relVel.y - d.y * relVel.x);

      p1.pos += share * d;
      p1.vel += share * relVel;

      // Keep the nature of the heavier particle, or of the star if only one of them is a star.
      const bool keepP2 =
         (isLuminous(p1) != isLuminous(p2))? isLuminous(p2): p2.mass > p1.mass;

      if (keepP2 && !p1.isBlackHole)
      {
         p1.red       = p2.red;
         p1.green     = p2.green;
         p1.blue      = p2.blue;
         p1.age       = p2.age;
         p1.isStar    = p2.isStar;

         p1.isNeutronStar  = p2.isNeutronStar;
         p1.colourPosition = p2.colourPosition;
      }

      p1.mass         += p2.mass;
      p1.absorbedMass += p2.mass;
      p1.nParts       += p2.nParts;
      updateRadius(p1);
   }

   /*
    * Set the radius of a particle according to its mass and nature.
    */
   void universe::updateRadius(particle &p) const
   {
      if      (p.isBlackHole  ) p.radius = radiusOfMass(p.mass / blackHoleDensity);
      else if (p.isNeutronStar) p.radius = radiusOfMass(p.mass / neutronStarDensity);
      else                      p.radius = radiusOfMass(p.mass);
   }

   /*
    * Turn a particle into a black hole with the same mass, position and velocity.
    */
   void universe::becomeBlackHole(particle &p) const
   {
      p.isBlackHole   = true;
      p.isStar        = false;
      p.isNeutronStar = false;
      p.absorbedMass  = p.mass;

      updateRadius(p);
      setBlackHoleColour(p);
   }

   /*
    * Find all the clumps of touching particles in the OLD array.  For each particle i, set
    * clumps[i] to the index of the first particle in its clump.  A particle that is not touching any
    * other, or that is a black hole, is in a clump by itself.
    */
   void universe::findClumps(std::vector<unsigned int> &clumps)
   {
      const double maxGap = maxTouchingGap * radiusOfMass(minMass);

      clumps.resize(pVectorOld.size());

      for (unsigned int i = 0; i < clumps.size(); ++i) clumps[i] = i;

      // Each particle refers to another in its clump with a lower index, or to itself if it is the
      // first.  Whenever two particles are touching, make one of their firsts refer to the other.
      for (unsigned int k = 0; k < closePairs.size(); ++k)
      {
         unsigned int    i  = closePairs[k].first,
                         j  = closePairs[k].second;
         const particle &p1 = pVectorOld[i],
                        &p2 = pVectorOld[j];

         if (magnitude(displacement(p1, p2)) - p1.radius - p2.radius >= maxGap) continue;

         while (clumps[i] != i) i = clumps[i] = clumps[clumps[i]];
         while (clumps[j] != j) j = clumps[j] = clumps[clumps[j]];

         clumps[std::max(i, j)] = std::min(i, j);
      }

      // Make every particle refer directly to the first.
      for (unsigned int i = 0; i < clumps.size(); ++i) clumps[i] = clumps[clumps[i]];
   }

   /*
    * Dust is dull until enough of it has gathered in a clump.  In a clump that grows large enough,
    * one particle becomes a star.  It gradually absorbs the others (see growStars()), and changes
    * from blue to red as it ages.  Heavy stars age faster, and at the end of their lives explode
    * (see explode()), leaving either a neutron star or a black hole.
    */
   void universe::evolveStars(double timeStep)
   {
      std::vector<unsigned int> clumps;
      findClumps(clumps);

      std::vector<double> clumpMasses(pVectorOld.size(), 0.0);

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         clumpMasses[clumps[i]] += pVectorOld[i].mass;
      }

      chooseStars(clumps, clumpMasses);

      const double colourFraction = 1.0 - exp(-timeStep / colourChangeTime);

      isEvolving = false;

      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         particle &p = pVectorOld[i];

         if (p.isBlackHole) continue;

         if (p.isStar)
         {
            // A star that has absorbed little of its clump so far ages as if it were complete.
            const double relativeMass = std::max(p.mass, starMass) / 1000.0;

            p.age += timeStep * pow(relativeMass, lifetimeExponent) / starLifetime;
            p.age  = std::min(p.age, 1.0);

            if (p.mass >= supernovaMass) isEvolving = true;
         }

         const colour current = {p.red, p.green, p.blue};
         const double clumpMass = clumpMasses[clumps[i]];
         setColour(p, mixColours(current, evolvedColour(p, clumpMass), colourFraction));
      }

      growStars(clumps, timeStep);
      explodeStars();
      updateFlashes(timeStep);
   }

   /*
    * In each clump that has enough mass but no star (or neutron star), make the heaviest particle a
    * star.
    * Once it is a star, it remains one even if its clump is broken up.
    */
   void universe::chooseStars
   (
      const std::vector<unsigned int> &clumps,
      const std::vector<double>       &clumpMasses
   )
   {
      const unsigned int        n = pVectorOld.size(); // Also used to mean 'no particle'.
      std::vector<unsigned int> heaviest(n, n);
      std::vector<bool>         hasStar(n, false);

      for (unsigned int i = 0; i < n; ++i)
      {
         const particle &p = pVectorOld[i];

         if (p.isBlackHole || clumpMasses[clumps[i]] < starMass) continue;

         if (isLuminous(p)) hasStar[clumps[i]] = true;

         unsigned int &h = heaviest[clumps[i]];
         if (h == n || p.mass > pVectorOld[h].mass) h = i;
      }

      for (unsigned int c = 0; c < n; ++c)
      {
         if (heaviest[c] != n && !hasStar[c]) pVectorOld[heaviest[c]].isStar = true;
      }
   }

   /*
    * Let each star (or neutron star) absorb the particles touching it, one at a time and closest
    * first, until it is the entire clump.  If there are several stars in a clump, only the heaviest
    * does so.
    */
   void universe::growStars(const std::vector<unsigned int> &clumps, double timeStep)
   {
      absorptionsDue += starGrowthRate * timeStep;

      const int nAbsorptions = (int)absorptionsDue;
      absorptionsDue -= nAbsorptions;

      const double       maxGap = maxTouchingGap * radiusOfMass(minMass);
      const unsigned int n      = pVectorOld.size(); // Also used to mean 'no particle'.

      // Find the heaviest star in each clump.
      std::vector<unsigned int> heaviest(n, n);

      for (unsigned int i = 0; i < n; ++i)
      {
         if (!isLuminous(pVectorOld[i])) continue;

         unsigned int &h = heaviest[clumps[i]];
         if (h == n || pVectorOld[i].mass > pVectorOld[h].mass) h = i;
      }

      for (unsigned int i = 0; i < n; ++i)
      {
         if (heaviest[clumps[i]] != n && heaviest[clumps[i]] != i) isEvolving = true;
      }

      std::vector<bool> absorbed(n, false);
      bool              anyAbsorbed = false;

      for (int a = 0; a < nAbsorptions; ++a)
      {
         // For each star, find the particle closest to touching the heaviest.
         std::vector<unsigned int> closest(n, n);
         std::vector<double>       gaps(n, maxGap);

         for (unsigned int k = 0; k < closePairs.size(); ++k)
         {
            unsigned int i = closePairs[k].first,
                         j = closePairs[k].second;

            if (absorbed[i] || absorbed[j]) continue;

            if (heaviest[clumps[j]] == j) std::swap(i, j);
            if (heaviest[clumps[i]] != i) continue;

            const particle &p1  = pVectorOld[i],
                           &p2  = pVectorOld[j];
            const double    gap = magnitude(displacement(p1, p2)) - p1.radius - p2.radius;

            if (gap < gaps[i])
            {
               gaps[i]    = gap;
               closest[i] = j;
            }
         }

         for (unsigned int i = 0; i < n; ++i)
         {
            if (closest[i] == n) continue;

            if (pVectorOld[i].isNeutronStar && random(0.0, 1.0) > neutronStarGrowth) continue;

            // Two stars that have just met are not yet in the same clump, so might each choose the
            // other, or the same particle.
            if (absorbed[i] || absorbed[closest[i]]) continue;

            absorbParticle(pVectorOld[i], pVectorOld[closest[i]]);
            absorbed[closest[i]] = true;
            anyAbsorbed          = true;

            replaceCentralBody(pVectorOld, absorbed, i, closest[i]);
         }
      }

      if (anyAbsorbed) updateAfterAbsorption(absorbed);
   }

   /*
    * Given that particles in the OLD array have absorbed others between time steps, remove each
    * particle i for which absorbed[i] is true, and make the NEW array the same.
    */
   void universe::updateAfterAbsorption(const std::vector<bool> &absorbed)
   {
      if (wrapEdges)
      {
         for (unsigned int i = 0; i < pVectorOld.size(); ++i) wrap(pVectorOld[i].pos);
      }

      pVectorNew = pVectorOld;
      removeParticles(absorbed);
      findClosePairs(pVectorNew);
   }

   /*
    * Explode each star that is heavy enough and has reached the end of its life, and turn each
    * neutron star that has become too heavy into a black hole.
    */
   void universe::explodeStars(void)
   {
      const unsigned int n       = pVectorOld.size(); // Not including any new particles.
      bool               changed = false;

      for (unsigned int i = 0; i < n; ++i)
      {
         const particle &p = pVectorOld[i];

         if (p.isStar && p.age >= 1.0 && p.mass >= supernovaMass)
         {
            explode(i);
            changed = true;
         }
         else if (p.isNeutronStar && p.mass >= neutronStarLimit)
         {
            becomeRemnant(pVectorOld[i], true);
            changed = true;
         }
      }

      if (!changed) return;

      updateAfterAbsorption(std::vector<bool>(pVectorOld.size(), false));
      findForces(); // The size of the next step depends on the greatest acceleration.
   }

   /*
    * Turn a particle into the remnant of a star: either a black hole or a neutron star.
    */
   void universe::becomeRemnant(particle &p, bool isHole)
   {
      if (isHole)
      {
         becomeBlackHole(p);
         return;
      }

      p.isStar        = false;
      p.isNeutronStar = true;

      updateRadius(p);
      setColour(p, neutronStarColour);
   }

   /*
    * Replace star i in the OLD array with a supernova.  Part of its mass remains as a remnant, and
    * the rest is thrown outwards as dust, which also receives the spin of the star, so that some
    * of it can go into orbit.  The total mass, momentum and angular momentum are unchanged.
    * The number of new particles is never more than the star had absorbed.
    *
    * The energy of the explosion comes from the collapse of the remnant.
    */
   void universe::explode(unsigned int i)
   {
      const particle star     = pVectorOld[i];
      const double   dustMass = star.mass * (1.0 - remnantFraction);

      // Choose masses at random, then increase them all slightly so that the total is correct.
      std::vector<double> masses;
      double              total = 0.0;

      while (masses.size() + 1 < star.nParts)
      {
         const double mass = randomMass(minMass, maxMass);

         if (total + mass > dustMass) break;

         masses.push_back(mass);
         total += mass;
      }

      if (masses.empty()) return;

      // Place the dust in rings around the remnant, avoiding any particles already there.
      // The heaviest is innermost, as in a real star.
      std::sort(masses.rbegin(), masses.rend());

      const unsigned int nExisting = pVectorOld.size();
      double             radius    = star.radius;
      rec2vector         dustPos(0.0, 0.0), dustVel(0.0, 0.0); // Averages, relative to the star.
      std::vector<particle> dust;

      for (unsigned int k = 0; k < masses.size(); )
      {
         const double spacing    = 2.2 * radiusOfMass(masses[k] * dustMass / total);
         const int    nPlaces    = std::max(1, (int)(2.0 * M_PI * radius / spacing));
         const double firstAngle = random(0.0, 2.0 * M_PI);

         for (int place = 0; place < nPlaces && k < masses.size(); ++place)
         {
            particle p = newParticle(masses[k] * dustMass / total);

            // Move each at random within the space that it has, so that the rings are not obvious.
            const double     angle      = firstAngle + 2.0 * M_PI * place / nPlaces,
                             shift      = random(0.0, 0.5 * spacing - p.radius),
                             shiftAngle = random(0.0, 2.0 * M_PI);
            const rec2vector d
            (
               radius * cos(angle) + shift * cos(shiftAngle),
               radius * sin(angle) + shift * sin(shiftAngle)
            );

            p.pos = star.pos + d;
            p.colourPosition = random(0.0, 1.0);
            setColour(p, hotDustColour);

            bool isFree = true;

            // If the star almost fills the window there may be no room, so allow overlaps.
            for (unsigned int j = 0; j < nExisting && isFree && radius < halfWorldDim.y; ++j)
            {
               isFree = (j == i || !detectParticleOverlap(p, pVectorOld[j]));
            }

            if (!isFree) continue;

            p.vel = d; // Changed to the correct velocity below.
            dust.push_back(p);
            dustPos += p.mass / dustMass * d;
            ++k;
         }

         radius += spacing;
      }

      // The speed increases with distance, so that the dust spreads out without colliding.
      const double outerRadius = radius,
                   speed       = blastSpeed * sqrt(2.0 * G * star.mass / outerRadius);

      double inertia = 0.0; // (kg m^2) Moment of inertia of the dust.

      for (unsigned int k = 0; k < dust.size(); ++k)
      {
         inertia += dust[k].mass * vectDotProduct(dust[k].vel, dust[k].vel);
      }

      const double angularVelocity = star.spin / inertia;

      for (unsigned int k = 0; k < dust.size(); ++k)
      {
         const double r        = magnitude(dust[k].vel),
                      distance = (r - star.radius) / (outerRadius - star.radius), // From 0 to 1.
                      fraction = innerBlastSpeed + (1.0 - innerBlastSpeed) * distance
                               + random(-blastVariation, blastVariation);

         const rec2vector d = dust[k].vel;

         dust[k].vel = fraction * speed / r * d + angularVelocity * rec2vector(-d.y, d.x);
         dustVel    += dust[k].mass / dustMass * dust[k].vel;
      }

      // The remnant recoils if the dust is not evenly spread.
      particle     &remnant = pVectorOld[i];
      const double  recoil  = dustMass / (star.mass - dustMass);

      remnant.mass    = star.mass - dustMass;
      remnant.pos     = star.pos - recoil * dustPos;
      remnant.vel     = star.vel - recoil * dustVel;
      remnant.spin    = 0.0;
      remnant.nParts -= dust.size();
      becomeRemnant(remnant, star.mass >= blackHoleMass);

      for (unsigned int k = 0; k < dust.size(); ++k)
      {
         dust[k].vel += star.vel;
         pVectorOld.push_back(dust[k]);
      }

      flash f;
      f.pos        = star.pos;
      f.vel        = star.vel;
      f.radius     = 2.0 * outerRadius;
      f.growthRate = speed;
      f.brightness = 1.0;
      flashes.push_back(f);
   }

   /*
    * Expand and fade the flashes of light from supernovas, and remove those that can't be seen.
    */
   void universe::updateFlashes(double timeStep)
   {
      const double faintest = 0.005;

      std::vector<flash> visible;

      for (unsigned int i = 0; i < flashes.size(); ++i)
      {
         flash f = flashes[i];

         f.pos        += f.vel * timeStep;
         f.radius     += f.growthRate * timeStep;
         f.brightness *= pow(0.5, 1.0 / flashHalfLife);

         if (f.brightness > faintest) visible.push_back(f);
      }

      flashes.swap(visible);
   }

   /*
    * Remove from the universe each particle i for which absorbed[i] is true.
    */
   void universe::removeParticles(const std::vector<bool> &absorbed)
   {
      std::vector<unsigned int> newIndex(pVectorNew.size(), 0);
      unsigned int              nLeft = 0;

      for (unsigned int i = 0; i < pVectorNew.size(); ++i)
      {
         if (absorbed[i]) continue;

         newIndex[i]       = nLeft;
         pVectorOld[nLeft] = pVectorOld[i];
         pVectorNew[nLeft] = pVectorNew[i];
         ++nLeft;
      }

      if (nLeft == pVectorNew.size()) return;

      pVectorOld.resize(nLeft);
      pVectorNew.resize(nLeft);

      // Keep the contacts between the particles that are left.
      unsigned int nContacts = 0;

      for (unsigned int k = 0; k < contacts.size(); ++k)
      {
         contact c = contacts[k];

         if (absorbed[c.i] || absorbed[c.j]) continue;

         // A particle that has become a black hole no longer holds others apart.
         if (pVectorNew[newIndex[c.i]].isBlackHole) continue;
         if (pVectorNew[newIndex[c.j]].isBlackHole) continue;

         c.i = newIndex[c.i];
         c.j = newIndex[c.j];
         contacts[nContacts++] = c;
      }

      contacts.resize(nContacts);
      findClosePairs(pVectorNew);
   }

   /*
    * Find all the pairs of particles that might touch before any particle has moved far.
    * This takes time, so the same pairs are used for several time steps if possible.
    * Black holes are not included, since they absorb particles instead of holding them apart.
    */
   void universe::findClosePairs(const std::vector<particle> &particles)
   {
      // Two particles can each move by the least radius (see hasMovedFar()) before touching.
      // The addition of restingSpeed allows for the gap in supportTouchingParticles().
      const double maxGap = 2.0 * radiusOfMass(minMass) + restingSpeed;

      closePairs.clear();
      closePairsPos.resize(particles.size());

      // Sort the particles from left to right, so that each need be compared only with those that
      // are not too far to its right.
      std::vector<sweepItem> items;
      items.reserve(particles.size());
      double maxRadius = 0.0;

      for (unsigned int i = 0; i < particles.size(); ++i)
      {
         closePairsPos[i] = particles[i].pos;

         if (particles[i].isBlackHole) continue;

         sweepItem item;
         item.pos     = particles[i].pos;
         item.radius  = particles[i].radius;
         item.index   = i;
         item.sortedX = item.pos.x;

         if (wrapEdges)
         {
            rec2vector wrapped = item.pos;
            wrap(wrapped);
            item.sortedX = wrapped.x;
         }

         items.push_back(item);
         maxRadius = std::max(maxRadius, item.radius);
      }

      std::sort(items.begin(), items.end());

      const unsigned int nItems = items.size();

      for (unsigned int a = 0; a < nItems; ++a)
      {
         const sweepItem &item1 = items[a];

         // The addition of 0.001 allows for rounding errors.
         const double maxX = item1.sortedX + item1.radius + maxRadius + maxGap + 0.001;

         // If wrapEdges is true, continue from the right edge to the left edge.
         for (unsigned int n = 1; n < nItems; ++n)
         {
            const bool       isPastEdge = (a + n >= nItems);
            const sweepItem &item2      = items[(isPastEdge)? a + n - nItems: a + n];

            if (isPastEdge && !wrapEdges) break;
            if (item2.sortedX + ((isPastEdge)? 2.0 * halfWorldDim.x: 0.0) > maxX) break;

            const rec2vector d           = displacement(item1.pos, item2.pos);
            const double     maxDistance = item1.radius + item2.radius + maxGap;

            if (d.x * d.x + d.y * d.y < maxDistance * maxDistance)
            {
               closePairs.push_back
               (
                  std::make_pair
                  (
                     std::min(item1.index, item2.index), std::max(item1.index, item2.index)
                  )
               );
            }
         }
      }

      // If wrapEdges is true, two very large particles may be close in both directions.
      std::sort(closePairs.begin(), closePairs.end());
      closePairs.erase(std::unique(closePairs.begin(), closePairs.end()), closePairs.end());
   }

   /*
    * Find the close pairs again if any particle in the NEW array has moved far.
    */
   void universe::updateClosePairs(void)
   {
      for (unsigned int i = 0; i < pVectorNew.size(); ++i)
      {
         if (hasMovedFar(i))
         {
            findClosePairs(pVectorNew);
            return;
         }
      }
   }

   /*
    * Return true if particle i in the NEW array has moved so far since findClosePairs() was called
    * that it might touch a particle with which it is not paired.  (Also returns true if it has since
    * been wrapped to the opposite edge.  In that case finding the pairs again is merely unnecessary.)
    */
   bool universe::hasMovedFar(unsigned int i)
   {
      return magnitude(pVectorNew[i].pos - closePairsPos[i]) > radiusOfMass(minMass);
   }

   /*
    * For each pair of particles that are resting against each other (or very nearly so), limit the
    * speed at which they approach each other so that they will just touch at the end of timeStep.
    * This cancels the component of gravity that is opposed by the contact between the particles.
    *
    * This must be done before the particles are moved.  If resting contacts were instead left for
    * resolveCollisions() to correct, clumps of particles would slowly gain energy and spin apart.
    *
    * Changing the velocity of one particle affects all those touching it, so many passes are needed
    * before the velocities in a large clump are all consistent.  If too few passes are made, small
    * overlaps remain, and correcting them makes rotating clumps gradually spin faster.
    *
    * The pushes needed change little from one time step to the next, so fewer passes are needed if
    * those from the previous step are used as a first guess.  Each push may then be increased or
    * reduced, but never to less than zero, since particles that touch do not stick together.
    */
   void universe::supportTouchingParticles(const double &timeStep)
   {
      if (timeStep <= 0.0) return;

      std::vector<contact> oldContacts;
      oldContacts.swap(contacts);
      unsigned int old = 0; // Index of the first old contact not yet passed.

      for (unsigned int k = 0; k < closePairs.size(); ++k)
      {
         contact c;
         c.i = closePairs[k].first;
         c.j = closePairs[k].second;

         const rec2vector diff = displacement(pVectorOld[c.i], pVectorOld[c.j]);
         const double     d    = magnitude(diff),
                          gap  =
                             std::max(0.0, d - (pVectorOld[c.i].radius + pVectorOld[c.j].radius));

         if (d == 0.0 || gap > restingSpeed * timeStep) continue;

         c.unit             = diff / d;
         c.maxApproachSpeed = gap / timeStep;
         c.push             = 0.0;

         // Faster approaches are real collisions, and are left for resolveCollisions().
         // The OLD velocities must be used, since strong gravity can make even resting particles
         // approach each other faster than this in the NEW array.
         if (vectDotProduct(pVectorOld[c.i].vel - pVectorOld[c.j].vel, c.unit) >= restingSpeed)
         {
            continue;
         }

         // Find the same contact in the previous step.
         while
         (
            old < oldContacts.size() &&
            std::make_pair(oldContacts[old].i, oldContacts[old].j) < closePairs[k]
         )
         {
            ++old;
         }

         if (old < oldContacts.size() && oldContacts[old].i == c.i && oldContacts[old].j == c.j)
         {
            // The push needed to oppose gravity is proportional to the time step.
            c.push = oldContacts[old].push * timeStep / contactsTimeStep;
         }

         contacts.push_back(c);
      }

      contactsTimeStep = timeStep;

      adjustPushes();
   }

   /*
    * Adjust the pushes of all the contacts, and the velocities in the NEW array, until no particle
    * approaches another too fast (see supportTouchingParticles()).
    *
    * Clumps that are not touching do not affect each other, so they are shared between several
    * threads.  Each clump is given the same number of passes as if all the contacts had been dealt
    * with together, so the result does not depend on the number of threads.
    */
   void universe::adjustPushes(void)
   {
      std::vector<support>      supports;
      std::vector<supportClump> clumps;
      std::vector<unsigned int> order; // Index of each particle in velocities.

      findSupportClumps(supports, clumps, order);

      // These are compact copies, in which the particles of each clump are together.
      std::vector<rec2vector> velocities(pVectorNew.size());

      for (unsigned int i = 0; i < pVectorNew.size(); ++i) velocities[order[i]] = pVectorNew[i].vel;

      const int nClumps   = clumps.size(),
                maxPasses = 200,
                nContacts = contacts.size(),
                nThreads  = (nContacts < minContactsForThreads || nClumps < 2)? 1:
                            chooseNumberOfThreads(pVectorNew.size());

      // First make the passes that each clump needs by itself.
      #pragma omp parallel for schedule(dynamic) num_threads(nThreads)
      for (int k = 0; k < nClumps; ++k)
      {
         supportClump &c = clumps[k];

         beginSupport(supports, c, velocities);

         while (!c.isConsistent && c.nPasses < maxPasses) makePass(supports, c, velocities);
      }

      int nPasses = 0;
      for (int k = 0; k < nClumps; ++k) nPasses = std::max(nPasses, clumps[k].nPasses);

      // Then make passes until all the clumps have had the same number, and are still consistent.
      for (bool consistent = false; !consistent; ++nPasses)
      {
         #pragma omp parallel for schedule(dynamic) num_threads(nThreads)
         for (int k = 0; k < nClumps; ++k)
         {
            supportClump &c = clumps[k];

            while (!c.isSteady && c.nPasses < nPasses) makePass(supports, c, velocities);
         }

         consistent = true;
         for (int k = 0; k < nClumps; ++k) consistent = (consistent && clumps[k].isConsistent);

         if (nPasses >= maxPasses) break;
      }

      for (unsigned int k = 0; k < supports.size(); ++k)
      {
         contacts[supports[k].contactIndex].push = supports[k].push;
      }

      for (unsigned int i = 0; i < pVectorNew.size(); ++i) pVectorNew[i].vel = velocities[order[i]];
   }

   /*
    * Group the contacts into clumps of touching particles, with the largest first so that threads
    * can share them evenly.  The contacts of each clump are together, in their original order.
    * Set order[i] to the index of each particle i when they are also grouped by clump.
    */
   void universe::findSupportClumps
   (
      std::vector<support>      &supports,
      std::vector<supportClump> &clumps,
      std::vector<unsigned int> &order
   )
   const
   {
      const unsigned int nParticles = pVectorNew.size();

      // Find the first particle in the clump of each particle, as in findClumps().
      std::vector<unsigned int> firsts(nParticles);

      for (unsigned int i = 0; i < nParticles; ++i) firsts[i] = i;

      for (unsigned int k = 0; k < contacts.size(); ++k)
      {
         unsigned int i = contacts[k].i,
                      j = contacts[k].j;

         while (firsts[i] != i) i = firsts[i] = firsts[firsts[i]];
         while (firsts[j] != j) j = firsts[j] = firsts[firsts[j]];

         firsts[std::max(i, j)] = std::min(i, j);
      }

      for (unsigned int i = 0; i < nParticles; ++i) firsts[i] = firsts[firsts[i]];

      // Count the contacts and particles in each clump.
      std::vector<supportClump> counts(nParticles);

      for (unsigned int i = 0; i < nParticles; ++i)
      {
         counts[i].firstParticle = i;
         ++counts[firsts[i]].nParticles;
      }

      for (unsigned int k = 0; k < contacts.size(); ++k) ++counts[firsts[contacts[k].i]].nContacts;

      for (unsigned int i = 0; i < nParticles; ++i)
      {
         if (counts[i].nContacts > 0) clumps.push_back(counts[i]);
      }

      std::sort(clumps.begin(), clumps.end());

      // Decide where each clump begins.
      std::vector<unsigned int> nextSupport(nParticles), // Both are for the clump whose first
                                nextPlace(nParticles);   // particle is that with the same index.
      unsigned int nContactsSoFar  = 0,
                   nParticlesSoFar = 0;

      for (unsigned int k = 0; k < clumps.size(); ++k)
      {
         supportClump &c = clumps[k];

         nextSupport[c.firstParticle] = c.firstSupport = nContactsSoFar;
         nextPlace  [c.firstParticle] = nParticlesSoFar;
         nContactsSoFar  += c.nContacts;
         nParticlesSoFar += c.nParticles;
      }

      order.resize(nParticles);

      // Particles that are not touching any other are last.
      for (unsigned int i = 0; i < nParticles; ++i)
      {
         order[i] = (counts[firsts[i]].nContacts > 0)? nextPlace[firsts[i]]++: nParticlesSoFar++;
      }

      // Do the divisions beforehand.
      supports.resize(contacts.size());

      for (unsigned int k = 0; k < contacts.size(); ++k)
      {
         const contact &c = contacts[k];
         support       &s = supports[nextSupport[firsts[c.i]]++];

         s.i                = order[c.i];
         s.j                = order[c.j];
         s.unit             = c.unit;
         s.maxApproachSpeed = c.maxApproachSpeed;
         s.push             = c.push;
         s.inverseMass1     = 1.0 / pVectorOld[c.i].mass;
         s.inverseMass2     = 1.0 / pVectorOld[c.j].mass;
         s.effectiveMass    = 1.0 / (s.inverseMass1 + s.inverseMass2);
         s.contactIndex     = k;
      }
   }

   /*
    * Apply the pushes that are the first guess for a clump to the velocities of its particles.
    */
   void universe::beginSupport
   (
      const std::vector<support> &supports,
      const supportClump         &clump,
      std::vector<rec2vector>    &velocities
   )
   {
      for (unsigned int k = 0; k < clump.nContacts; ++k)
      {
         const support &s = supports[clump.firstSupport + k];

         velocities[s.i] -= s.push * s.inverseMass1 * s.unit;
         velocities[s.j] += s.push * s.inverseMass2 * s.unit;
      }
   }

   /*
    * Adjust the push of each contact in a clump once.
    */
   void universe::makePass
   (
      std::vector<support>    &supports,
      supportClump            &clump,
      std::vector<rec2vector> &velocities
   )
   {
      const double tolerance = 1e-6; // (m/s)

      bool consistent = true,
           steady     = true;

      for (unsigned int k = 0; k < clump.nContacts; ++k)
      {
         support      &s       = supports[clump.firstSupport + k];
         rec2vector   &v1      = velocities[s.i],
                      &v2      = velocities[s.j];
         const double  w1      = s.inverseMass1,
                       w2      = s.inverseMass2,
                       excess  = vectDotProduct(v1 - v2, s.unit) - s.maxApproachSpeed,
                       newPush = std::max(0.0, s.push + excess * s.effectiveMass),
                       change  = newPush - s.push;

         v1     -= change * w1 * s.unit;
         v2     += change * w2 * s.unit;
         s.push  = newPush;

         if (change != 0.0) steady = false;
         if (fabs(change) * std::max(w1, w2) > tolerance) consistent = false;
      }

      clump.isConsistent = consistent;
      clump.isSteady     = steady;
      ++clump.nPasses;
   }

   /*
    * Resolve all overlaps between particles in the NEW array.
    * Separating one pair may push a particle into another, so several passes are made.
    * Any small overlap remaining after the last pass is dealt with in the next time step.
    *
    * There are many more close pairs than overlaps, so most of the time is spent finding that pairs
    * do not overlap.  To save time, a compact copy of the data needed for that is used, and a pair
    * is checked again only if either particle has moved since, as otherwise the result would be the
    * same.
    */
   void universe::resolveCollisions(void)
   {
      if (galaxy) return; // Stars are so far apart that they almost never collide.

      const int maxPasses = 20;

      updateClosePairs();

      std::vector<outline> outlines(pVectorNew.size());

      for (unsigned int i = 0; i < pVectorNew.size(); ++i)
      {
         outlines[i].pos      = pVectorNew[i].pos;
         outlines[i].radius   = pVectorNew[i].radius;
         outlines[i].lastMove = -1; // So that all pairs are checked in the first pass.
      }

      for (int pass = 0; pass < maxPasses; ++pass)
      {
         bool overlapFound = false;

         for (unsigned int k = 0; k < closePairs.size(); ++k)
         {
            const std::pair<unsigned int, unsigned int> pair = closePairs[k];
            const unsigned int                          i    = pair.first,
                                                        j    = pair.second;

            // Skip the pair if neither has moved since it was checked in the previous pass.
            if (std::max(outlines[i].lastMove, outlines[j].lastMove) < pass - 1) continue;

            if (!outlinesOverlap(outlines[i], outlines[j]) || canOverlap(i, j)) continue;

            collideParticles(pVectorNew[i], pVectorNew[j]);
            overlapFound = true;

            outlines[i].pos      = pVectorNew[i].pos;
            outlines[j].pos      = pVectorNew[j].pos;
            outlines[i].lastMove = pass;
            outlines[j].lastMove = pass;

            if (hasMovedFar(i) || hasMovedFar(j))
            {
               // Find the pairs again, then continue with the one following the current one.
               // (The particles are now just touching, so the current one will be found again.)
               findClosePairs(pVectorNew);
               k = std::lower_bound(closePairs.begin(), closePairs.end(), pair)
                   - closePairs.begin();
            }
         }

         if (!overlapFound) break;
      }
   }

   /*
    * Given that p1 & p2 are overlapping, move them apart until they are just touching, and if they
    * are moving towards each other, update their velocities to their post-collision values.
    */
   void universe::collideParticles(particle &p1, particle &p2)
   {
      const rec2vector diff = displacement(p1, p2);
      const double     d    = magnitude(diff);

      // Create unit vectors in direction p1->p2 and p2->p1.
      // (If the particles are at the same position any direction will do.)
      rec2vector p1p2 = (d > 0.0)? diff / d: rec2vector(1.0, 0.0);
      rec2vector p2p1 = -p1p2;

      // The heavier a particle is, the less it is affected.  (If the masses are equal, each particle
      // provides half of the change in distance, and half of the change in relative velocity.)
      const double share1 = p2.mass / (p1.mass + p2.mass),
                   share2 = p1.mass / (p1.mass + p2.mass);

      // Move the particles apart by the overlap distance.
      const double overlap = p1.radius + p2.radius - d;
      p1.pos += overlap * share1 * p2p1;
      p2.pos += overlap * share2 * p1p2;

      // Calculate the speed at which the particles are approaching each other.
      const double impactVMag = vectDotProduct(p1.vel, p1p2) + vectDotProduct(p2.vel, p2p1);

      if (impactVMag <= 0.0)
      {
         return; // Already moving apart.
      }

      // Slow impacts do not rebound.  This allows particles held together by gravity to come to rest
      // against each other, instead of undergoing endless tiny collisions.
      const double coeff = (impactVMag < restingSpeed)? 0.0: reboundCoeff;

      const double reboundVMag = impactVMag * (1.0 + coeff);

      // Update p1 and p2 velocities.
      p1.vel += reboundVMag * share1 * p2p1;
      p2.vel += reboundVMag * share2 * p1p2;
   }
}

/*******************************************END*OF*FILE*******************************************/

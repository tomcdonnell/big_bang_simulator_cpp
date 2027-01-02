/**************************************************************************************************\
*
* "scenarios.cpp" - Random settings that are likely to result in interesting behaviour.
*
*                   If every setting were chosen independently the result would usually be dull, so
*                   instead one of several scenarios is chosen, each having its own ranges.
*
*          Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "scenarios.h"

#include "lib_tom_cpp/misc.h"

#include <stdlib.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;
   using TomsLibMisc::random;

   struct range
   {
      double least,
             greatest;
   };

   // The values are those of the settings of the same names (see "settings.h").
   struct scenario
   {
      range  nParticles, // The upper limit allows ordinary computers to keep up.
             maxMass   , // (The minimum mass is always 1 kg, with a radius of 2 m.)
             maxInitialV,
             initialRotation,
             centralMass,
             gasDrag    ,
             gasHalfLife,
             gravity    ,
             reboundCoeff;
      bool   accretion,
             wrapEdges, // If true, gravity also acts from all periodic images.
             galaxy;    // If true, only nParticles and gravity have an effect.
   };

   const scenario scenarios[] =
   {
      // Solar system: particles merge into planets that orbit the central body.
      {
         {100, 1500},  // Number of particles     : enough to build several planets.
         {1, 10},      // Max particle mass (kg)  : some begin larger, and so attract others sooner.
         {0.0, 0.5},   // Max initial velocity    : (m/s) low, so that orbits begin nearly circular.
         {90, 100},    // Initial angular velocity: (%) at or just below that of circular orbits.
         {8, 20},      // Central body mass       : heavy, so that it controls the orbits.
         {0.2, 2.0},   // Gas drag (g/s)          : light, to make orbits rounder as planets form.
         {10, 120},    // Gas half-life (min)     : gas disperses, so planets do not spiral inwards.
         {8, 20},      // Gravitational constant  : medium to strong, so that orbits are fast.
         {0.0, 0.5},   // Restitution             : low, so that fast impacts lose energy.
         true,         // Accretion               : yes, as planets form by merging.
         false,        // Periodic boundaries     : no, as orbits need a single centre.
         false         // Galaxy                  : no.
      },
      // Rotating cloud: spinning clumps orbit each other and collide.
      {
         {100, 1500},  // Number of particles     : enough for several clumps.
         {1, 20},      // Max particle mass (kg)  : full range, for clumps of mixed sizes.
         {0.0, 0.5},   // Max initial velocity    : (m/s) low, so that the rotation is not hidden.
         {20, 50},     // Initial angular velocity: (%) partial, as more makes clumps fly apart.
         {0, 0},       // Central body mass       : none, so that clumps orbit each other.
         {0, 0},       // Gas drag (g/s)          : none, as gas needs a central body.
         {0, 0},       // Gas half-life (min)     : not used.
         {3, 10},      // Gravitational constant  : weak to medium, so that collapse is gradual.
         {0.0, 0.6},   // Restitution             : low to medium, so that clumps can form.
         false,        // Accretion               : no, so that clumps are made of many particles.
         false,        // Periodic boundaries     : no, as they would prevent rotation.
         false         // Galaxy                  : no.
      },
      // Cosmic web: clumps grow everywhere, as there is no centre.
      {
         {300, 2000},  // Number of particles     : many, to fill the window with clumps.
         {1, 20},      // Max particle mass (kg)  : full range, as heavy particles start clumps.
         {0.0, 0.4},   // Max initial velocity    : (m/s) low, so that gravity soon takes over.
         {0, 0},       // Initial angular velocity: (%) none, as it needs a centre.
         {0, 0},       // Central body mass       : none, so that no place is special.
         {0, 0},       // Gas drag (g/s)          : none, as gas needs a central body.
         {0, 0},       // Gas half-life (min)     : not used.
         {1, 3},       // Gravitational constant  : very weak, so that clumps join slowly.
         {0.0, 0.5},   // Restitution             : low, so that particles stay in clumps.
         false,        // Accretion               : no, so that clumps are made of many particles.
         true,         // Periodic boundaries     : yes, so that there is no centre or edge.
         false         // Galaxy                  : no.
      },
      // Cosmic web of equal particles: as above, but clumps are regular, like crystals.
      {
         {300, 2000},  // Number of particles     : many, to fill the window with clumps.
         {1, 1},       // Max particle mass (kg)  : that of the minimum, so all are the same size.
         {0.0, 0.4},   // Max initial velocity    : (m/s) low, so that gravity soon takes over.
         {0, 0},       // Initial angular velocity: (%) none, as it needs a centre.
         {0, 0},       // Central body mass       : none, so that no place is special.
         {0, 0},       // Gas drag (g/s)          : none, as gas needs a central body.
         {0, 0},       // Gas half-life (min)     : not used.
         {1, 3},       // Gravitational constant  : very weak, so that clumps join slowly.
         {0.0, 0.5},   // Restitution             : low, so that particles stay in clumps.
         false,        // Accretion               : no, so that clumps are made of many particles.
         true,         // Periodic boundaries     : yes, so that there is no centre or edge.
         false         // Galaxy                  : no.
      },
      // Spiral galaxy: arms form in a rotating disc of stars.
      {
         {1500, 2500}, // Number of particles     : many, as arms are hard to see with few.
         {1, 1},       // Max particle mass (kg)  : not used, as all the particles are the same.
         {0, 0},       // Max initial velocity    : not used.
         {0, 0},       // Initial angular velocity: not used, as galaxies have their own.
         {0, 0},       // Central body mass       : not used, as for the above.
         {0, 0},       // Gas drag (g/s)          : not used, as for the above.
         {0, 0},       // Gas half-life (min)     : not used.
         {1.0, 2.5},   // Gravitational constant  : very weak, so that arms last for minutes.
         {0, 0},       // Restitution             : not used, as stars do not collide.
         false,        // Accretion               : not used, as for the above.
         false,        // Periodic boundaries     : not used.
         true          // Galaxy                  : yes.
      }
   };

   const int nScenarios = sizeof(scenarios) / sizeof(scenarios[0]);

   // Fraction of universes, of every type except galaxies, that have stellar evolution.
   const double evolutionProbability = 0.75;

   int chooseScenario(void);

   inline double randomValue(const range &r) {return random(r.least, r.greatest);}
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    *
    */
   void chooseRandomSettings(double settings[N_SETTINGS])
   {
      const scenario &s = scenarios[chooseScenario()];

      settings[N_PARTICLES      ] = (int)randomValue(s.nParticles);
      settings[MIN_MASS         ] = 1.0;
      settings[MAX_MASS         ] = randomValue(s.maxMass);
      settings[UNIT_RADIUS      ] = 2.0;
      settings[MAX_INITIAL_V    ] = randomValue(s.maxInitialV);
      settings[INITIAL_ROTATION ] = randomValue(s.initialRotation);
      settings[CENTRAL_MASS     ] = randomValue(s.centralMass);
      settings[GAS_DRAG         ] = randomValue(s.gasDrag);
      settings[GAS_HALF_LIFE    ] = randomValue(s.gasHalfLife);
      settings[GRAVITY          ] = randomValue(s.gravity);
      settings[REBOUND_COEFF    ] = randomValue(s.reboundCoeff);
      settings[ACCRETION        ] = (s.accretion)? 1.0: 0.0;
      settings[STELLAR_EVOLUTION] = (random(0.0, 1.0) < evolutionProbability)? 1.0: 0.0;
      settings[WRAP_EDGES       ] = (s.wrapEdges)? 1.0: 0.0;
      settings[WRAP_GRAVITY     ] = (s.wrapEdges)? 1.0: 0.0;
      settings[GALAXY           ] = (s.galaxy)? 1.0: 0.0;
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Return the index of a random scenario, which is never the same as the previous one.
    */
   int chooseScenario(void)
   {
      static int previous = -1;
      int        i;

      do i = rand() % nScenarios; while (i == previous);

      previous = i;

      return i;
   }
}

/*******************************************END*OF*FILE********************************************/

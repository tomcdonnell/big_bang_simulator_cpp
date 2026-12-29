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
             maxMass   , // (The minimum mass is always 1 kg.)
             maxInitialV,
             initialRotation,
             centralMass,
             gasDrag    ,
             gasHalfLife,
             gravity    ,
             reboundCoeff;
      double accretionProbability;
      bool   wrapEdges; // If true, gravity also acts from all periodic images.
   };

   const scenario scenarios[] =
   {
      // Solar system: particles merge into planets that orbit the central body.
      {
         {200, 400}, {1, 10}, {0.0, 0.5}, {90, 100}, {8, 20}, {0.2, 2.0}, {10, 120}, {8, 20},
         {0.0, 0.5}, 1.0, false
      },
      // Rings: as above, but particles do not merge.
      {
         {200, 400}, {1, 5}, {0.0, 0.3}, {100, 100}, {12, 20}, {0.0, 0.3}, {0, 0}, {5, 20},
         {0.0, 0.8}, 0.0, false
      },
      // Rotating cloud: spinning clumps orbit each other and collide.
      {
         {150, 350}, {1, 20}, {0.0, 0.5}, {20, 50}, {0, 0}, {0, 0}, {0, 0}, {3, 10},
         {0.0, 0.6}, 0.3, false
      },
      // Cosmic web: clumps grow everywhere, as there is no centre.
      {
         {300, 450}, {1, 20}, {0.0, 0.4}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {1, 3},
         {0.0, 0.5}, 0.3, true
      },
      // Bouncing gas: particles scatter, and are slow to form clumps.
      {
         {200, 300}, {1, 20}, {1.0, 2.5}, {0, 0}, {0, 0}, {0, 0}, {0, 0}, {5, 12},
         {0.8, 0.95}, 0.0, true
      }
   };

   const int nScenarios = sizeof(scenarios) / sizeof(scenarios[0]);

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

      settings[N_PARTICLES     ] = (int)randomValue(s.nParticles);
      settings[MIN_MASS        ] = 1.0;
      settings[MAX_MASS        ] = randomValue(s.maxMass);
      settings[MAX_INITIAL_V   ] = randomValue(s.maxInitialV);
      settings[INITIAL_ROTATION] = randomValue(s.initialRotation);
      settings[CENTRAL_MASS    ] = randomValue(s.centralMass);
      settings[GAS_DRAG        ] = randomValue(s.gasDrag);
      settings[GAS_HALF_LIFE   ] = randomValue(s.gasHalfLife);
      settings[GRAVITY         ] = randomValue(s.gravity);
      settings[REBOUND_COEFF   ] = randomValue(s.reboundCoeff);
      settings[ACCRETION       ] = (random(0.0, 1.0) < s.accretionProbability)? 1.0: 0.0;
      settings[WRAP_EDGES      ] = (s.wrapEdges)? 1.0: 0.0;
      settings[WRAP_GRAVITY    ] = (s.wrapEdges)? 1.0: 0.0;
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

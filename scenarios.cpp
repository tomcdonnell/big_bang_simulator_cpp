/**************************************************************************************************\
*
* "scenarios.cpp" - Groups of settings that are likely to result in interesting behaviour.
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
             greatest,
             typical; // Used if the scenario is selected in the settings window.
   };

   // The values are those of the settings of the same names (see "settings.h").  The typical ones
   // for "Cosmic web" should be the defaults, so that it is selected at first.
   struct scenario
   {
      const char *name,
                 *explanation; // For the settings window.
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
             wrapEdges,  // If true, gravity also acts from all periodic images.
             galaxy;     // If true, only gravity and the following have an effect.  If false, they
                         // are omitted.
      range  galaxyType, // Rounded down.
             nStars;     // (thousands) Takes the place of nParticles.
   };

   const scenario scenarios[] =
   {
      // Solar system: particles merge into planets that orbit the central body.
      {
         "Solar system",
         "Particles in nearly circular orbits around a heavy black hole merge into planets.  Gas "
         "drag makes the orbits rounder, until the gas disperses.",
         {100, 1500, 1000},  // Number of particles   : enough to build several planets.
         {1, 10, 5},         // Max particle mass (kg): some begin larger, to attract others.
         {0.0, 0.5, 0.2},    // Max initial velocity  : (m/s) low, so that orbits are near circular.
         {90, 100, 100},     // Initial rotation      : (%) at or just below circular orbits.
         {8, 20, 14},        // Central body mass     : heavy, so that it controls the orbits.
         {0.2, 2.0, 1},      // Gas drag (g/s)        : light, to make orbits rounder.
         {10, 120, 60},      // Gas half-life (min)   : disperses, so planets do not fall inwards.
         {8, 20, 14},        // Gravitational constant: medium to strong, so that orbits are fast.
         {0.0, 0.5, 0.1},    // Restitution           : low, so that fast impacts lose energy.
         true,               // Accretion             : yes, as planets form by merging.
         false,              // Periodic boundaries   : no, as orbits need a single centre.
         false               // Galaxy                : no.
      },
      // Rotating cloud: spinning clumps orbit each other and collide.
      {
         "Rotating cloud",
         "A rotating cloud of particles collapses under its own gravity, and breaks into spinning "
         "clumps that orbit each other and collide.  Large clumps become stars.",
         {100, 1500, 1000},  // Number of particles   : enough for several clumps.
         {1, 20, 20},        // Max particle mass (kg): full range, for clumps of mixed sizes.
         {0.0, 0.5, 0.2},    // Max initial velocity  : (m/s) low, so that rotation is not hidden.
         {20, 50, 35},       // Initial rotation      : (%) partial, as more makes clumps fly apart.
         {0, 0, 0},          // Central body mass     : none, so that clumps orbit each other.
         {0, 0, 0},          // Gas drag (g/s)        : none, as gas needs a central body.
         {0, 0, 0},          // Gas half-life (min)   : not used.
         {3, 10, 6},         // Gravitational constant: weak to medium, so that collapse is gradual.
         {0.0, 0.6, 0.1},    // Restitution           : low to medium, so that clumps can form.
         false,              // Accretion             : no, so that clumps have many particles.
         false,              // Periodic boundaries   : no, as they would prevent rotation.
         false               // Galaxy                : no.
      },
      // Cosmic web: clumps grow everywhere, as there is no centre.
      {
         "Cosmic web",
         "Particles fill a space that has no centre or edges.  Clumps form everywhere and "
         "gradually join, as galaxies do in the real universe.  Large clumps become stars.",
         {300, 2000, 1000},  // Number of particles   : many, to fill the window with clumps.
         {1, 20, 20},        // Max particle mass (kg): full range, as heavy particles start clumps.
         {0.0, 0.4, 0},      // Max initial velocity  : (m/s) low, so that gravity soon takes over.
         {0, 0, 0},          // Initial rotation      : (%) none, as it needs a centre.
         {0, 0, 0},          // Central body mass     : none, so that no place is special.
         {0, 0, 0},          // Gas drag (g/s)        : none, as gas needs a central body.
         {0, 0, 0},          // Gas half-life (min)   : not used.
         {1, 3, 1},          // Gravitational constant: very weak, so that clumps join slowly.
         {0.0, 0.5, 0.1},    // Restitution           : low, so that particles stay in clumps.
         false,              // Accretion             : no, so that clumps have many particles.
         true,               // Periodic boundaries   : yes, so that there is no centre or edge.
         false               // Galaxy                : no.
      },
      // Cosmic web of equal particles: as above, but clumps are regular, like crystals.
      {
         "Cosmic web of equal particles",
         "As above, but all the particles are the same size, so that they pack together in regular "
         "patterns, like the atoms of a crystal.",
         {300, 2000, 1000},  // Number of particles   : many, to fill the window with clumps.
         {1, 1, 1},          // Max particle mass (kg): equal to the minimum.
         {0.0, 0.4, 0},      // Max initial velocity  : (m/s) low, so that gravity soon takes over.
         {0, 0, 0},          // Initial rotation      : (%) none, as it needs a centre.
         {0, 0, 0},          // Central body mass     : none, so that no place is special.
         {0, 0, 0},          // Gas drag (g/s)        : none, as gas needs a central body.
         {0, 0, 0},          // Gas half-life (min)   : not used.
         {1, 3, 1},          // Gravitational constant: very weak, so that clumps join slowly.
         {0.0, 0.5, 0.1},    // Restitution           : low, so that particles stay in clumps.
         false,              // Accretion             : no, so that clumps have many particles.
         true,               // Periodic boundaries   : yes, so that there is no centre or edge.
         false               // Galaxy                : no.
      },
      // Spiral galaxy: arms form in a rotating disc of stars (except in the lenticular type).
      {
         "Spiral galaxy",
         "Each particle stands for many stars.  They begin as a smooth rotating disc, in a halo of "
         "dark matter.  Gravity makes spiral arms form, dissolve and form again.  See the Galaxy "
         "tab for other types.",
         {0, 0, 0},          // Number of particles   : not used, as galaxies need many more.
         {1, 1, 1},          // Max particle mass (kg): not used, as all are the same.
         {0, 0, 0},          // Max initial velocity  : not used.
         {0, 0, 0},          // Initial rotation      : not used, as galaxies have their own.
         {0, 0, 0},          // Central body mass     : not used, as for the above.
         {0, 0, 0},          // Gas drag (g/s)        : not used, as for the above.
         {0, 0, 0},          // Gas half-life (min)   : not used.
         {1.0, 2.5, 1.5},    // Gravitational constant: very weak, so that arms last for minutes.
         {0, 0, 0},          // Restitution           : not used, as stars do not collide.
         false,              // Accretion             : not used, as for the above.
         false,              // Periodic boundaries   : not used.
         true,               // Galaxy                : yes.
         {0, 3.999, 3},      // Galaxy type           : any of S0, Sa, Sb and Sc.
         {10, 25, 20}        // Number of stars       : (thousands) many, so that arms are clear.
      }
   };

   // If this changes, so must the limit for SCENARIO in "settings.cpp".
   const int numberOfScenarios = sizeof(scenarios) / sizeof(scenarios[0]);

   // Fraction of universes, of every type except galaxies, that have stellar evolution.
   const double evolutionProbability = 0.75;

   int chooseScenario(void);

   double randomValue (const range &r) {return random(r.least, r.greatest);}
   double typicalValue(const range &r) {return r.typical;}

   void setValues
   (
      const scenario &, double (*valueInRange)(const range &), double settings[N_SETTINGS]
   );
   void findTypicalPositions(int scenario, int positions[N_SETTINGS]);
   bool isSetBy(int id, const int scenarioPositions[N_SETTINGS]);
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    *
    */
   void chooseRandomSettings(double settings[N_SETTINGS])
   {
      setValues(scenarios[chooseScenario()], randomValue, settings);

      settings[STELLAR_EVOLUTION] = (random(0.0, 1.0) < evolutionProbability)? 1.0: 0.0;
   }

   /*
    *
    */
   int nScenarios(void)
   {
      return numberOfScenarios;
   }

   /*
    *
    */
   const char *scenarioName(int scenario)
   {
      return (scenario < numberOfScenarios)? scenarios[scenario].name: "Custom";
   }

   /*
    *
    */
   const char *scenarioExplanation(int scenario)
   {
      return
      (
         (scenario < numberOfScenarios)?
         scenarios[scenario].explanation:
         "The values in the other tabs do not match any of the above."
      );
   }

   /*
    * Replace the positions with those typical of the scenario, except for any that would then have
    * no effect.
    */
   void selectScenario(int scenario, int positions[N_SETTINGS])
   {
      int typical[N_SETTINGS];
      findTypicalPositions(scenario, typical);

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         if (isSetBy(id, typical)) positions[id] = typical[id];
      }

      positions[SCENARIO] = scenario;
   }

   /*
    * Return the scenario that the settings are based on.  This is the one last selected, even if
    * the settings have since been changed.  If none has been, it is one that matches the settings.
    */
   int findScenario(const int positions[N_SETTINGS])
   {
      int scenario = positions[SCENARIO];

      if (scenario == numberOfScenarios)
      {
         scenario = 0;

         while (scenario < numberOfScenarios && !matchesScenario(scenario, positions)) ++scenario;
      }

      return scenario;
   }

   /*
    * Return true if selectScenario() would not change the values of any settings.
    */
   bool matchesScenario(int scenario, const int positions[N_SETTINGS])
   {
      int typical[N_SETTINGS];
      findTypicalPositions(scenario, typical);

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         if (isSetBy(id, typical) && positions[id] != typical[id]) return false;
      }

      return true;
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

      do i = rand() % numberOfScenarios; while (i == previous);

      previous = i;

      return i;
   }

   /*
    * Set the value of each setting that is part of a scenario, except STELLAR_EVOLUTION.
    */
   void setValues
   (
      const scenario &s, double (*valueInRange)(const range &), double settings[N_SETTINGS]
   )
   {
      settings[N_PARTICLES      ] = (int)valueInRange(s.nParticles);
      settings[MIN_MASS         ] = 1.0;
      settings[MAX_MASS         ] = valueInRange(s.maxMass);
      settings[UNIT_RADIUS      ] = 2.0;
      settings[MAX_INITIAL_V    ] = valueInRange(s.maxInitialV);
      settings[INITIAL_ROTATION ] = valueInRange(s.initialRotation);
      settings[CENTRAL_MASS     ] = valueInRange(s.centralMass);
      settings[GAS_DRAG         ] = valueInRange(s.gasDrag);
      settings[GAS_HALF_LIFE    ] = valueInRange(s.gasHalfLife);
      settings[GRAVITY          ] = valueInRange(s.gravity);
      settings[REBOUND_COEFF    ] = valueInRange(s.reboundCoeff);
      settings[ACCRETION        ] = (s.accretion)? 1.0: 0.0;
      settings[WRAP_EDGES       ] = (s.wrapEdges)? 1.0: 0.0;
      settings[WRAP_GRAVITY     ] = (s.wrapEdges)? 1.0: 0.0;
      settings[GALAXY           ] = (s.galaxy)? 1.0: 0.0;
      settings[GALAXY_TYPE      ] = (int)valueInRange(s.galaxyType);
      settings[GALAXY_STARS     ] = valueInRange(s.nStars);
   }

   /*
    * Find the typical positions for the scenario.  Those that are not part of it are set to 0.
    */
   void findTypicalPositions(int scenario, int positions[N_SETTINGS])
   {
      double settings[N_SETTINGS] = {0.0};

      setValues(scenarios[scenario], typicalValue, settings);
      settings[STELLAR_EVOLUTION] = 1.0;

      for (int id = 0; id < N_SETTINGS; ++id) positions[id] = positionOfValue(id, settings[id]);
   }

   /*
    * Return true if the setting is part of a scenario, and has an effect in the one that has the
    * given positions.
    */
   bool isSetBy(int id, const int scenarioPositions[N_SETTINGS])
   {
      switch (id)
      {
       case SPEED_PERCENT :
       case REFRESH_PERIOD:
       case SHOW_MASSES   :
       case RANDOMIZE     :
       case SCENARIO      : return false;
       default            : return settingHasEffect(id, scenarioPositions);
      }
   }
}

/*******************************************END*OF*FILE********************************************/

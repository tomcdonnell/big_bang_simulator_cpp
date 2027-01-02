/**************************************************************************************************\
*
* "scenarios.h" - Groups of settings that are likely to result in interesting behaviour.
*
*        Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef SCENARIOS_H
#define SCENARIOS_H

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings.h"

// Function Declarations ///////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   // Replace all the settings that affect the physics.  The others are SPEED_PERCENT,
   // REFRESH_PERIOD, SHOW_MASSES and RANDOMIZE, and are not changed.
   void chooseRandomSettings(double settings[N_SETTINGS]);

   // The scenarios are numbered from 0 to nScenarios() - 1.  The number nScenarios() means that the
   // settings do not match any of them, and also has a name and explanation.
   int         nScenarios(void);
   const char *scenarioName(int scenario);
   const char *scenarioExplanation(int scenario);

   // These use slider positions (see settingInfo), as does the settings window.
   void selectScenario(int scenario, int positions[N_SETTINGS]);
   int  findScenario(const int positions[N_SETTINGS]);
}

#endif

/*******************************************END*OF*FILE********************************************/

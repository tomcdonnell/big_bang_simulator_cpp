/**************************************************************************************************\
*
* "scenarios.h" - Random settings that are likely to result in interesting behaviour.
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
}

#endif

/*******************************************END*OF*FILE********************************************/

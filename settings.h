/**************************************************************************************************\
*
* "settings.h" - Settings that can be changed by the user, and the window used to change them.
*
*       Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef SETTINGS_H
#define SETTINGS_H

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include <windows.h>

// Type Definitions ////////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   // The order must match that of the table in "settings.cpp", and of the controls in "settings.rc".
   enum settingId
   {
      N_PARTICLES    ,
      MIN_RADIUS     , // The initial radius of each particle is random and between these.  Neither
      MAX_RADIUS     , //   can be moved past the other in the settings window.
      MAX_INITIAL_V  , // Greatest initial velocity in each of the x and y directions.
      INITIAL_ROTATION, // Percentage of the rate that would balance gravity.
      CENTRAL_MASS   , // Multiple of the total mass of the other particles.
      GAS_DRAG       , // (g/s) See universe::gasDrag.
      GAS_HALF_LIFE  , // (simulated minutes) See universe::gasHalfLife.
      GRAVITY        , // Value of G if the total mass is 100 kg (see universe::G).
      REBOUND_COEFF  ,
      SPEED_PERCENT  ,
      REFRESH_PERIOD , // (minutes)
      ACCRETION      , // 0.0 = false, 1.0 = true.
      WRAP_EDGES     , // 0.0 = false, 1.0 = true.
      WRAP_GRAVITY   , // 0.0 = false, 1.0 = true.  Has no effect unless WRAP_EDGES is true.
      N_SETTINGS
   };
}

// Function Declarations ///////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   double loadSetting(settingId);

   int showSettingsWindow(HWND parent);
}

#endif

/*******************************************END*OF*FILE********************************************/

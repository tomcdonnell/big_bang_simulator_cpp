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
   // The order must match that of the table in "settings.cpp", and of the sliders in "settings.rc".
   enum settingId
   {
      N_PARTICLES    ,
      PARTICLE_RADIUS,
      GRAVITY        , // Value of G for 100 particles (see universe::G).
      REBOUND_COEFF  ,
      SPEED_PERCENT  ,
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

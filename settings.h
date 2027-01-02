/**************************************************************************************************\
*
* "settings.h" - Settings that can be changed by the user.
*
*       Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef SETTINGS_H
#define SETTINGS_H

// Type Definitions ////////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   // The order must match that of the table in "settings.cpp", and of the controls in
   // "settings.rc".
   // (There is no control for MAX_MASS, since that for MIN_MASS sets both.  GALAXY_TYPE and
   // SCENARIO each have a group of radio buttons.)
   enum settingId
   {
      N_PARTICLES      ,
      MIN_MASS         , // (kg) The initial mass of each particle is random and between these,
      MAX_MASS         , // (kg)   which share one slider that has two handles.
      UNIT_RADIUS      , // (m) Radius of a particle with a mass of 1 kg.
      MAX_INITIAL_V    , // Greatest initial velocity in each of the x and y directions.
      INITIAL_ROTATION , // Percentage of the rate that would balance gravity.
      CENTRAL_MASS     , // Multiple of the total mass of the other particles.
      GAS_DRAG         , // (g/s) See universe::gasDrag.
      GAS_HALF_LIFE    , // (simulated minutes) See universe::gasHalfLife.
      GRAVITY          , // Value of G if the total mass is 100 kg (see universe::G).
      REBOUND_COEFF    ,
      SPEED_PERCENT    ,
      REFRESH_PERIOD   , // (minutes)
      ACCRETION        , // 0.0 = false, 1.0 = true.
      STELLAR_EVOLUTION, // 0.0 = false, 1.0 = true.  See universe::evolveStars().
      WRAP_EDGES       , // 0.0 = false, 1.0 = true.
      WRAP_GRAVITY     , // 0.0 = false, 1.0 = true.  Has no effect unless WRAP_EDGES is true.
      SHOW_MASSES      , // 0.0 = false, 1.0 = true.  See universe::showMasses.
      GALAXY           , // 0.0 = false, 1.0 = true.  See universe::galaxy.
      GALAXY_TYPE      , // 0 to 3.  See universe::galaxyType.
      GALAXY_STARS     , // (thousands) Takes the place of N_PARTICLES if GALAXY is true.
      RANDOMIZE        , // 0.0 = false, 1.0 = true.  If true, see chooseRandomSettings().
      SCENARIO         , // The one last selected (see "scenarios.h").  Affects only what the
                         //   settings window displays.
      N_SETTINGS
   };

   /*
    * Sliders only have whole number positions.  The position of each is its value * stepsPerUnit.
    * There are enough steps for the sliders to seem continuous, but few enough that the mouse can
    * select almost any of them.  The position of a checkbox is 0 or 1.
    *
    * Earlier versions of this program saved positions instead of values, and had fewer steps.
    */
   struct settingInfo
   {
      const char *name;         // Name under which the value is saved.
      int         minValue,
                  maxValue,
                  stepsPerUnit;
      double      oldStep;      // Value of each step in the earlier versions.
      const char *format;       // Used to display the value (NULL for a checkbox).
   };

   extern const settingInfo settingInfos[N_SETTINGS];
}

// Function Declarations ///////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   double loadSetting(settingId);

   inline int minPosition(int id)
   {
      return settingInfos[id].minValue * settingInfos[id].stepsPerUnit;
   }

   inline int maxPosition(int id)
   {
      return settingInfos[id].maxValue * settingInfos[id].stepsPerUnit;
   }

   inline double valueOfPosition(int id, int position)
   {
      return (double)position / settingInfos[id].stepsPerUnit;
   }

   int  positionOfValue(int id, double value);
   int  defaultPosition(int id);
   int  loadPosition(int id);
   bool savePosition(int id, int position);

   bool settingHasEffect(int id, const int positions[N_SETTINGS]);
}

#endif

/*******************************************END*OF*FILE********************************************/

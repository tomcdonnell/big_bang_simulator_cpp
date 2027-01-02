/**************************************************************************************************\
*
* "settings_ids.h" - Numbers identifying the parts of the settings window.
*                    Used by both "settings_window.cpp" and "settings.rc".
*
*           Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef SETTINGS_IDS_H
#define SETTINGS_IDS_H

#define SETTINGS_WINDOW 1
#define DEFAULTS_BUTTON 10
#define TAB_CONTROL     11

// The page for each tab, numbered consecutively in the order of the tabs.
#define FIRST_PAGE      20
#define SCENARIOS_PAGE  20
#define PARTICLES_PAGE  21
#define PHYSICS_PAGE    22
#define STARS_PAGE      23
#define GALAXY_PAGE     24
#define DISPLAY_PAGE    25

#define FIRST_CONTROL   100 // One slider or checkbox for each setting, numbered consecutively.
#define FIRST_VALUE     200 // One value to display for each slider   , numbered consecutively.

// One radio button and one explanation for each scenario, and then for 'Custom'.
#define FIRST_SCENARIO             300
#define FIRST_SCENARIO_EXPLANATION 320

#define FIRST_GALAXY_TYPE 340 // One radio button for each type of galaxy.

#endif

/*******************************************END*OF*FILE********************************************/

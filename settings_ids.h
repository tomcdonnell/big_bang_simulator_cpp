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
#define PARTICLES_PAGE  20
#define PHYSICS_PAGE    21
#define STARS_PAGE      22
#define DISPLAY_PAGE    23

#define FIRST_CONTROL   100 // One slider or checkbox for each setting, numbered consecutively.
#define FIRST_VALUE     200 // One value to display for each slider   , numbered consecutively.

#endif

/*******************************************END*OF*FILE********************************************/

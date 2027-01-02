/**************************************************************************************************\
*
* "settings.cpp" - Settings that can be changed by the user, and the window used to change them.
*                  Settings are saved in the Windows registry.
*
*         Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "range_slider.h"
#include "settings.h"
#include "settings_ids.h"
#include "universe.h"

#include <commctrl.h>
#include <uxtheme.h>

#include <algorithm>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   const char registryKey[] = "Software\\Big Bang Simulator";

   /*
    * Sliders only have whole number positions.  The position of each is its value * stepsPerUnit.
    * There are enough steps for the sliders to seem continuous, but few enough that the mouse can
    * select almost any of them.  The position of a checkbox is 0 or 1.
    *
    * Earlier versions of this program saved positions instead of values, and had fewer steps.
    */
   struct settingInfo
   {
      const char *name;         // Name in registry.
      int         minValue,
                  maxValue,
                  stepsPerUnit;
      double      oldStep;      // Value of each step in the earlier versions.
      const char *format;       // Used to display the value (NULL for a checkbox).
   };

   const settingInfo infos[N_SETTINGS] =
   {
      {"Particles"        ,  2, 5000,    1, 1.0 , "%.0f"    }, // Must be a whole number.
      {"MinMass"          ,  1,   20,   10, 1.0 , "%.1f"    },
      {"MaxMass"          ,  1,   20,   10, 1.0 , "%.1f kg" },
      {"UnitRadius"       ,  1,  100,   10, 1.0 , "%.1f m"  },
      {"MaxInitialV"      ,  0,    5,  100, 0.1 , "%.2f m/s"},
      {"InitialRotation"  ,  0,  100,   10, 5.0 , "%.1f%%"  },
      {"CentralMass"      ,  0,   20,   20, 1.0 , "%.2f"    },
      {"GasDrag"          ,  0,    5,  100, 0.1 , "%.2f g/s"},
      {"GasHalfLife"      ,  0,  120,   10, 1.0 , "%.1f min"},
      {"Gravity"          ,  1,   40,   10, 1.0 , "%.1f"    },
      {"ReboundCoeff"     ,  0,    1, 1000, 0.01, "%.3f"    },
      {"SpeedPercent"     , 25,  200,    2, 5.0 , "%.1f%%"  },
      {"RefreshPeriod"    ,  1,   60,   10, 1.0 , "%.1f min"},
      {"Accretion"        ,  0,    1,    1, 1.0 , NULL      },
      {"StellarEvolution" ,  0,    1,    1, 1.0 , NULL      },
      {"WrapEdges"        ,  0,    1,    1, 1.0 , NULL      },
      {"WrapGravity"      ,  0,    1,    1, 1.0 , NULL      },
      {"ShowMasses"       ,  0,    1,    1, 1.0 , NULL      },
      {"Randomize"        ,  0,    1,    1, 1.0 , NULL      }
   };

   inline int minPosition(int id) {return infos[id].minValue * infos[id].stepsPerUnit;}
   inline int maxPosition(int id) {return infos[id].maxValue * infos[id].stepsPerUnit;}

   inline double valueOfPosition(int id, int position)
   {
      return (double)position / infos[id].stepsPerUnit;
   }

   // The names of the tabs, in order.  The page for each is in "settings.rc".
   const char *const tabNames[] = {"Particles", "Physics", "Stars", "Display"};
   const int         nTabs      = sizeof(tabNames) / sizeof(tabNames[0]);

   double defaultValue(int id);
   int    positionOfValue(int id, double value);
   int    defaultPosition(int id);
   int    loadPosition(int id);
   bool   savePosition(int id, int position);

   // The two masses share one slider.
   inline bool isMass(int id) {return id == MIN_MASS || id == MAX_MASS;}

   void createPages(HWND window);
   void showSelectedPage(HWND window);
   HWND getControl(HWND window, int controlId);

   void setPosition(HWND window, int id, int position);
   int  getPosition(HWND window, int id);
   void displayValue(HWND window, int id);
   void enableControls(HWND window);

   INT_PTR CALLBACK handleMessage(HWND, UINT, WPARAM, LPARAM);
   INT_PTR CALLBACK handlePageMessage(HWND, UINT, WPARAM, LPARAM);
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Return the value chosen by the user, or the default if none has been chosen.
    */
   double loadSetting(settingId id)
   {
      const int position = loadPosition(id);

      // The default might be between two slider positions, so must not be calculated from one.
      return (position == defaultPosition(id))? defaultValue(id): valueOfPosition(id, position);
   }

   /*
    * Display the settings window, and wait for it to be closed.
    */
   int showSettingsWindow(HWND parent)
   {
      INITCOMMONCONTROLSEX controls = {sizeof(controls), ICC_BAR_CLASSES | ICC_TAB_CLASSES};
      InitCommonControlsEx(&controls);
      registerRangeSlider();

      const INT_PTR result = DialogBoxParamA
      (
         GetModuleHandle(NULL), MAKEINTRESOURCEA(SETTINGS_WINDOW),
         IsWindow(parent)? parent: NULL, handleMessage, 0
      );

      return (result > 0)? EXIT_SUCCESS: EXIT_FAILURE;
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * The defaults are those of the universe class, so that they only need to be changed there.
    */
   double defaultValue(int id)
   {
      static const universe U;

      switch (id)
      {
       case N_PARTICLES      : return U.getNParticles();
       case MIN_MASS         : return U.getMinMass();
       case MAX_MASS         : return U.getMaxMass();
       case UNIT_RADIUS      : return U.getUnitRadius();
       case MAX_INITIAL_V    : return U.getMaxInitialV();
       case INITIAL_ROTATION : return U.getInitialRotation() * 100.0;
       case CENTRAL_MASS     : return U.getCentralMass();
       case GAS_DRAG         : return U.getGasDrag() * 1000.0;
       case GAS_HALF_LIFE    : return U.getGasHalfLife() / 60.0;
       case GRAVITY          : return U.getG() * U.getNParticles()
                                    * U.averageMass(U.getMinMass(), U.getMaxMass()) / 100.0;
       case REBOUND_COEFF    : return U.getReboundCoeff();
       case REFRESH_PERIOD   : return U.getRefreshPeriod();
       case ACCRETION        : return U.getAccretion();
       case STELLAR_EVOLUTION: return U.getStellarEvolution();
       case WRAP_EDGES       : return U.getWrapEdges();
       case WRAP_GRAVITY     : return U.getWrapGravity();
       case SHOW_MASSES      : return U.getShowMasses();
       case SPEED_PERCENT    : return 100.0;
       default             : return 0.0; // RANDOMIZE
      }
   }

   /*
    * Return the slider position nearest to the value.
    */
   int positionOfValue(int id, double value)
   {
      const double position = floor(value * infos[id].stepsPerUnit + 0.5);

      return (int)std::max((double)minPosition(id), std::min(position, (double)maxPosition(id)));
   }

   /*
    *
    */
   int defaultPosition(int id)
   {
      return positionOfValue(id, defaultValue(id));
   }

   /*
    * Return the slider position for the saved value, or for the default if none has been saved.
    */
   int loadPosition(int id)
   {
      // Values are saved as text.  Earlier versions saved the position, as a number.
      union {char text[32]; DWORD position;} data = {""};
      DWORD size = sizeof(data.text) - 1, // Leave room for a terminating zero.
            type = 0;
      HKEY  key;

      if (RegOpenKeyExA(HKEY_CURRENT_USER, registryKey, 0, KEY_READ, &key) != ERROR_SUCCESS)
      {
         return defaultPosition(id);
      }

      const LONG result =
         RegQueryValueExA(key, infos[id].name, NULL, &type, (BYTE *)data.text, &size);

      RegCloseKey(key);

      if (result != ERROR_SUCCESS) return defaultPosition(id);

      double value;

      if      (type == REG_DWORD) value = data.position * infos[id].oldStep;
      else if (type == REG_SZ   )
      {
         char *end;
         value = strtod(data.text, &end);

         if (end == data.text || *end != '\0') return defaultPosition(id);
      }
      else return defaultPosition(id);

      // Ignore values that this program could not have saved.  (The form of the condition is such
      // that a value that is not a number is also ignored.)
      if (!(value >= infos[id].minValue && value <= infos[id].maxValue)) return defaultPosition(id);

      return positionOfValue(id, value);
   }

   /*
    * Return false if unsuccessful.
    * Defaults are not saved, so that if they are changed in "universe.h" the change has an effect.
    */
   bool savePosition(int id, int position)
   {
      HKEY key;

      if
      (
         RegCreateKeyExA
         (
            HKEY_CURRENT_USER, registryKey, 0, NULL, 0, KEY_WRITE, NULL, &key, NULL
         )
         != ERROR_SUCCESS
      )
      {
         return false;
      }

      LONG result;

      if (position == defaultPosition(id))
      {
         result = RegDeleteValueA(key, infos[id].name);

         if (result == ERROR_FILE_NOT_FOUND) result = ERROR_SUCCESS; // There was no saved value.
      }
      else
      {
         char text[32];
         snprintf(text, sizeof(text), "%.10g", valueOfPosition(id, position));

         result = RegSetValueExA
         (
            key, infos[id].name, 0, REG_SZ, (const BYTE *)text, strlen(text) + 1
         );
      }

      RegCloseKey(key);

      return result == ERROR_SUCCESS;
   }

   /*
    * Create the tabs, and a page for each.  The pages are child windows that occupy the same space.
    */
   void createPages(HWND window)
   {
      const HWND tabs = GetDlgItem(window, TAB_CONTROL);

      SendMessage(tabs, TCM_SETPADDING, 0, MAKELPARAM(12, 4)); // (pixels) Space around each name.

      for (int i = 0; i < nTabs; ++i)
      {
         TCITEMA item = {TCIF_TEXT};
         item.pszText = (char *)tabNames[i];
         SendMessage(tabs, TCM_INSERTITEMA, i, (LPARAM)&item);
      }

      // Find the space inside the tab control, relative to the settings window.
      RECT area;
      GetWindowRect(tabs, &area);
      MapWindowPoints(NULL, window, (POINT *)&area, 2);
      SendMessage(tabs, TCM_ADJUSTRECT, FALSE, (LPARAM)&area);

      for (int i = 0; i < nTabs; ++i)
      {
         const HWND page = CreateDialogParamA
         (
            GetModuleHandle(NULL), MAKEINTRESOURCEA(FIRST_PAGE + i), window, handlePageMessage, 0
         );

         SetWindowLongPtr(page, GWLP_ID, FIRST_PAGE + i);
         EnableThemeDialogTexture(page, ETDT_ENABLETAB);

         SetWindowPos
         (
            page, HWND_TOP,
            area.left, area.top, area.right - area.left, area.bottom - area.top, SWP_NOACTIVATE
         );
      }

      showSelectedPage(window);
   }

   /*
    *
    */
   void showSelectedPage(HWND window)
   {
      const int selected = SendDlgItemMessage(window, TAB_CONTROL, TCM_GETCURSEL, 0, 0);

      for (int i = 0; i < nTabs; ++i)
      {
         ShowWindow(GetDlgItem(window, FIRST_PAGE + i), (i == selected)? SW_SHOW: SW_HIDE);
      }
   }

   /*
    * Return the control with the given id, whether it is on a page or in the settings window
    * itself, or NULL if there is none.
    */
   HWND getControl(HWND window, int controlId)
   {
      HWND control = GetDlgItem(window, controlId);

      for (int i = 0; i < nTabs && control == NULL; ++i)
      {
         control = GetDlgItem(GetDlgItem(window, FIRST_PAGE + i), controlId);
      }

      return control;
   }

   /*
    *
    */
   void setPosition(HWND window, int id, int position)
   {
      if (infos[id].format == NULL)
      {
         SendMessage
         (
            getControl(window, FIRST_CONTROL + id), BM_SETCHECK,
            (position == 1)? BST_CHECKED: BST_UNCHECKED, 0
         );
         return;
      }

      if (isMass(id))
      {
         setRangeSliderPosition
         (
            getControl(window, FIRST_CONTROL + MIN_MASS),
            (id == MIN_MASS)? LOWER_HANDLE: UPPER_HANDLE, position
         );
      }
      else SendMessage(getControl(window, FIRST_CONTROL + id), TBM_SETPOS, TRUE, position);

      displayValue(window, id);
   }

   /*
    *
    */
   int getPosition(HWND window, int id)
   {
      if (infos[id].format == NULL)
      {
         const HWND checkbox = getControl(window, FIRST_CONTROL + id);

         return (SendMessage(checkbox, BM_GETCHECK, 0, 0) == BST_CHECKED)? 1: 0;
      }

      if (isMass(id))
      {
         return getRangeSliderPosition
         (
            getControl(window, FIRST_CONTROL + MIN_MASS),
            (id == MIN_MASS)? LOWER_HANDLE: UPPER_HANDLE
         );
      }

      return SendMessage(getControl(window, FIRST_CONTROL + id), TBM_GETPOS, 0, 0);
   }

   /*
    * Display the value of the setting beside its slider.
    */
   void displayValue(HWND window, int id)
   {
      char text[32];

      if (isMass(id))
      {
         const double minMass = valueOfPosition(MIN_MASS, getPosition(window, MIN_MASS)),
                      maxMass = valueOfPosition(MAX_MASS, getPosition(window, MAX_MASS));

         if (minMass == maxMass) snprintf(text, sizeof(text), "%.1f kg", minMass);
         else snprintf(text, sizeof(text), "%.1f to %.1f kg", minMass, maxMass);

         SetWindowTextA(getControl(window, FIRST_VALUE + MIN_MASS), text);
         return;
      }

      const double value = valueOfPosition(id, getPosition(window, id));

      snprintf(text, sizeof(text), infos[id].format, value);
      SetWindowTextA(getControl(window, FIRST_VALUE + id), text);
   }

   /*
    * Prevent settings from being changed if they have no effect.  WRAP_GRAVITY has an effect only if
    * WRAP_EDGES is selected, and INITIAL_ROTATION and GAS_DRAG only if it is not.  GAS_DRAG also
    * needs a central body, and GAS_HALF_LIFE needs gas drag.  If RANDOMIZE is selected, only the
    * settings that chooseRandomSettings() does not change have an effect.
    */
   void enableControls(HWND window)
   {
      const bool randomize = (getPosition(window, RANDOMIZE ) == 1),
                 wrapEdges = (getPosition(window, WRAP_EDGES) == 1),
                 gasOrbits = (!wrapEdges && getPosition(window, CENTRAL_MASS) > 0),
                 gasDrags  = (gasOrbits && getPosition(window, GAS_DRAG) > 0);

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         bool enabled = !randomize;

         switch (id)
         {
          case SPEED_PERCENT   :
          case REFRESH_PERIOD  :
          case SHOW_MASSES     :
          case RANDOMIZE       : enabled = true;                    break;
          case WRAP_GRAVITY    : enabled = enabled &&  wrapEdges;   break;
          case INITIAL_ROTATION: enabled = enabled && !wrapEdges;   break;
          case GAS_DRAG        : enabled = enabled &&  gasOrbits;   break;
          case GAS_HALF_LIFE   : enabled = enabled &&  gasDrags;    break;
         }

         // Some settings have no control or value of their own, in which case nothing happens.
         EnableWindow(getControl(window, FIRST_CONTROL + id), enabled);
         EnableWindow(getControl(window, FIRST_VALUE   + id), enabled);
      }
   }

   /*
    * Called by Windows whenever something happens that concerns the settings window.
    */
   INT_PTR CALLBACK handleMessage(HWND window, UINT message, WPARAM wParam, LPARAM lParam)
   {
      switch (message)
      {
       case WM_INITDIALOG:
         createPages(window);

         for (int id = 0; id < N_SETTINGS; ++id)
         {
            if (id == MIN_MASS)
            {
               setRangeSliderLimits
               (
                  getControl(window, FIRST_CONTROL + id), minPosition(id), maxPosition(id)
               );
            }
            else if (infos[id].format != NULL && id != MAX_MASS)
            {
               const HWND slider = getControl(window, FIRST_CONTROL + id);
               SendMessage(slider, TBM_SETRANGEMIN, FALSE, minPosition(id));
               SendMessage(slider, TBM_SETRANGEMAX, FALSE, maxPosition(id));
            }

            setPosition(window, id, loadPosition(id));
         }
         enableControls(window);

         // Begin with the first setting selected.  (Returning TRUE would select something else.)
         SetFocus(getControl(window, FIRST_CONTROL));
         return FALSE;


       case WM_NOTIFY:
         if (((NMHDR *)lParam)->code != TCN_SELCHANGE) break;
         showSelectedPage(window);
         return TRUE;


       case WM_HSCROLL:
         displayValue(window, GetDlgCtrlID((HWND)lParam) - FIRST_CONTROL);
         enableControls(window);
         return TRUE;


       case WM_COMMAND:
         switch (LOWORD(wParam))
         {
          case DEFAULTS_BUTTON:
            for (int id = 0; id < N_SETTINGS; ++id) setPosition(window, id, defaultPosition(id));
            enableControls(window);
            return TRUE;

          case FIRST_CONTROL + WRAP_EDGES:
          case FIRST_CONTROL + RANDOMIZE:
            enableControls(window);
            return TRUE;

          case IDOK:
          {
            bool saved = true;

            for (int id = 0; id < N_SETTINGS; ++id)
            {
               if (!savePosition(id, getPosition(window, id))) saved = false;
            }

            if (!saved)
            {
               MessageBoxA
               (
                  window, "Could not save the settings.", "Big Bang Simulator",
                  MB_OK | MB_ICONERROR
               );
               return TRUE;
            }

            EndDialog(window, IDOK);
            return TRUE;
          }

          case IDCANCEL:
            EndDialog(window, IDCANCEL);
            return TRUE;
         }
         break;
      }

      return FALSE;
   }

   /*
    * Called by Windows whenever something happens that concerns one of the pages.  Anything done to
    * a control is dealt with by the settings window.
    */
   INT_PTR CALLBACK handlePageMessage(HWND page, UINT message, WPARAM wParam, LPARAM lParam)
   {
      switch (message)
      {
       case WM_HSCROLL:
       case WM_COMMAND:
         SendMessage(GetParent(page), message, wParam, lParam);
         return TRUE;
      }

      return FALSE;
   }
}

/*******************************************END*OF*FILE********************************************/

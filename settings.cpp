/**************************************************************************************************\
*
* "settings.cpp" - Settings that can be changed by the user, and the window used to change them.
*                  Settings are saved in the Windows registry.
*
*         Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings.h"
#include "settings_ids.h"
#include "universe.h"

#include <commctrl.h>

#include <algorithm>

#include <math.h>
#include <stdio.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   const char registryKey[] = "Software\\Big Bang Simulator";

   /*
    * Sliders only have whole number positions.  The value of a setting is its position * unit.
    */
   struct settingInfo
   {
      const char *name;        // Name in registry.
      int         minPosition,
                  maxPosition;
      double      unit;
      const char *format;      // Used to display the value.
   };

   const settingInfo infos[N_SETTINGS] =
   {
      {"Particles"     , 10, 200, 1.0 , "%.0f"  },
      {"ParticleRadius",  2,  20, 1.0 , "%.0f"  },
      {"Gravity"       ,  1,  40, 0.5 , "%.1f"  },
      {"ReboundCoeff"  , 40, 100, 0.01, "%.2f"  },
      {"SpeedPercent"  ,  5,  40, 5.0 , "%.0f%%"}
   };

   double defaultValue(int id);
   int    defaultPosition(int id);
   int    loadPosition(int id);
   bool   savePosition(int id, int position);

   void setSlider(HWND window, int id, int position);
   int  getSlider(HWND window, int id);
   void displayValue(HWND window, int id);

   INT_PTR CALLBACK handleMessage(HWND, UINT, WPARAM, LPARAM);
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
      return (position == defaultPosition(id))? defaultValue(id): position * infos[id].unit;
   }

   /*
    * Display the settings window, and wait for it to be closed.
    */
   int showSettingsWindow(HWND parent)
   {
      INITCOMMONCONTROLSEX controls = {sizeof(controls), ICC_BAR_CLASSES};
      InitCommonControlsEx(&controls);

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
       case N_PARTICLES    : return U.getNParticles();
       case PARTICLE_RADIUS: return U.getParticleRadius();
       case GRAVITY        : return U.getG() * U.getNParticles() / 100.0;
       case REBOUND_COEFF  : return U.getReboundCoeff();
       default             : return 100.0; // SPEED_PERCENT
      }
   }

   /*
    * Return the slider position nearest to the default value.
    */
   int defaultPosition(int id)
   {
      const int position = (int)floor(defaultValue(id) / infos[id].unit + 0.5);

      return std::max(infos[id].minPosition, std::min(position, infos[id].maxPosition));
   }

   /*
    *
    */
   int loadPosition(int id)
   {
      DWORD position = 0,
            size     = sizeof(position),
            type     = 0;
      HKEY  key;

      if (RegOpenKeyExA(HKEY_CURRENT_USER, registryKey, 0, KEY_READ, &key) != ERROR_SUCCESS)
      {
         return defaultPosition(id);
      }

      const LONG result =
         RegQueryValueExA(key, infos[id].name, NULL, &type, (BYTE *)&position, &size);

      RegCloseKey(key);

      // Ignore values that this program could not have saved.
      if
      (
         result != ERROR_SUCCESS || type != REG_DWORD   ||
         position < (DWORD)infos[id].minPosition        ||
         position > (DWORD)infos[id].maxPosition
      )
      {
         return defaultPosition(id);
      }

      return position;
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
         const DWORD data = position;

         result = RegSetValueExA
         (
            key, infos[id].name, 0, REG_DWORD, (const BYTE *)&data, sizeof(data)
         );
      }

      RegCloseKey(key);

      return result == ERROR_SUCCESS;
   }

   /*
    *
    */
   void setSlider(HWND window, int id, int position)
   {
      SendDlgItemMessage(window, FIRST_SLIDER + id, TBM_SETPOS, TRUE, position);
      displayValue(window, id);
   }

   /*
    *
    */
   int getSlider(HWND window, int id)
   {
      return SendDlgItemMessage(window, FIRST_SLIDER + id, TBM_GETPOS, 0, 0);
   }

   /*
    * Display the value of the setting beside its slider.
    */
   void displayValue(HWND window, int id)
   {
      char text[32];
      snprintf(text, sizeof(text), infos[id].format, getSlider(window, id) * infos[id].unit);
      SetDlgItemTextA(window, FIRST_VALUE + id, text);
   }

   /*
    * Called by Windows whenever something happens that concerns the settings window.
    */
   INT_PTR CALLBACK handleMessage(HWND window, UINT message, WPARAM wParam, LPARAM lParam)
   {
      switch (message)
      {
       case WM_INITDIALOG:
         for (int id = 0; id < N_SETTINGS; ++id)
         {
            const HWND slider = GetDlgItem(window, FIRST_SLIDER + id);
            SendMessage(slider, TBM_SETRANGEMIN, FALSE, infos[id].minPosition);
            SendMessage(slider, TBM_SETRANGEMAX, FALSE, infos[id].maxPosition);
            setSlider(window, id, loadPosition(id));
         }
         return TRUE;

       case WM_HSCROLL:
         displayValue(window, GetDlgCtrlID((HWND)lParam) - FIRST_SLIDER);
         return TRUE;

       case WM_COMMAND:
         switch (LOWORD(wParam))
         {
          case DEFAULTS_BUTTON:
            for (int id = 0; id < N_SETTINGS; ++id) setSlider(window, id, defaultPosition(id));
            return TRUE;

          case IDOK:
          {
            bool saved = true;

            for (int id = 0; id < N_SETTINGS; ++id)
            {
               if (!savePosition(id, getSlider(window, id))) saved = false;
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
}

/*******************************************END*OF*FILE********************************************/

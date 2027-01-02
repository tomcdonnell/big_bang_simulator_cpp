/**************************************************************************************************\
*
* "settings_window.cpp" - The window used to change the settings (Windows version).
*
*                Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings_window.h"

#include "range_slider.h"
#include "scenarios.h"
#include "settings.h"
#include "settings_ids.h"

#include <commctrl.h>
#include <uxtheme.h>

#include <string>

#include <stdio.h>
#include <stdlib.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   // The names of the tabs, in order.  The page for each is in "settings.rc".
   const char *const tabNames[] =
   {
      "Scenarios", "Particles", "Physics", "Stars", "Galaxy", "Display"
   };

   const int nTabs = sizeof(tabNames) / sizeof(tabNames[0]);

   // The two masses share one slider.
   inline bool isMass(int id) {return id == MIN_MASS || id == MAX_MASS;}

   void createPages(HWND window);
   void showSelectedPage(HWND window);
   HWND getControl(HWND window, int controlId);

   int  firstRadioButton(int id);
   void setPosition(HWND window, int id, int position);
   int  getPosition(HWND window, int id);
   void displayValue(HWND window, int id);
   void getPositions(HWND window, int positions[N_SETTINGS]);
   void showExplanations(HWND window);
   void changeScenario(HWND window, int scenario);
   void updateControls(HWND window);

   INT_PTR CALLBACK handleMessage(HWND, UINT, WPARAM, LPARAM);
   INT_PTR CALLBACK handlePageMessage(HWND, UINT, WPARAM, LPARAM);
}
// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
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
    * Return the id of the first of the setting's radio buttons, or 0 if it has none.  There is one
    * for each position.
    */
   int firstRadioButton(int id)
   {
      switch (id)
      {
       case GALAXY_TYPE: return FIRST_GALAXY_TYPE;
       case SCENARIO   : return FIRST_SCENARIO;
       default         : return 0;
      }
   }

   /*
    *
    */
   void setPosition(HWND window, int id, int position)
   {
      const int firstButton = firstRadioButton(id);

      if (firstButton != 0)
      {
         for (int i = 0; i <= maxPosition(id); ++i)
         {
            SendMessage
            (
               getControl(window, firstButton + i), BM_SETCHECK,
               (i == position)? BST_CHECKED: BST_UNCHECKED, 0
            );
         }
         return;
      }

      if (settingInfos[id].format == NULL)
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
      const int firstButton = firstRadioButton(id);

      if (firstButton != 0)
      {
         int i = 0;

         while
         (
            i < maxPosition(id) &&
            SendMessage(getControl(window, firstButton + i), BM_GETCHECK, 0, 0) != BST_CHECKED
         )
         {
            ++i;
         }

         return i;
      }

      if (settingInfos[id].format == NULL)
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

      snprintf(text, sizeof(text), settingInfos[id].format, value);
      SetWindowTextA(getControl(window, FIRST_VALUE + id), text);
   }

   /*
    *
    */
   void getPositions(HWND window, int positions[N_SETTINGS])
   {
      for (int id = 0; id < N_SETTINGS; ++id) positions[id] = getPosition(window, id);
   }

   /*
    *
    */
   void showExplanations(HWND window)
   {
      for (int i = 0; i <= nScenarios(); ++i)
      {
         SetWindowTextA
         (
            getControl(window, FIRST_SCENARIO_EXPLANATION + i), scenarioExplanation(i)
         );
      }
   }

   /*
    * Called when a scenario is selected.
    */
   void changeScenario(HWND window, int scenario)
   {
      int positions[N_SETTINGS];
      getPositions(window, positions);

      selectScenario(scenario, positions);

      for (int id = 0; id < N_SETTINGS; ++id) setPosition(window, id, positions[id]);

      updateControls(window);
   }

   /*
    * Show which scenario the settings are based on and whether they have been changed since, and
    * prevent settings from being changed if they have no effect.
    */
   void updateControls(HWND window)
   {
      int positions[N_SETTINGS];
      getPositions(window, positions);

      const int scenario = findScenario(positions);

      setPosition(window, SCENARIO, scenario);

      for (int i = 0; i <= nScenarios(); ++i)
      {
         const HWND button = getControl(window, FIRST_SCENARIO + i);

         // 'Custom' cannot be selected by the user, since it has no values of its own.
         const bool enabled =
            (positions[RANDOMIZE] == 0 && (i < nScenarios() || i == scenario));

         std::string name = scenarioName(i);

         if (i == scenario && i < nScenarios() && !matchesScenario(i, positions))
         {
            name += " (changed)";
         }

         SetWindowTextA(button, name.c_str());
         EnableWindow(button, enabled);
      }

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         const bool enabled = settingHasEffect(id, positions);

         // Some settings have no control or value of their own, in which case nothing happens.
         EnableWindow(getControl(window, FIRST_CONTROL + id), enabled);
         EnableWindow(getControl(window, FIRST_VALUE   + id), enabled);
      }

      for (int i = 0; i <= maxPosition(GALAXY_TYPE); ++i)
      {
         EnableWindow
         (
            getControl(window, FIRST_GALAXY_TYPE + i), settingHasEffect(GALAXY_TYPE, positions)
         );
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
         showExplanations(window);

         for (int id = 0; id < N_SETTINGS; ++id)
         {
            if (id == MIN_MASS)
            {
               setRangeSliderLimits
               (
                  getControl(window, FIRST_CONTROL + id), minPosition(id), maxPosition(id)
               );
            }
            else if (settingInfos[id].format != NULL && id != MAX_MASS)
            {
               const HWND slider = getControl(window, FIRST_CONTROL + id);
               SendMessage(slider, TBM_SETRANGEMIN, FALSE, minPosition(id));
               SendMessage(slider, TBM_SETRANGEMAX, FALSE, maxPosition(id));
            }

            setPosition(window, id, loadPosition(id));
         }
         updateControls(window);

         // Begin with the tabs selected.  (Returning TRUE would select something else.)
         SetFocus(GetDlgItem(window, TAB_CONTROL));
         return FALSE;


       case WM_NOTIFY:
         if (((NMHDR *)lParam)->code != TCN_SELCHANGE) break;
         showSelectedPage(window);
         return TRUE;


       case WM_HSCROLL:
         displayValue(window, GetDlgCtrlID((HWND)lParam) - FIRST_CONTROL);
         updateControls(window);
         return TRUE;


       case WM_COMMAND:
         if
         (
            LOWORD(wParam) >= FIRST_SCENARIO && LOWORD(wParam) < FIRST_SCENARIO + nScenarios() &&
            HIWORD(wParam) == BN_CLICKED
         )
         {
            changeScenario(window, LOWORD(wParam) - FIRST_SCENARIO);
            return TRUE;
         }

         if
         (
            LOWORD(wParam) >= FIRST_GALAXY_TYPE &&
            LOWORD(wParam) <= FIRST_GALAXY_TYPE + maxPosition(GALAXY_TYPE)
         )
         {
            updateControls(window);
            return TRUE;
         }

         switch (LOWORD(wParam))
         {
          case DEFAULTS_BUTTON:
            for (int id = 0; id < N_SETTINGS; ++id) setPosition(window, id, defaultPosition(id));
            updateControls(window);
            return TRUE;

          case FIRST_CONTROL + ACCRETION:
          case FIRST_CONTROL + STELLAR_EVOLUTION:
          case FIRST_CONTROL + WRAP_EDGES:
          case FIRST_CONTROL + WRAP_GRAVITY:
          case FIRST_CONTROL + GALAXY:
          case FIRST_CONTROL + RANDOMIZE:
            updateControls(window);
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

/**************************************************************************************************\
*
* "range_slider.cpp" - A slider with two handles, used to select a range of values.
*
*                      The mouse moves the nearest handle.  If the slider has the keyboard focus, the
*                      arrow, Home and End keys move the selected handle, and Tab selects the other
*                      handle before moving on to the next control.
*
*             Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "range_slider.h"

#include <uxtheme.h>
#include <vsstyle.h>

#include <algorithm>

#include <stdlib.h>

// File Scope Constants, Types and Function Declarations ///////////////////////////////////////////

namespace
{
   using namespace bigBang;

   struct rangeSlider
   {
      int    minPosition,
             maxPosition,
             positions[2]; // Indexed by rangeSliderHandle.
      int    selected;     // Handle that the keyboard moves.
      bool   dragging,
             undecided;    // True if the handles were together when dragging began, so that which of
                           // them to move depends on the direction in which the mouse first moves.
      int    dragOffset;   // (pixels) From the centre of the handle to the mouse.
      HTHEME theme;        // NULL if Windows is drawing controls in the style of Windows 95.
   };

   SIZE handleSize(HWND window, const rangeSlider &);
   int  xOfPosition(HWND window, const rangeSlider &, int position);
   int  positionOfX(HWND window, const rangeSlider &, int x);

   void moveHandle(HWND window, rangeSlider &, int handle, int position, bool notify);
   void beginDrag(HWND window, rangeSlider &, int x);
   void drag(HWND window, rangeSlider &, int x);
   bool pressKey(HWND window, rangeSlider &, WPARAM key);

   void draw(HWND window, const rangeSlider &, HDC);
   void paint(HWND window, const rangeSlider &, HDC);

   LRESULT CALLBACK handleMessage(HWND, UINT, WPARAM, LPARAM);

   inline rangeSlider *getSlider(HWND window)
   {
      return (rangeSlider *)GetWindowLongPtr(window, GWLP_USERDATA);
   }
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    *
    */
   void registerRangeSlider(void)
   {
      WNDCLASSA info     = {0};
      info.lpfnWndProc   = handleMessage;
      info.hInstance     = GetModuleHandle(NULL);
      info.hCursor       = LoadCursor(NULL, IDC_ARROW);
      info.lpszClassName = RANGE_SLIDER_CLASS;

      RegisterClassA(&info); // Fails harmlessly if already registered.
   }

   /*
    *
    */
   void setRangeSliderLimits(HWND window, int minPosition, int maxPosition)
   {
      rangeSlider &s = *getSlider(window);

      s.minPosition             = minPosition;
      s.maxPosition             = maxPosition;
      s.positions[LOWER_HANDLE] = minPosition;
      s.positions[UPPER_HANDLE] = maxPosition;

      InvalidateRect(window, NULL, FALSE);
   }

   /*
    * If this would move the handle past the other, the other is moved to the same position.
    */
   void setRangeSliderPosition(HWND window, rangeSliderHandle handle, int position)
   {
      rangeSlider &s     = *getSlider(window);
      int         &other = s.positions[1 - handle];

      position = std::max(s.minPosition, std::min(position, s.maxPosition));
      other    = (handle == LOWER_HANDLE)? std::max(other, position): std::min(other, position);

      moveHandle(window, s, handle, position, false);
      InvalidateRect(window, NULL, FALSE);
   }

   /*
    *
    */
   int getRangeSliderPosition(HWND window, rangeSliderHandle handle)
   {
      return getSlider(window)->positions[handle];
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Return the size (pixels) at which Windows draws the handle of an ordinary slider.
    */
   SIZE handleSize(HWND window, const rangeSlider &s)
   {
      RECT area;
      GetClientRect(window, &area);

      SIZE size = {11, 21};

      if (s.theme != NULL)
      {
         GetThemePartSize(s.theme, NULL, TKP_THUMBBOTTOM, TUBS_NORMAL, NULL, TS_TRUE, &size);
      }

      size.cy = std::min(size.cy, area.bottom - 1);

      return size;
   }

   /*
    * Return the x coordinate (pixels) of the centre of a handle.
    */
   int xOfPosition(HWND window, const rangeSlider &s, int position)
   {
      RECT area;
      GetClientRect(window, &area);

      // This is in line with ordinary sliders.
      const int margin = handleSize(window, s).cx * 6 / 5,
                length = area.right - 2 * margin;

      return margin + MulDiv(length, position - s.minPosition, s.maxPosition - s.minPosition);
   }

   /*
    * Return the position nearest to the x coordinate.
    */
   int positionOfX(HWND window, const rangeSlider &s, int x)
   {
      const int left     = xOfPosition(window, s, s.minPosition),
                right    = xOfPosition(window, s, s.maxPosition),
                clampedX = std::max(left, std::min(x, right));

      return s.minPosition + MulDiv(clampedX - left, s.maxPosition - s.minPosition, right - left);
   }

   /*
    * Move the handle as far as possible towards the position without passing the other handle.
    */
   void moveHandle(HWND window, rangeSlider &s, int handle, int position, bool notify)
   {
      const int least    = (handle == LOWER_HANDLE)? s.minPosition: s.positions[LOWER_HANDLE],
                greatest = (handle == UPPER_HANDLE)? s.maxPosition: s.positions[UPPER_HANDLE];

      position = std::max(least, std::min(position, greatest));

      if (position == s.positions[handle]) return;

      s.positions[handle] = position;
      InvalidateRect(window, NULL, FALSE);

      if (notify)
      {
         SendMessage(GetParent(window), WM_HSCROLL, MAKEWPARAM(SB_THUMBTRACK, 0), (LPARAM)window);
      }
   }

   /*
    * Select the handle nearest to the mouse.  If the mouse is not on it, move it there.
    */
   void beginDrag(HWND window, rangeSlider &s, int x)
   {
      const int lowerX = xOfPosition(window, s, s.positions[LOWER_HANDLE]),
                upperX = xOfPosition(window, s, s.positions[UPPER_HANDLE]);

      s.selected = (abs(x - lowerX) < abs(x - upperX))? LOWER_HANDLE: UPPER_HANDLE;

      if (lowerX == upperX && x < lowerX) s.selected = LOWER_HANDLE;

      const int  offset   = x - ((s.selected == LOWER_HANDLE)? lowerX: upperX);
      const bool onHandle = (abs(offset) <= handleSize(window, s).cx / 2);

      s.dragging   = true;
      s.undecided  = (onHandle && lowerX == upperX);
      s.dragOffset = (onHandle)? offset: 0;

      SetFocus(window);
      SetCapture(window);
      InvalidateRect(window, NULL, FALSE);
      drag(window, s, x);
   }

   /*
    *
    */
   void drag(HWND window, rangeSlider &s, int x)
   {
      const int position = positionOfX(window, s, x - s.dragOffset);

      if (s.undecided)
      {
         if (position == s.positions[s.selected]) return;

         s.selected  = (position < s.positions[s.selected])? LOWER_HANDLE: UPPER_HANDLE;
         s.undecided = false;
      }

      moveHandle(window, s, s.selected, position, true);
   }

   /*
    * Return false if the key has no effect on sliders.
    */
   bool pressKey(HWND window, rangeSlider &s, WPARAM key)
   {
      const int position = s.positions[s.selected],
                page     = std::max(1, (s.maxPosition - s.minPosition) / 5);

      switch (key)
      {
       case VK_LEFT : case VK_UP  : moveHandle(window, s, s.selected, position - 1   , true); break;
       case VK_RIGHT: case VK_DOWN: moveHandle(window, s, s.selected, position + 1   , true); break;
       case VK_PRIOR              : moveHandle(window, s, s.selected, position - page, true); break;
       case VK_NEXT               : moveHandle(window, s, s.selected, position + page, true); break;
       case VK_HOME               : moveHandle(window, s, s.selected, s.minPosition  , true); break;
       case VK_END                : moveHandle(window, s, s.selected, s.maxPosition  , true); break;
       case VK_TAB                : s.selected = 1 - s.selected; break; // See WM_GETDLGCODE.
       default                    : return false;
      }

      InvalidateRect(window, NULL, FALSE);
      return true;
   }

   /*
    * Draw the slider in the same style as those supplied by Windows.
    */
   void draw(HWND window, const rangeSlider &s, HDC context)
   {
      RECT area;
      GetClientRect(window, &area);

      // Ask the parent for its background, as other controls do.  (The pages of tabs are white.)
      const HBRUSH background =
         (HBRUSH)SendMessage(GetParent(window), WM_CTLCOLORSTATIC, (WPARAM)context, (LPARAM)window);

      FillRect(context, &area, (background != NULL)? background: GetSysColorBrush(COLOR_BTNFACE));

      const SIZE size    = handleSize(window, s);
      const int  lowerX  = xOfPosition(window, s, s.positions[LOWER_HANDLE]),
                 upperX  = xOfPosition(window, s, s.positions[UPPER_HANDLE]),
                 margin  = xOfPosition(window, s, s.minPosition) - size.cx / 2,
                 trackY  = size.cy / 2 + 1;
      const bool enabled = IsWindowEnabled(window);

      // Draw the track, and highlight the part of it between the handles.
      RECT track    = {margin, trackY - 2, area.right - margin, trackY + 2},
           selected = {lowerX, trackY - 1, upperX, trackY + 1};

      if (s.theme != NULL)
      {
         DrawThemeBackground(s.theme, context, TKP_TRACK, TRS_NORMAL, &track, NULL);
      }
      else
      {
         DrawEdge(context, &track, EDGE_SUNKEN, BF_RECT);
      }

      if (enabled) FillRect(context, &selected, GetSysColorBrush(COLOR_HIGHLIGHT));

      // Draw the selected handle last, so that it is in front if they overlap.
      for (int k = 0; k < 2; ++k)
      {
         const int  handle = (k == 0)? 1 - s.selected: s.selected,
                    x      = (handle == LOWER_HANDLE)? lowerX: upperX;
         const bool active = (handle == s.selected && (s.dragging || GetFocus() == window));
         RECT       r      = {x - size.cx / 2, 1, x - size.cx / 2 + size.cx, size.cy + 1};

         if (s.theme != NULL)
         {
            const int state =
               (!enabled)?   TUBS_DISABLED:
               (!active)?    TUBS_NORMAL  :
               (s.dragging)? TUBS_PRESSED : TUBS_FOCUSED;

            DrawThemeBackground(s.theme, context, TKP_THUMBBOTTOM, state, &r, NULL);
         }
         else
         {
            const UINT state = DFCS_BUTTONPUSH | ((enabled)? 0: DFCS_INACTIVE);

            DrawFrameControl(context, &r, DFC_BUTTON, state);
         }
      }

      // As for other controls, show the focus only if the keyboard is being used.
      if (GetFocus() == window && !(SendMessage(window, WM_QUERYUISTATE, 0, 0) & UISF_HIDEFOCUS))
      {
         DrawFocusRect(context, &area);
      }
   }

   /*
    * Draw the slider in memory and then copy it to the screen, so that it does not flicker.
    */
   void paint(HWND window, const rangeSlider &s, HDC screen)
   {
      RECT area;
      GetClientRect(window, &area);

      const HDC     memory    = CreateCompatibleDC(screen);
      const HBITMAP bitmap    = CreateCompatibleBitmap(screen, area.right, area.bottom);
      const HGDIOBJ oldBitmap = SelectObject(memory, bitmap);

      draw(window, s, memory);
      BitBlt(screen, 0, 0, area.right, area.bottom, memory, 0, 0, SRCCOPY);

      SelectObject(memory, oldBitmap);
      DeleteObject(bitmap);
      DeleteDC(memory);
   }

   /*
    * Called by Windows whenever something happens that concerns the slider.
    */
   LRESULT CALLBACK handleMessage(HWND window, UINT message, WPARAM wParam, LPARAM lParam)
   {
      rangeSlider *s = getSlider(window);

      if (message == WM_NCCREATE)
      {
         s = new rangeSlider();

         s->maxPosition             = 100;
         s->positions[UPPER_HANDLE] = 100;
         s->theme                   = OpenThemeData(window, L"TRACKBAR");

         SetWindowLongPtr(window, GWLP_USERDATA, (LONG_PTR)s);
      }

      if (s == NULL) return DefWindowProc(window, message, wParam, lParam);

      const int x = (short)LOWORD(lParam); // (used only for mouse messages)

      switch (message)
      {
       case WM_NCDESTROY:
         if (s->theme != NULL) CloseThemeData(s->theme);
         SetWindowLongPtr(window, GWLP_USERDATA, 0);
         delete s;
         break;

       case WM_THEMECHANGED:
         if (s->theme != NULL) CloseThemeData(s->theme);
         s->theme = OpenThemeData(window, L"TRACKBAR");
         InvalidateRect(window, NULL, FALSE);
         return 0;

       case WM_PAINT:
       {
         PAINTSTRUCT info;
         paint(window, *s, BeginPaint(window, &info));
         EndPaint(window, &info);
         return 0;
       }

       case WM_PRINTCLIENT:
         paint(window, *s, (HDC)wParam);
         return 0;

       case WM_ERASEBKGND:
         return 1; // The background is drawn by draw().

       case WM_LBUTTONDOWN:
         beginDrag(window, *s, x);
         return 0;

       case WM_MOUSEMOVE:
         if (s->dragging) drag(window, *s, x);
         return 0;

       case WM_LBUTTONUP:
         if (s->dragging) ReleaseCapture();
         return 0;

       case WM_CAPTURECHANGED:
         s->dragging = false;
         InvalidateRect(window, NULL, FALSE);
         return 0;

       case WM_GETDLGCODE:
       {
         // Accept Tab only if there is another handle for it to select.
         const MSG *key = (const MSG *)lParam;

         if (key != NULL && key->message == WM_KEYDOWN && key->wParam == VK_TAB)
         {
            const int last = (GetKeyState(VK_SHIFT) < 0)? LOWER_HANDLE: UPPER_HANDLE;

            if (s->selected != last) return DLGC_WANTTAB | DLGC_WANTARROWS;
         }

         return DLGC_WANTARROWS;
       }

       case WM_KEYDOWN:
         if (pressKey(window, *s, wParam)) return 0;
         break;

       case WM_SETFOCUS:
         // If Tab was used, begin with the first handle, or the last if moving backwards.
         if (GetKeyState(VK_TAB) < 0)
         {
            s->selected = (GetKeyState(VK_SHIFT) < 0)? UPPER_HANDLE: LOWER_HANDLE;
         }
         InvalidateRect(window, NULL, FALSE);
         return 0;

       case WM_KILLFOCUS:
       case WM_ENABLE:
       case WM_UPDATEUISTATE:
         InvalidateRect(window, NULL, FALSE);
         break;
      }

      return DefWindowProc(window, message, wParam, lParam);
   }
}

/*******************************************END*OF*FILE********************************************/

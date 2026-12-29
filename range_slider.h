/**************************************************************************************************\
*
* "range_slider.h" - A slider with two handles, used to select a range of values.
*                    (Windows supplies only a slider with one handle.)
*
*           Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef RANGE_SLIDER_H
#define RANGE_SLIDER_H

// Name of the window class, for use in "settings.rc".
#define RANGE_SLIDER_CLASS "BigBangRangeSlider"

#ifndef RC_INVOKED

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include <windows.h>

// Function Declarations ///////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   // The handles.  The position of LOWER_HANDLE is never greater than that of UPPER_HANDLE.
   enum rangeSliderHandle {LOWER_HANDLE, UPPER_HANDLE};

   void registerRangeSlider(void); // Must be called before a window containing one is created.

   // When the user moves a handle, the slider sends WM_HSCROLL to its parent, as other sliders do.
   void setRangeSliderLimits(HWND slider, int minPosition, int maxPosition);
   void setRangeSliderPosition(HWND slider, rangeSliderHandle, int position);
   int  getRangeSliderPosition(HWND slider, rangeSliderHandle);
}

#endif
#endif

/*******************************************END*OF*FILE********************************************/

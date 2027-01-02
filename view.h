/**************************************************************************************************\
*
* "view.h" - A universe and the settings used to create it, displayed in a window.
*            Everything here is the same in the Windows and Linux versions of the program.
*
*   Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef VIEW_H
#define VIEW_H

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings.h"
#include "universe.h"

// Type Definitions ////////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   const double msPerFrame = 1000.0 / 60.0;

   /*
    * The OpenGL context of the window must be current when reshape() or draw() is called.
    */
   class view
   {
    public:
      view(void);
      ~view(void) {delete U;}

      void start(void) {U->init();}   // reshape() must be called first.
      void advance(void);             // By one frame.
      void reshape(int w, int h);     // (pixels)
      void draw(void) const;

    private:
      view(const view &);            // Not implemented, since each view has its own window.
      view &operator=(const view &); //

      void createUniverse(void);
      void restartUniverse(void);
      void setupMatrices(void) const;

      double    metresPerPixel,
                settings[N_SETTINGS]; // Indexed by settingId.
      universe *U;
   };
}

#endif

/*******************************************END*OF*FILE********************************************/

/**************************************************************************************************\
*
* "main.cpp" - Main file of the 'Big Bang' program.
*              Contains the main() function plus initialisation and event handling functions.
*
*     Author - Tom McDonnell 2004
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "lib_tom_cpp/vector.h"
#include "universe.h"

#ifdef _WIN32
#include <windows.h>
#endif

#include <GL/glut.h>

#include <iostream>

#include <stdlib.h>
#include <time.h>

// Global Variable Definitions /////////////////////////////////////////////////////////////////////

namespace bigBang
{
   rec2vector
   mainWinDim(960, 540),                              // (pixels)
   worldDim(1920, 1080),                              // (m) Has same shape as main window.
   halfWorldDim(worldDim.x / 2.0, worldDim.y / 2.0);

   universe U;
}

// File Scope Function Declarations ////////////////////////////////////////////////////////////////

namespace
{
   const int    msPerFrame = 16;              // Approx. 60 frames per second.
   const double worldArea  = 1920.0 * 1080.0; // (m^2)

   void display(void);
   void reshape(int, int);
   void timer(int);
   void setupView(void);
   void disableVsync(void);
}

// Main Function Definition ////////////////////////////////////////////////////////////////////////

/*
 *
 */
int main(int argc, char *argv[])
{
   using namespace bigBang;

   // Initialise glut.
   glutInit(&argc, argv);
   glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_MULTISAMPLE);
   
   // Create main window.
   glutInitWindowSize(mainWinDim.x, mainWinDim.y);
   glutInitWindowPosition(0, 0);
   glutCreateWindow("Big Bang Simulator");

   // Register functions for main window.
   glutDisplayFunc(display);
   glutReshapeFunc(reshape);
   glutTimerFunc(msPerFrame, timer, 0);

   disableVsync();

   // Make each run different.
   srand((unsigned)time(NULL));

   U.init();

   glutMainLoop();

   return 0;
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   /*
    *
    */
   void display(void)
   {
      glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

      setupView();

      U.draw();

      glutSwapBuffers();
   }

   /*
    * Give the world the same shape as the window, so that particles are always drawn round.
    * The area of the world is constant, so the particles fit no matter how small the window is.
    */
   void reshape(int w, int h)
   {
      using namespace bigBang;

      if (w <= 0 || h <= 0) return; // Window has been minimised.

      mainWinDim.x = w;
      mainWinDim.y = h;
      worldDim.x   = sqrt(worldArea * w / h);
      worldDim.y   = worldArea / worldDim.x;
      halfWorldDim = worldDim / 2.0;
      glViewport(0, 0, w, h);
      glutPostRedisplay();
   }

   /*
    * Advance the simulation one step per frame, at a rate independent of the computer's speed.
    */
   void timer(int)
   {
      glutTimerFunc(msPerFrame, timer, 0);

      U.simulate(1.0);
     
      glutPostRedisplay();
   }

   /*
    * The frame rate is already limited by timer().  Under Windows, some graphics drivers (eg. NVIDIA)
    * also use an entire CPU core while waiting for vertical sync, so turn vertical sync off.
    */
   void disableVsync(void)
   {
#ifdef _WIN32
      typedef BOOL (WINAPI *SwapIntervalFunc)(int);

      SwapIntervalFunc swapInterval = (SwapIntervalFunc)wglGetProcAddress("wglSwapIntervalEXT");

      if (swapInterval) swapInterval(0);
#endif
   }

   /*
    * Set up modelview matrix for viewing x-y plane from -tve z direction.
    */
   void setupView(void)
   {
      using namespace bigBang;

      glMatrixMode(GL_PROJECTION);
      glLoadIdentity();
      glOrtho
      (
         -halfWorldDim.x,  halfWorldDim.x, // Left  , right.
         -halfWorldDim.y,  halfWorldDim.y, // Bottom, top  .
         0.0            ,  200.0           // Near  , far  .
      );

      glMatrixMode(GL_MODELVIEW);
      glLoadIdentity();
      gluLookAt
      (
         halfWorldDim.x, halfWorldDim.y, 100.0, // Look from.
         halfWorldDim.x, halfWorldDim.y,   0.0, // Look at  .
         0.0           ,            1.0,   0.0  // Up vector.
      );
   }
}

/*******************************************END*OF*FILE********************************************/

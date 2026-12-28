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

// Global Variable Definitions /////////////////////////////////////////////////////////////////////

namespace bigBang
{
   rec2vector
   mainWinDim(600, 600),
   halfMainWinDim(mainWinDim.x / 2, mainWinDim.y / 2);

   universe U;
}

// File Scope Function Declarations ////////////////////////////////////////////////////////////////

namespace
{
   const int msPerFrame = 16; // Approx. 60 frames per second.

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
   glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB);
   
   // Create main window.
   glutInitWindowSize(mainWinDim.x, mainWinDim.y);
   glutInitWindowPosition(0, 0);
   glutCreateWindow("Big Bang Simulator");

   // Register functions for main window.
   glutDisplayFunc(display);
   glutReshapeFunc(reshape);
   glutTimerFunc(msPerFrame, timer, 0);

   disableVsync();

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
    *
    */
   void reshape(int w, int h)
   {
      using namespace bigBang;

      mainWinDim.x   = w;
      mainWinDim.y   = h;
      halfMainWinDim = mainWinDim / 2; // keep as integer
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
         -halfMainWinDim.x,  halfMainWinDim.x, // Left  , right.
         -halfMainWinDim.y,  halfMainWinDim.y, // Bottom, top  .
         0.0              ,  200.0             // Near  , far  .
      );

      glMatrixMode(GL_MODELVIEW);
      glLoadIdentity();
      gluLookAt
      (
         halfMainWinDim.x, halfMainWinDim.y, 100.0, // Look from.
         halfMainWinDim.x, halfMainWinDim.y,   0.0, // Look at  .
         0.0             ,              1.0,   0.0  // Up vector.
      );
   }
}

/*******************************************END*OF*FILE********************************************/

/**************************************************************************************************\
*
* "main_linux.cpp" - Main file of the 'Big Bang' program (Linux version).
*
*                    Command line options:
*                       --screensaver    Run as a screensaver, filling every monitor.
*                       --settings       Display the settings window.
*                       --wait <minutes> Wait in the background, and run the screensaver whenever
*                                        the computer has not been used for that time.
*                    With no options, the program runs in an ordinary window.
*
*                    The program uses X11, which desktops that use Wayland also support.
*
*           Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "desktop_linux.h"
#include "font_linux.h"
#include "settings_window_linux.h"
#include "view.h"

#include <X11/Xlib.h>
#include <X11/Xutil.h>
#include <X11/extensions/Xrandr.h>

#include <GL/gl.h>
#include <GL/glx.h>

#include <algorithm>
#include <vector>

#include <poll.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

// File Scope Type Definitions /////////////////////////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   /*
    * A window, and the view that is displayed in it.
    */
   struct viewWindow
   {
      viewWindow(void): window(None), glContext(NULL) {}

      Window     window;
      GLXContext glContext;
      view       content;
   };
}

// File Scope Variable Definitions and Function Declarations ///////////////////////////////////////

namespace
{
   const char title[] = "Big Bang Simulator";

   const int maxMouseMovement = 10; // (pixels) Movement needed to end the screensaver.

   const double msPerDesktopCheck  = 250.0, // See shouldEndUnseen().
                msBeforeFirstCheck = 1500.0;

   Display                  *display = NULL;
   XVisualInfo              *visual  = NULL;
   std::vector<viewWindow *> views;

   bool isScreensaver = false; // If true, fill every monitor, and end when there is any input.
   Atom deleteMessage;         // Sent when the user closes a window.

   int showHelp(void);
   int reportError(void);

   int runInWindow(void);
   int runScreensaver(void);

   bool         openDisplay(void);
   XVisualInfo *chooseVisual(void);
   bool         createView(int x, int y, int w, int h);
   void         destroyView(viewWindow *);
   void         fillMonitor(Window);
   void         hideCursor(Window);
   void         disableVsync(Window);

   double getMs(void);
   void   mainLoop(void);
   void   draw(viewWindow &);

   bool shouldEndScreensaver(const XEvent &);
   bool shouldEndUnseen(double nowMs);
   bool handleEvent(const XEvent &);
}

// Main Function Definition ////////////////////////////////////////////////////////////////////////

/*
 *
 */
int main(int argc, char *argv[])
{
   // Make each run different.
   srand((unsigned)time(NULL));

   const char *option = (argc > 1)? argv[1]: "";

   if (strcmp(option, "--screensaver") == 0) return runScreensaver();
   if (strcmp(option, "--settings"   ) == 0) return showSettingsWindow();

   if (strcmp(option, "--wait") == 0)
   {
      return runInBackground((argc > 2)? std::min(atoi(argv[2]), maxDelay): defaultDelay);
   }

   return (argc > 1)? showHelp(): runInWindow();
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    *
    */
   int showHelp(void)
   {
      printf
      (
         "Usage: big-bang-simulator [option]\n"
         "\n"
         "With no option, runs in a window.\n"
         "\n"
         "  --screensaver     Fill every monitor, until a key is pressed or the mouse is used.\n"
         "  --settings        Change the settings.\n"
         "  --wait <minutes>  Wait in the background, and run the screensaver whenever the\n"
         "                    computer has not been used for that time.\n"
      );

      return EXIT_SUCCESS;
   }

   /*
    *
    */
   int reportError(void)
   {
      fprintf(stderr, "%s: could not create an OpenGL window.\n", title);
      return EXIT_FAILURE;
   }

   /*
    *
    */
   int runInWindow(void)
   {
      if (!openDisplay() || !createView(0, 0, 960, 540)) return reportError();

      mainLoop();

      return EXIT_SUCCESS;
   }

   /*
    * Fill each monitor with a different universe, until there is any keyboard or mouse input.
    */
   int runScreensaver(void)
   {
      isScreensaver = true;

      if (!openDisplay()) return reportError();

      const Window root = DefaultRootWindow(display);

      int                   nMonitors = 0;
      XRRMonitorInfo *const monitors  = XRRGetMonitors(display, root, True, &nMonitors);

      for (int i = 0; i < nMonitors; ++i)
      {
         createView(monitors[i].x, monitors[i].y, monitors[i].width, monitors[i].height);
      }

      if (monitors != NULL) XRRFreeMonitors(monitors);

      if (views.empty()) return reportError();

      mainLoop();

      return EXIT_SUCCESS;
   }

   /*
    * Return false if unsuccessful.
    */
   bool openDisplay(void)
   {
      display = XOpenDisplay(NULL);

      if (display == NULL) return false;

      visual        = chooseVisual();
      deleteMessage = XInternAtom(display, "WM_DELETE_WINDOW", False);

      return visual != NULL;
   }

   /*
    * Return a type of window having smooth edges (multisampling) if possible, or NULL if there is
    * none that can be used.
    */
   XVisualInfo *chooseVisual(void)
   {
      int attributes[] =
      {
         GLX_RGBA, GLX_DOUBLEBUFFER, GLX_RED_SIZE, 8, GLX_GREEN_SIZE, 8, GLX_BLUE_SIZE, 8,
         GLX_SAMPLE_BUFFERS, 1, GLX_SAMPLES, 4, None
      };

      const int     screen = DefaultScreen(display);
      XVisualInfo *v       = glXChooseVisual(display, screen, attributes);

      if (v != NULL) return v;

      attributes[8] = None; // Omit the last two.

      return glXChooseVisual(display, screen, attributes);
   }

   /*
    * Create a window displaying a new universe, and add it to the list of views.
    * Return false if unsuccessful.
    */
   bool createView(int x, int y, int w, int h)
   {
      const Window root = DefaultRootWindow(display);

      XSetWindowAttributes attributes = {};
      attributes.background_pixel = BlackPixel(display, DefaultScreen(display));
      attributes.colormap         = XCreateColormap(display, root, visual->visual, AllocNone);
      attributes.event_mask       =
         ExposureMask | StructureNotifyMask | KeyPressMask | ButtonPressMask | PointerMotionMask;

      viewWindow *v = new viewWindow;

      v->window = XCreateWindow
      (
         display, root, x, y, w, h, 0, visual->depth, InputOutput, visual->visual,
         CWBackPixel | CWBorderPixel | CWColormap | CWEventMask, &attributes
      );

      v->glContext = glXCreateContext(display, visual, NULL, True);

      if (v->glContext == NULL || !glXMakeCurrent(display, v->window, v->glContext))
      {
         destroyView(v);
         return false;
      }

      disableVsync(v->window);
      createCharacters();

      XStoreName(display, v->window, title);
      XSetWMProtocols(display, v->window, &deleteMessage, 1);

      // This is how the desktop finds the program's name and icon.
      XClassHint className = {(char *)"big-bang-simulator", (char *)"big-bang-simulator"};
      XSetClassHint(display, v->window, &className);

      if (isScreensaver)
      {
         // Ask that the window be created on the right monitor.
         XSizeHints hints = {};
         hints.flags = USPosition | USSize;
         XSetWMNormalHints(display, v->window, &hints);

         fillMonitor(v->window);
         hideCursor(v->window);
      }

      v->content.reshape(w, h);
      v->content.start();
      views.push_back(v);

      XMapRaised(display, v->window);

      if (isScreensaver)
      {
         // Ask to be activated, in the way that a taskbar would.  Otherwise the desktop might only
         // notify the user that the window exists, since the user did not start it.
         XEvent message = {};
         message.xclient.type         = ClientMessage;
         message.xclient.window       = v->window;
         message.xclient.message_type = XInternAtom(display, "_NET_ACTIVE_WINDOW", False);
         message.xclient.format       = 32;
         message.xclient.data.l[0]    = 2;
         message.xclient.data.l[1]    = CurrentTime;

         XSendEvent
         (
            display, root, False, SubstructureRedirectMask | SubstructureNotifyMask, &message
         );
      }

      return true;
   }

   /*
    *
    */
   void destroyView(viewWindow *v)
   {
      if (v->glContext != NULL)
      {
         glXMakeCurrent(display, None, NULL);
         glXDestroyContext(display, v->glContext);
      }

      XDestroyWindow(display, v->window);

      delete v;
   }

   /*
    * Ask for the window to fill the monitor that it is on, in front of everything else.
    * This must be done before the window is displayed.
    */
   void fillMonitor(Window window)
   {
      Atom states[] =
      {
         XInternAtom(display, "_NET_WM_STATE_FULLSCREEN", False),
         XInternAtom(display, "_NET_WM_STATE_ABOVE"     , False)
      };

      XChangeProperty
      (
         display, window, XInternAtom(display, "_NET_WM_STATE", False), XInternAtom(display, "ATOM",
         False), 32, PropModeReplace, (unsigned char *)states, 2
      );
   }

   /*
    *
    */
   void hideCursor(Window window)
   {
      const char   empty[1] = {0};
      XColor       black    = {};
      const Pixmap pixmap   = XCreateBitmapFromData(display, window, empty, 1, 1);
      const Cursor cursor   = XCreatePixmapCursor(display, pixmap, pixmap, &black, &black, 0, 0);

      XDefineCursor(display, window, cursor);
      XFreeCursor(display, cursor);
      XFreePixmap(display, pixmap);
   }

   /*
    * The frame rate is already limited by mainLoop().  With more than one monitor, waiting for each
    * in turn would be slow.
    */
   void disableVsync(Window window)
   {
      typedef void (*SwapIntervalExt)(Display *, GLXDrawable, int);
      typedef int  (*SwapIntervalMesa)(unsigned int);

      const char *const extensions = glXQueryExtensionsString(display, DefaultScreen(display));

      if (strstr(extensions, "GLX_EXT_swap_control") != NULL)
      {
         ((SwapIntervalExt)glXGetProcAddress((const GLubyte *)"glXSwapIntervalEXT"))
         (
            display, window, 0
         );
      }
      else if (strstr(extensions, "GLX_MESA_swap_control") != NULL)
      {
         ((SwapIntervalMesa)glXGetProcAddress((const GLubyte *)"glXSwapIntervalMESA"))(0);
      }
   }

   /*
    *
    */
   double getMs(void)
   {
      timespec t;
      clock_gettime(CLOCK_MONOTONIC, &t);

      return 1000.0 * t.tv_sec + t.tv_nsec / 1000000.0;
   }

   /*
    * Handle events until told to quit, meanwhile advancing each universe once per frame, at a rate
    * independent of the computer's speed.
    */
   void mainLoop(void)
   {
      double nextFrameMs = 0.0;
      bool   shouldEnd   = false;

      while (true)
      {
         while (!shouldEnd && XPending(display) > 0)
         {
            XEvent event;
            XNextEvent(display, &event);
            shouldEnd = handleEvent(event);
         }

         const double nowMs = getMs();

         if (shouldEnd || (isScreensaver && shouldEndUnseen(nowMs))) break;

         if (nowMs < nextFrameMs)
         {
            // Wait until either the next frame is due, or an event happens.
            pollfd connection = {ConnectionNumber(display), POLLIN, 0};
            poll(&connection, 1, (int)(nextFrameMs - nowMs) + 1);
            continue;
         }

         // If running late, do not try to catch up.
         nextFrameMs = std::max(nextFrameMs + msPerFrame, nowMs);

         for (unsigned int i = 0; i < views.size(); ++i)
         {
            views[i]->content.advance();
            draw(*views[i]);
         }
      }

      for (unsigned int i = 0; i < views.size(); ++i) destroyView(views[i]);

      views.clear();
      XCloseDisplay(display);
   }

   /*
    *
    */
   void draw(viewWindow &v)
   {
      glXMakeCurrent(display, v.window, v.glContext);

      v.content.draw();

      glXSwapBuffers(display, v.window);
   }

   /*
    * Return true if the event is keyboard or mouse input.
    */
   bool shouldEndScreensaver(const XEvent &event)
   {
      switch (event.type)
      {
       case KeyPress:
       case ButtonPress: // Includes the mouse wheel.
         return true;

       case MotionNotify:
       {
         // This also happens when a window appears, even if the mouse has not been moved.
         static const int initialX = event.xmotion.x_root,
                          initialY = event.xmotion.y_root;

         return
         (
            abs(event.xmotion.x_root - initialX) > maxMouseMovement ||
            abs(event.xmotion.y_root - initialY) > maxMouseMovement
         );
       }
      }

      return false;
   }

   /*
    * Return true if the desktop says that there has been input (even if it went to another
    * program), or that the screen is now locked, in which case nobody can see the screensaver.
    * To save time, ask the desktop only a few times per second.
    */
   bool shouldEndUnseen(double nowMs)
   {
      // Ignore the first moments, since releasing the key that started the program is also input.
      static double nextCheckMs = nowMs + msBeforeFirstCheck,
                    idleSeconds = -1.0; // At the last check.

      if (nowMs < nextCheckMs) return false;

      nextCheckMs = nowMs + msPerDesktopCheck;

      const double previous = idleSeconds;
      idleSeconds = getIdleSeconds();

      return (idleSeconds >= 0.0 && idleSeconds < previous) || screenIsLocked();
   }

   /*
    * Return true if the program should end.
    */
   bool handleEvent(const XEvent &event)
   {
      if (isScreensaver && shouldEndScreensaver(event)) return true;

      for (unsigned int i = 0; i < views.size(); ++i)
      {
         viewWindow &v = *views[i];

         if (event.xany.window != v.window) continue;

         switch (event.type)
         {
          case ConfigureNotify:
            glXMakeCurrent(display, v.window, v.glContext);
            v.content.reshape(event.xconfigure.width, event.xconfigure.height);
            break;

          case Expose:
            draw(v);
            break;

          case ClientMessage:
            return (Atom)event.xclient.data.l[0] == deleteMessage;
         }
      }

      return false;
   }
}

/*******************************************END*OF*FILE********************************************/

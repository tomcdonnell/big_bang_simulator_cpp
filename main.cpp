/**************************************************************************************************\
*
* "main.cpp" - Main file of the 'Big Bang' program.
*              Contains the main() function plus initialisation and event handling functions.
*
*              The program is also a Windows screensaver when its filename ends with ".scr".
*              Command line options (as defined by Windows):
*                 /s          Run as a screensaver, filling every monitor.
*                 /p <window> Display a preview inside the given window.
*                 /c          Display the settings window.
*              With no options, a screensaver displays its settings, and otherwise the program runs
*              in an ordinary window.
*
*     Author - Tom McDonnell 2004
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "lib_tom_cpp/vector.h"
#include "scenarios.h"
#include "settings.h"
#include "universe.h"

#include <windows.h>
#include <windowsx.h>
#include <mmsystem.h>

#include <GL/gl.h>
#include <GL/glu.h>

#include <vector>

#include <ctype.h>
#include <stdlib.h>
#include <time.h>

// File Scope Type Definitions /////////////////////////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   /*
    * A window, and the universe that is displayed in it.
    */
   class view
   {
    public:
      view(void)
      :
      window(NULL)       ,
      deviceContext(NULL),
      glContext(NULL)    ,
      metresPerPixel(1.0),
      U(NULL)
      {
         for (int id = 0; id < N_SETTINGS; ++id) settings[id] = loadSetting((settingId)id);

         createUniverse();
      }

      ~view(void) {delete U;}

      void createUniverse(void);
      void restartUniverse(void);

      double timeStep(void) const {return settings[SPEED_PERCENT] / 100.0;} // Simulated per frame.

      HWND      window;
      HDC       deviceContext;
      HGLRC     glContext;
      double    metresPerPixel,
                settings[N_SETTINGS]; // Indexed by settingId.
      universe *U;

    private:
      view(const view &);            // Not implemented, since each view has its own window.
      view &operator=(const view &); //
   };
}

// File Scope Variable Definitions and Function Declarations ///////////////////////////////////////

namespace
{
   const double msPerFrame  = 1000.0 / 60.0;
   const char   className[] = "BigBangSimulator",
                title[]     = "Big Bang Simulator";

   const int maxMouseMovement = 10; // (pixels) Movement needed to end the screensaver.

   std::vector<view *> views;

   bool  isScreensaver = false; // True if filling every monitor, and any input should end the program.
   POINT initialMousePos;       // (used only if isScreensaver)

   void useFullResolution(void);
   bool filenameIsScreensaver(void);
   int  reportError(void);

   int runInWindow(void);
   int runScreensaver(void);
   int runPreview(HWND parent);

   BOOL CALLBACK createViewForMonitor(HMONITOR, HDC, LPRECT, LPARAM);

   bool createView(DWORD style, DWORD extendedStyle, HWND parent, int x, int y, int w, int h);
   void destroyView(view *);

   int  choosePixelFormat(HDC);
   bool initOpenGl(view &);
   void createCharacters(HDC);
   void disableVsync(void);

   void mainLoop(void);
   void display(view &);
   void reshape(view &, int w, int h);
   void setupView(const view &);

   bool             shouldEndScreensaver(HWND, UINT, WPARAM, LPARAM);
   LRESULT CALLBACK handleMessage(HWND, UINT, WPARAM, LPARAM);
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Replace the universe with a new one, which may have random settings.
    * The functions setShape() and init() of the new one must then be called.
    */
   void view::createUniverse(void)
   {
      const double *s = settings;

      if (s[RANDOMIZE] != 0.0) chooseRandomSettings(settings);

      // Make the total gravity independent of the total mass (on average, since masses are random).
      const double averageMass = universe::averageMass(s[MIN_MASS], s[MAX_MASS]),
                   totalMass   =
                      (s[CENTRAL_MASS] > 0.0)?
                      averageMass * (s[N_PARTICLES] - 1.0) * (1.0 + s[CENTRAL_MASS]):
                      averageMass *  s[N_PARTICLES];

      delete U;

      U = new universe
      (
         s[GRAVITY] * 100.0 / totalMass,
         (int)s[N_PARTICLES],
         s[UNIT_RADIUS],
         s[REBOUND_COEFF],
         s[WRAP_EDGES]   != 0.0,
         s[WRAP_GRAVITY] != 0.0,
         s[MAX_INITIAL_V],
         s[INITIAL_ROTATION] / 100.0,
         s[CENTRAL_MASS],
         s[ACCRETION] != 0.0,
         s[REFRESH_PERIOD],
         s[GAS_DRAG] / 1000.0,
         s[GAS_HALF_LIFE] * 60.0,
         s[MIN_MASS],
         s[MAX_MASS],
         s[STELLAR_EVOLUTION] != 0.0,
         s[SHOW_MASSES] != 0.0
      );
   }

   /*
    * Begin again, with new random settings if that option is selected.
    */
   void view::restartUniverse(void)
   {
      if (settings[RANDOMIZE] != 0.0)
      {
         const rec2vector halfWorldDim = U->getHalfWorldDim();

         createUniverse();
         U->setShape(halfWorldDim.x / halfWorldDim.y);
      }

      U->init();
   }
}

// Main Function Definition ////////////////////////////////////////////////////////////////////////

/*
 *
 */
int main(int argc, char *argv[])
{
   // Make each run different.
   srand((unsigned)time(NULL));

   // Register the type of window used.
   WNDCLASSA windowClass = {};
   windowClass.style         = CS_OWNDC;
   windowClass.lpfnWndProc   = handleMessage;
   windowClass.hInstance     = GetModuleHandle(NULL);
   windowClass.hCursor       = LoadCursor(NULL, IDC_ARROW);
   windowClass.hbrBackground = (HBRUSH)GetStockObject(BLACK_BRUSH);
   windowClass.lpszClassName = className;
   RegisterClassA(&windowClass);

   useFullResolution();

   // Options may be upper or lower case, begin with '/' or '-', and have a window number either as
   // the next argument or after a colon (eg. "/p 1234", "/c:1234").
   const char *option = (argc > 1)? argv[1]: "";
   const char  letter = (option[0] == '/' || option[0] == '-')? tolower(option[1]): '\0';
   const char *number = (letter != '\0' && option[2] == ':')? option + 3: (argc > 2)? argv[2]: "0";
   const HWND  parent = (HWND)(UINT_PTR)_strtoui64(number, NULL, 10);

   switch (letter)
   {
    case 's': return runScreensaver();
    case 'p': return runPreview(parent);
    case 'c': return showSettingsWindow(parent);
    default : return filenameIsScreensaver()? showSettingsWindow(NULL): runInWindow();
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Use the full resolution of the monitors, even if Windows is set to enlarge text etc.
    * The function that does this is missing from the libraries supplied with some compilers.
    */
   void useFullResolution(void)
   {
      typedef BOOL (WINAPI *SetAwareFunc)(void);

      SetAwareFunc setAware =
         (SetAwareFunc)GetProcAddress(GetModuleHandleA("user32.dll"), "SetProcessDPIAware");

      if (setAware) setAware();
   }

   /*
    *
    */
   bool filenameIsScreensaver(void)
   {
      char      filename[MAX_PATH] = "";
      const int length             = GetModuleFileNameA(NULL, filename, MAX_PATH);

      return length > 4 && lstrcmpiA(filename + length - 4, ".scr") == 0;
   }

   /*
    *
    */
   int reportError(void)
   {
      MessageBoxA(NULL, "Could not create an OpenGL window.", title, MB_OK | MB_ICONERROR);
      return EXIT_FAILURE;
   }

   /*
    *
    */
   int runInWindow(void)
   {
      const DWORD style = WS_OVERLAPPEDWINDOW;

      // Find the size of window needed for the area inside its borders to be the size wanted.
      RECT r = {0, 0, 960, 540};
      AdjustWindowRect(&r, style, FALSE);

      const int w = r.right  - r.left,
                h = r.bottom - r.top;

      if (!createView(style, 0, NULL, CW_USEDEFAULT, CW_USEDEFAULT, w, h)) return reportError();

      mainLoop();

      return EXIT_SUCCESS;
   }

   /*
    * Fill each monitor with a different universe, until there is any keyboard or mouse input.
    */
   int runScreensaver(void)
   {
      isScreensaver = true;
      GetCursorPos(&initialMousePos);

      EnumDisplayMonitors(NULL, NULL, createViewForMonitor, 0);

      // Do not report an error, as nobody may be there to close the message.
      if (views.empty()) return EXIT_FAILURE;

      ShowCursor(FALSE);
      SetForegroundWindow(views[0]->window);

      mainLoop();

      return EXIT_SUCCESS;
   }

   /*
    * Called by Windows once for each monitor.
    * The window is made one pixel taller than the monitor because some graphics drivers (eg. NVIDIA)
    * take exclusive control of the monitor if an OpenGL window fits it exactly, which can cause
    * flickering and tearing, and prevents the screen from being captured.
    */
   BOOL CALLBACK createViewForMonitor(HMONITOR, HDC, LPRECT r, LPARAM)
   {
      createView
      (
         WS_POPUP, WS_EX_TOPMOST | WS_EX_TOOLWINDOW, NULL,
         r->left, r->top, r->right - r->left, r->bottom - r->top + 1
      );

      return TRUE; // Continue with the next monitor.
   }

   /*
    * Fill the window supplied (the picture of a monitor in the Windows screensaver settings).
    * The program ends when Windows destroys that window, which also destroys the window inside it.
    */
   int runPreview(HWND parent)
   {
      RECT r;

      if (!GetClientRect(parent, &r)) return EXIT_FAILURE;

      if (!createView(WS_CHILD, 0, parent, 0, 0, r.right, r.bottom)) return EXIT_FAILURE;

      mainLoop();

      return EXIT_SUCCESS;
   }

   /*
    * Create a window displaying a new universe, and add it to the list of views.
    * Return false if unsuccessful.
    */
   bool createView(DWORD style, DWORD extendedStyle, HWND parent, int x, int y, int w, int h)
   {
      view *v = new view;

      v->window = CreateWindowExA
      (
         extendedStyle, className, title, style,
         x, y, w, h, parent, NULL, GetModuleHandle(NULL), NULL
      );

      if (v->window == NULL || !initOpenGl(*v))
      {
         destroyView(v);
         return false;
      }

      // From now on, messages concerning the window can be handled.
      SetWindowLongPtr(v->window, GWLP_USERDATA, (LONG_PTR)v);
      views.push_back(v);

      RECT r;
      GetClientRect(v->window, &r);
      reshape(*v, r.right, r.bottom);
      v->U->init();

      ShowWindow(v->window, SW_SHOW);

      return true;
   }

   /*
    *
    */
   void destroyView(view *v)
   {
      if (v->glContext != NULL)
      {
         wglMakeCurrent(NULL, NULL);
         wglDeleteContext(v->glContext);
      }

      if (v->window != NULL)
      {
         SetWindowLongPtr(v->window, GWLP_USERDATA, 0);
         DestroyWindow(v->window);
      }

      delete v;
   }

   /*
    * Return the number of a pixel format having smooth edges (multisampling), or 0 if there is none.
    * The function that finds one is only available while an OpenGL context exists, and the pixel
    * format of a window can only be set once, so a temporary window is needed.
    */
   int choosePixelFormat(HDC deviceContext)
   {
      typedef BOOL (WINAPI *ChooseFormatFunc)(HDC, const int *, const FLOAT *, UINT, int *, UINT *);

      // These are defined in "wglext.h", which is not supplied with all compilers.
      const int attributes[] =
      {
         0x2001, GL_TRUE, // WGL_DRAW_TO_WINDOW_ARB
         0x2010, GL_TRUE, // WGL_SUPPORT_OPENGL_ARB
         0x2011, GL_TRUE, // WGL_DOUBLE_BUFFER_ARB
         0x2013, 0x202B , // WGL_PIXEL_TYPE_ARB, WGL_TYPE_RGBA_ARB
         0x2014, 24     , // WGL_COLOR_BITS_ARB
         0x2041, 1      , // WGL_SAMPLE_BUFFERS_ARB
         0x2042, 4      , // WGL_SAMPLES_ARB
         0
      };

      PIXELFORMATDESCRIPTOR p = {};
      p.nSize      = sizeof(p);
      p.nVersion   = 1;
      p.dwFlags    = PFD_DRAW_TO_WINDOW | PFD_SUPPORT_OPENGL | PFD_DOUBLEBUFFER;
      p.iPixelType = PFD_TYPE_RGBA;
      p.cColorBits = 24;

      HWND  tempWindow  = CreateWindowA("STATIC", "", WS_POPUP, 0, 0, 1, 1, NULL, NULL, NULL, NULL);
      HDC   tempDevice  = GetDC(tempWindow);
      SetPixelFormat(tempDevice, ChoosePixelFormat(tempDevice, &p), &p);
      HGLRC tempContext = wglCreateContext(tempDevice);
      wglMakeCurrent(tempDevice, tempContext);

      ChooseFormatFunc chooseFormat =
         (ChooseFormatFunc)wglGetProcAddress("wglChoosePixelFormatARB");

      int  format   = 0;
      UINT nFormats = 0;

      if
      (
         chooseFormat == NULL ||
         !chooseFormat(deviceContext, attributes, NULL, 1, &format, &nFormats) || nFormats == 0
      )
      {
         format = 0;
      }

      wglMakeCurrent(NULL, NULL);
      wglDeleteContext(tempContext);
      ReleaseDC(tempWindow, tempDevice);
      DestroyWindow(tempWindow);

      // Fall back to an ordinary pixel format.
      return (format != 0)? format: ChoosePixelFormat(deviceContext, &p);
   }

   /*
    * Return false if unsuccessful.
    */
   bool initOpenGl(view &v)
   {
      v.deviceContext = GetDC(v.window);

      const int             format = choosePixelFormat(v.deviceContext);
      PIXELFORMATDESCRIPTOR p;

      DescribePixelFormat(v.deviceContext, format, sizeof(p), &p);

      if (!SetPixelFormat(v.deviceContext, format, &p)) return false;

      v.glContext = wglCreateContext(v.deviceContext);

      if (v.glContext == NULL || !wglMakeCurrent(v.deviceContext, v.glContext)) return false;

      disableVsync();
      createCharacters(v.deviceContext);

      return true;
   }

   /*
    * Create the display lists that universe::draw() uses to draw numbers.
    * The characters are filled shapes, so they can be drawn at any size.
    */
   void createCharacters(HDC deviceContext)
   {
      const HFONT font = CreateFontA
      (
         -100, 0, 0, 0, FW_BOLD, FALSE, FALSE, FALSE, ANSI_CHARSET, OUT_TT_ONLY_PRECIS,
         CLIP_DEFAULT_PRECIS, DEFAULT_QUALITY, DEFAULT_PITCH, "Arial"
      );

      const HGDIOBJ     oldFont = SelectObject(deviceContext, font);
      const int         nChars  = universe::lastChar - universe::firstChar + 1;
      GLYPHMETRICSFLOAT metrics[nChars];

      wglUseFontOutlinesA
      (
         deviceContext, universe::firstChar, nChars, universe::firstCharList, 0.0, 0.0,
         WGL_FONT_POLYGONS, metrics
      );

      SelectObject(deviceContext, oldFont);
      DeleteObject(font);
   }

   /*
    * The frame rate is already limited by mainLoop().  Some graphics drivers (eg. NVIDIA) also use an
    * entire CPU core while waiting for vertical sync, so turn vertical sync off.
    */
   void disableVsync(void)
   {
      typedef BOOL (WINAPI *SwapIntervalFunc)(int);

      SwapIntervalFunc swapInterval = (SwapIntervalFunc)wglGetProcAddress("wglSwapIntervalEXT");

      if (swapInterval) swapInterval(0);
   }

   /*
    * Handle messages until told to quit, meanwhile advancing each universe once per frame, at a
    * rate independent of the computer's speed.
    */
   void mainLoop(void)
   {
      LARGE_INTEGER frequency, now;
      QueryPerformanceFrequency(&frequency);

      timeBeginPeriod(1); // Make waiting times accurate to 1ms.

      double nextFrameMs = 0.0;

      while (true)
      {
         MSG message;

         while (PeekMessage(&message, NULL, 0, 0, PM_REMOVE))
         {
            if (message.message == WM_QUIT)
            {
               timeEndPeriod(1);

               for (unsigned int i = 0; i < views.size(); ++i) destroyView(views[i]);

               views.clear();
               return;
            }

            TranslateMessage(&message);
            DispatchMessage(&message);
         }

         QueryPerformanceCounter(&now);
         const double nowMs = 1000.0 * now.QuadPart / frequency.QuadPart;

         if (nowMs < nextFrameMs)
         {
            // Wait until either the next frame is due, or a message arrives.
            const DWORD waitMs = (DWORD)(nextFrameMs - nowMs) + 1;
            MsgWaitForMultipleObjects(0, NULL, FALSE, waitMs, QS_ALLINPUT);
            continue;
         }

         // If running late, do not try to catch up.
         nextFrameMs = std::max(nextFrameMs + msPerFrame, nowMs);

         for (unsigned int i = 0; i < views.size(); ++i)
         {
            view &v = *views[i];

            v.U->simulate(v.timeStep());
            if (v.U->hasEnded()) v.restartUniverse();
            display(v);
         }
      }
   }

   /*
    *
    */
   void display(view &v)
   {
      wglMakeCurrent(v.deviceContext, v.glContext);

      glClear(GL_COLOR_BUFFER_BIT);

      setupView(v);

      v.U->draw(v.metresPerPixel);

      SwapBuffers(v.deviceContext);
   }

   /*
    *
    */
   void reshape(view &v, int w, int h)
   {
      if (w <= 0 || h <= 0) return; // Window has been minimised.

      v.U->setShape((double)w / h);
      v.metresPerPixel = 2.0 * v.U->getHalfWorldDim().x / w;

      wglMakeCurrent(v.deviceContext, v.glContext);
      glViewport(0, 0, w, h);
   }

   /*
    * Set up modelview matrix for viewing x-y plane from -tve z direction.
    * The origin is at the centre of the window.
    */
   void setupView(const view &v)
   {
      const rec2vector halfWorldDim = v.U->getHalfWorldDim();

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
         0.0, 0.0, 100.0, // Look from.
         0.0, 0.0,   0.0, // Look at  .
         0.0, 1.0,   0.0  // Up vector.
      );
   }

   /*
    * Return true if the message is keyboard or mouse input, or another program has been activated.
    */
   bool shouldEndScreensaver(HWND window, UINT message, WPARAM wParam, LPARAM lParam)
   {
      switch (message)
      {
       case WM_KEYDOWN:
       case WM_SYSKEYDOWN:
       case WM_LBUTTONDOWN:
       case WM_RBUTTONDOWN:
       case WM_MBUTTONDOWN:
       case WM_XBUTTONDOWN:
       case WM_MOUSEWHEEL:
         return true;

       case WM_ACTIVATEAPP:
         return wParam == FALSE;

       case WM_MOUSEMOVE:
       {
         // Windows sends this message when a window appears, even if the mouse has not been moved.
         POINT p = {GET_X_LPARAM(lParam), GET_Y_LPARAM(lParam)};
         ClientToScreen(window, &p);

         return
         (
            abs(p.x - initialMousePos.x) > maxMouseMovement ||
            abs(p.y - initialMousePos.y) > maxMouseMovement
         );
       }
      }

      return false;
   }

   /*
    * Called by Windows whenever something happens that concerns one of the windows.
    */
   LRESULT CALLBACK handleMessage(HWND window, UINT message, WPARAM wParam, LPARAM lParam)
   {
      view *v = (view *)GetWindowLongPtr(window, GWLP_USERDATA);

      if (v == NULL) return DefWindowProc(window, message, wParam, lParam);

      if (isScreensaver && shouldEndScreensaver(window, message, wParam, lParam))
      {
         PostQuitMessage(0);
         return 0;
      }

      switch (message)
      {
       case WM_SIZE:
         reshape(*v, LOWORD(lParam), HIWORD(lParam));
         return 0;

       case WM_PAINT:
         ValidateRect(window, NULL);
         display(*v);
         return 0;

       case WM_ERASEBKGND:
         return 1; // Everything is drawn by display().

       case WM_SYSCOMMAND:
         // Prevent Windows from starting a second copy of the screensaver.
         if (isScreensaver && (wParam & 0xFFF0) == SC_SCREENSAVE) return 0;
         break;

       case WM_DESTROY:
         v->window = NULL;
         PostQuitMessage(0);
         return 0;
      }

      return DefWindowProc(window, message, wParam, lParam);
   }
}

/*******************************************END*OF*FILE********************************************/

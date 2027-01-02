/**************************************************************************************************\
*
* "desktop_linux.h" - Communicates with the desktop (Linux version).
*
*                     Ubuntu's desktop (GNOME) no longer has screensavers.  This program can instead
*                     wait in the background, and run itself as a screensaver when nobody has used
*                     the computer for some time.  Locking the screen is left to the desktop.
*
*            Author - Tom McDonnell 2026
*
\**************************************************************************************************/

#ifndef DESKTOP_LINUX_H
#define DESKTOP_LINUX_H

// Function Declarations ///////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   const int minDelay     =  1, // (minutes) Time for which the computer must not be used before the
             maxDelay     = 60, //           screensaver starts.
             defaultDelay =  4;

   double getIdleSeconds(void); // Since the keyboard or mouse was used, or -1.0 if unknown.
   bool   screenIsLocked(void);

   // Of starting the screensaver automatically.  A delay of 0 means never.
   int  loadDelay(void);
   bool saveDelay(int minutes);

   int runInBackground(int delay);
}

#endif

/*******************************************END*OF*FILE********************************************/

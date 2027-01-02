/**************************************************************************************************\
*
* "desktop_linux.cpp" - Communicates with the desktop (Linux version).
*
*              Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "desktop_linux.h"

#include <gio/gio.h>

#include <algorithm>
#include <fstream>
#include <string>

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   // Only the program that has this name on the session bus waits in the background.
   const char busName[] = "io.github.tomcdonnell.BigBangSimulator";

   const char delayOption[] = "--wait ";

   const int inhibitIdle = 8; // Used by programs such as video players.  (Defined by GNOME.)

   /*
    * The state of the program while it waits in the background.
    */
   struct waiter
   {
      GMainLoop *loop;
      double     delay; // (s)
   };

   GVariant *callDesktop
   (
      const char *name, const char *path, const char *interface, const char *method, GVariant *,
      const char *replyType
   );

   std::string programFilename(void);
   std::string autostartFilename(void);

   bool     isInhibited(void);
   gboolean checkIdle(gpointer);
   void     checkAgainAfter(waiter *, double seconds);
   void     screensaverEnded(GPid, int status, gpointer);
   void     nameLost(GDBusConnection *, const gchar *name, gpointer);
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * A program running in Wayland is not told of input to other programs, so must ask the desktop.
    */
   double getIdleSeconds(void)
   {
      GVariant *const reply = callDesktop
      (
         "org.gnome.Mutter.IdleMonitor", "/org/gnome/Mutter/IdleMonitor/Core",
         "org.gnome.Mutter.IdleMonitor", "GetIdletime", NULL, "(t)"
      );

      if (reply == NULL) return -1.0;

      guint64 ms;
      g_variant_get(reply, "(t)", &ms);
      g_variant_unref(reply);

      return ms / 1000.0;
   }

   /*
    *
    */
   bool screenIsLocked(void)
   {
      GVariant *const reply = callDesktop
      (
         "org.gnome.ScreenSaver", "/org/gnome/ScreenSaver", "org.gnome.ScreenSaver", "GetActive",
         NULL, "(b)"
      );

      if (reply == NULL) return false;

      gboolean isLocked;
      g_variant_get(reply, "(b)", &isLocked);
      g_variant_unref(reply);

      return isLocked;
   }

   /*
    * The delay is found from the file that tells the desktop to run this program after logging in.
    */
   int loadDelay(void)
   {
      std::ifstream file(autostartFilename().c_str());
      std::string   line;

      while (std::getline(file, line))
      {
         const size_t i = line.rfind(delayOption);

         if (line.compare(0, 5, "Exec=") == 0 && i != std::string::npos)
         {
            const int delay = atoi(line.c_str() + i + sizeof(delayOption) - 1);

            return std::max(minDelay, std::min(delay, maxDelay));
         }
      }

      return 0;
   }

   /*
    * Arrange for the program to wait in the background, both now and after logging in.
    * Return false if unsuccessful.
    */
   bool saveDelay(int minutes)
   {
      const std::string filename = autostartFilename();

      if (minutes == 0)
      {
         if (access(filename.c_str(), F_OK) == 0 && remove(filename.c_str()) != 0) return false;
      }
      else
      {
         gchar *const directory = g_path_get_dirname(filename.c_str());
         g_mkdir_with_parents(directory, 0700); // Has no effect if it exists.
         g_free(directory);

         std::ofstream file(filename.c_str());

         // In this type of file, a name in quotes may contain spaces.
         file << "[Desktop Entry]\n"
              << "Type=Application\n"
              << "Name=Big Bang Simulator\n"
              << "Comment=Runs the screensaver when the computer is not being used\n"
              << "Exec=\"" << programFilename() << "\" " << delayOption << minutes << "\n"
              << "Icon=big-bang-simulator\n"
              << "NoDisplay=true\n";

         file.close();

         if (file.fail()) return false;
      }

      // Replace the program that is already waiting, if any.  (With a delay of 0, the new one ends
      // at once.)
      char text[16];
      snprintf(text, sizeof(text), "%d", minutes);

      const std::string program = programFilename();
      const gchar      *arguments[] = {program.c_str(), "--wait", text, NULL};

      return g_spawn_async
      (
         NULL, (gchar **)arguments, NULL,
         (GSpawnFlags)(G_SPAWN_STDOUT_TO_DEV_NULL | G_SPAWN_STDERR_TO_DEV_NULL),
         NULL, NULL, NULL, NULL
      );
   }

   /*
    * Run the screensaver whenever the computer has not been used for the given number of minutes.
    * If this program is already waiting in the background, replace it.
    */
   int runInBackground(int delay)
   {
      waiter w = {g_main_loop_new(NULL, FALSE), delay * 60.0};

      if (delay > 0 && getIdleSeconds() < 0.0)
      {
         fprintf(stderr, "This desktop does not say how long the computer has not been used.\n");
         return EXIT_FAILURE;
      }

      const guint id = g_bus_own_name
      (
         G_BUS_TYPE_SESSION, busName,
         (GBusNameOwnerFlags)
         (
            G_BUS_NAME_OWNER_FLAGS_ALLOW_REPLACEMENT | G_BUS_NAME_OWNER_FLAGS_REPLACE
         ),
         NULL, NULL, nameLost, &w, NULL
      );

      checkAgainAfter(&w, 1.0);
      g_main_loop_run(w.loop);

      g_bus_unown_name(id);
      g_main_loop_unref(w.loop);

      return EXIT_SUCCESS;
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Ask another program on the session bus to do something.  Return NULL if unsuccessful.
    */
   GVariant *callDesktop
   (
      const char *name, const char *path, const char *interface, const char *method,
      GVariant *parameters, const char *replyType
   )
   {
      static GDBusConnection *const bus = g_bus_get_sync(G_BUS_TYPE_SESSION, NULL, NULL);

      if (bus == NULL) return NULL;

      return g_dbus_connection_call_sync
      (
         bus, name, path, interface, method, parameters, G_VARIANT_TYPE(replyType),
         G_DBUS_CALL_FLAGS_NO_AUTO_START, 500, NULL, NULL
      );
   }

   /*
    *
    */
   std::string programFilename(void)
   {
      char          filename[4096];
      const ssize_t length = readlink("/proc/self/exe", filename, sizeof(filename));

      return (length > 0)? std::string(filename, length): "big-bang-simulator";
   }

   /*
    *
    */
   std::string autostartFilename(void)
   {
      return std::string(g_get_user_config_dir()) + "/autostart/big-bang-simulator.desktop";
   }

   /*
    * Return true if another program (eg. a video player) has asked that the screen be left alone.
    */
   bool isInhibited(void)
   {
      GVariant *const reply = callDesktop
      (
         "org.gnome.SessionManager", "/org/gnome/SessionManager", "org.gnome.SessionManager",
         "IsInhibited", g_variant_new("(u)", inhibitIdle), "(b)"
      );

      if (reply == NULL) return false;

      gboolean inhibited;
      g_variant_get(reply, "(b)", &inhibited);
      g_variant_unref(reply);

      return inhibited;
   }

   /*
    *
    */
   void checkAgainAfter(waiter *w, double seconds)
   {
      g_timeout_add((guint)(1000.0 * seconds), checkIdle, w);
   }

   /*
    * Start the screensaver if it is time.  If not, wait for as long as must pass before it could
    * be.
    */
   gboolean checkIdle(gpointer data)
   {
      waiter *const w = (waiter *)data;

      const double remaining = w->delay - getIdleSeconds();

      if (w->delay <= 0.0) g_main_loop_quit(w->loop);
      else if (remaining > 0.0) checkAgainAfter(w, std::max(1.0, remaining));
      else if (screenIsLocked() || isInhibited()) checkAgainAfter(w, 10.0);
      else
      {
         const std::string program     = programFilename();
         const gchar      *arguments[] = {program.c_str(), "--screensaver", NULL};
         GPid              child;

         if
         (
            g_spawn_async
            (
               NULL, (gchar **)arguments, NULL, G_SPAWN_DO_NOT_REAP_CHILD, NULL, NULL, &child, NULL
            )
         )
         {
            g_child_watch_add(child, screensaverEnded, w);
         }
         else checkAgainAfter(w, 60.0);
      }

      return G_SOURCE_REMOVE;
   }

   /*
    *
    */
   void screensaverEnded(GPid child, int, gpointer data)
   {
      g_spawn_close_pid(child);

      // If it could not run, do not try again at once.
      checkAgainAfter((waiter *)data, 10.0);
   }

   /*
    * Called if another copy of the program replaces this one, or if the desktop is closed.
    */
   void nameLost(GDBusConnection *, const gchar *, gpointer data)
   {
      g_main_loop_quit(((waiter *)data)->loop);
   }
}

/*******************************************END*OF*FILE********************************************/

/**************************************************************************************************\
*
* "settings_window_linux.cpp" - The window used to change the settings (Linux version).
*
*                      Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings_window_linux.h"

#include "desktop_linux.h"
#include "scenarios.h"
#include "settings.h"

#include <gtk/gtk.h>

#include <string>
#include <vector>

#include <stdio.h>
#include <stdlib.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   const char *const tabNames[] =
   {
      "Scenarios", "Particles", "Physics", "Stars", "Galaxy", "Display", "Screensaver"
   };

   const int nTabs          = sizeof(tabNames) / sizeof(tabNames[0]),
             galaxyTab      = 4,
             screensaverTab = nTabs - 1;

   /*
    * The wording should be the same as in "settings.rc".
    */
   struct controlInfo
   {
      int         tab,
                  id;          // settingId.
      const char *label,
                 *explanation; // (or NULL)
   };

   const controlInfo controls[] =
   {
      {
         1, N_PARTICLES, "Number of particles",
         "The time needed for the calculations grows with roughly the square of this number.  High "
         "values are too slow for most computers."
      },
      {1, MIN_MASS, "Minimum particle mass", NULL},
      {
         1, MAX_MASS, "Maximum particle mass",
         "The initial mass of each particle is random and between these, with small masses more "
         "likely."
      },
      {
         1, UNIT_RADIUS, "Radius of 1 kg particle",
         "Radius is proportional to the cube root of mass, so that all particles have the same "
         "density.  Any particles for which there is no room are left out."
      },
      {
         1, MAX_INITIAL_V, "Max initial velocity",
         "The x and y components of each particle's initial velocity are random, and between plus "
         "and minus this value, in m/s."
      },
      {
         1, INITIAL_ROTATION, "Initial angular velocity",
         "Rotation of all the particles about their centre of mass.  At 100% it balances gravity, "
         "on average (with a central body, orbits are nearly circular).  Not used with periodic "
         "boundary conditions."
      },
      {
         2, GRAVITY, "Gravitational constant",
         "G in F = Gmm/r², in Nm²/kg², if the total mass is 100 kg.  G varies inversely with the "
         "total mass, so that the total gravity does not."
      },
      {
         2, REBOUND_COEFF, "Coefficient of restitution",
         "Speed of separation after a collision / speed of approach.  0 is perfectly inelastic, "
         "and 1 is perfectly elastic.  Impacts slower than 1 m/s never rebound."
      },
      {
         2, ACCRETION, "Merge overlapping particles (accretion)",
         "Particles that meet at less than 1 m/s pass into each other, and merge into one when the "
         "smaller is entirely inside the larger.  The combined particle's radius is proportional "
         "to the cube root of its mass."
      },
      {
         2, WRAP_EDGES, "Periodic boundary conditions",
         "Opposite edges of the window are joined, so that a particle leaving through one edge "
         "returns through the opposite edge.  Gravity and collisions act by the shortest path, "
         "across the edges or not."
      },
      {
         2, WRAP_GRAVITY, "Gravity from all periodic images",
         "Gravity acts by every path across the edges instead of only the shortest, as if the "
         "window were surrounded by endless copies (images) of itself."
      },
      {
         3, STELLAR_EVOLUTION, "Stellar evolution",
         "Dust brightens once 200 kg has gathered in a clump.  At 600 kg the clump becomes a star, "
         "which ages from blue to red.  From 1500 kg it then explodes, as a supernova."
      },
      {
         3, CENTRAL_MASS, "Central body mass",
         "Mass of a body at the centre, as a multiple of the total mass of the other particles.  "
         "It is a black hole from 3000 kg, or a star from 600 kg.  0 means no such body."
      },
      {
         3, GAS_DRAG, "Gas drag",
         "Drag force on each particle, for each m/s of its velocity relative to gas that orbits "
         "the central body.  Gradually makes orbits circular.  Used only if there is a central "
         "body, and not with periodic boundary conditions."
      },
      {
         3, GAS_HALF_LIFE, "Gas half-life",
         "Simulated time in which the gas drag halves, as the gas disperses.  0 means that it "
         "never disperses.  At a time scale of 100%, one minute passes every second."
      },
      {
         4, GALAXY, "Galaxy",
         "Each particle stands for many stars, so particles do not collide.  They begin as a "
         "rotating disc, held together by dark matter.  Gravity makes spiral arms form, dissolve "
         "and form again."
      },
      {
         4, GALAXY_STARS, "Number of stars",
         "Takes the place of 'Number of particles'.  The more there are, the clearer the arms.  "
         "High values are too slow for some computers."
      },
      {
         5, SPEED_PERCENT, "Time scale",
         "Rate at which simulated time passes.  At 100%, one minute is simulated every second.  "
         "Changes only how quickly events are shown, not the physics."
      },
      {
         5, REFRESH_PERIOD, "Refresh period",
         "Real time after which a new simulation begins.  It begins sooner if all the particles in "
         "the window form a single clump."
      },
      {5, SHOW_MASSES, "Show the masses of planets, stars and black holes (kg)", NULL}
   };

   const int nControls = sizeof(controls) / sizeof(controls[0]);

   struct galaxyTypeInfo
   {
      const char *name,
                 *explanation;
   };

   const galaxyTypeInfo galaxyTypeInfos[] =
   {
      {"S0 (lenticular)", "A large bulge of old stars, and no gas, so no spiral arms form."},
      {"Sa"             , "A heavy bulge, and tight spiral arms."},
      {"Sb"             , "A lighter bulge, and looser arms."},
      {"Sc"             , "No bulge, and the loosest arms."}
   };

   GtkWidget *settingWidgets[N_SETTINGS], // A slider or checkbox for each, indexed by settingId.
                                          //   (NULL for those that have radio buttons.)
             *autostartCheckbox,
             *delaySlider;

   // The radio buttons for SCENARIO (the last is for 'Custom') and GALAXY_TYPE, indexed by
   // settingId and then by position.
   std::vector<GtkWidget *> radioButtons[N_SETTINGS];

   GtkWidget *createPage(void);
   GtkWidget *createSlider(double min, double max, double step);
   GtkWidget *createExplanation(const char *text, int indent);

   void addSlider(GtkWidget *page, const char *label, GtkWidget *slider, const char *explanation);
   void addCheckbox(GtkWidget *page, GtkWidget *checkbox, const char *explanation);
   void addSetting(GtkWidget *page, const controlInfo &);
   void addRadioButton
   (
      GtkWidget *page, int id, const char *label, const char *explanation, int indent
   );
   void addScenarios(GtkWidget *page);
   void addGalaxyTypes(GtkWidget *page);
   void addScreensaverControls(GtkWidget *page);

   inline bool isCheckbox(int id) {return settingInfos[id].format == NULL;}

   void setPosition(int id, int position);
   int  getPosition(int id);
   void getPositions(int positions[N_SETTINGS]);
   void updateControls(void);
   bool save(void);

   gchar *formatValue(GtkScale *, gdouble value, gpointer);
   gchar *formatDelay(GtkScale *, gdouble value, gpointer);
   void   valueChanged(GtkWidget *, gpointer);
   void   scenarioChanged(GtkWidget *, gpointer);

   bool isUpdating = false; // True while this program is changing several controls.
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Display the settings window, and wait for it to be closed.
    */
   int showSettingsWindow(void)
   {
      g_set_prgname("big-bang-simulator"); // This is how the desktop finds the program's icon.

      if (!gtk_init_check(NULL, NULL))
      {
         fprintf(stderr, "Big Bang Simulator: could not open a window.\n");
         return EXIT_FAILURE;
      }

      GtkWidget *const dialog   = gtk_dialog_new(),
                *const space    = gtk_dialog_get_content_area(GTK_DIALOG(dialog)),
                *const notebook = gtk_notebook_new();

      gtk_window_set_title(GTK_WINDOW(dialog), "Big Bang Simulator Settings");
      gtk_window_set_default_size(GTK_WINDOW(dialog), 860, -1);

      gtk_dialog_add_button(GTK_DIALOG(dialog), "_Defaults", GTK_RESPONSE_APPLY );
      gtk_dialog_add_button(GTK_DIALOG(dialog), "_Cancel"  , GTK_RESPONSE_CANCEL);
      gtk_dialog_add_button(GTK_DIALOG(dialog), "_OK"      , GTK_RESPONSE_OK    );
      gtk_dialog_set_default_response(GTK_DIALOG(dialog), GTK_RESPONSE_OK);

      GtkWidget *pages[nTabs];

      for (int i = 0; i < nTabs; ++i)
      {
         pages[i] = createPage();
         gtk_notebook_append_page(GTK_NOTEBOOK(notebook), pages[i], gtk_label_new(tabNames[i]));
      }

      for (int i = 0; i < nControls; ++i) addSetting(pages[controls[i].tab], controls[i]);

      addScenarios(pages[0]);
      addGalaxyTypes(pages[galaxyTab]);
      addScreensaverControls(pages[screensaverTab]);

      gtk_box_pack_start(GTK_BOX(space), notebook, TRUE, TRUE, 0);

      // This setting affects all the tabs.
      const controlInfo randomize =
      {
         0, RANDOMIZE, "Randomize settings on each restart",
         "Each restart chooses a scenario from the Scenarios tab at random, and varies its "
         "values.\nYour own settings on the other tabs are kept but not used, except those on "
         "the Display tab, which always apply."
      };
      GtkWidget *const bottom = createPage();
      addSetting(bottom, randomize);
      gtk_box_pack_start(GTK_BOX(space), bottom, FALSE, FALSE, 0);

      for (int id = 0; id < N_SETTINGS; ++id) setPosition(id, loadPosition(id));

      updateControls();
      gtk_widget_show_all(dialog);

      int response;

      while (true)
      {
         response = gtk_dialog_run(GTK_DIALOG(dialog));

         if (response == GTK_RESPONSE_APPLY)
         {
            for (int id = 0; id < N_SETTINGS; ++id) setPosition(id, defaultPosition(id));
            updateControls();
            continue;
         }

         if (response != GTK_RESPONSE_OK || save()) break;

         GtkWidget *const message = gtk_message_dialog_new
         (
            GTK_WINDOW(dialog), GTK_DIALOG_MODAL, GTK_MESSAGE_ERROR, GTK_BUTTONS_OK,
            "Could not save the settings."
         );
         gtk_dialog_run(GTK_DIALOG(message));
         gtk_widget_destroy(message);
      }

      gtk_widget_destroy(dialog);

      return (response == GTK_RESPONSE_NONE)? EXIT_FAILURE: EXIT_SUCCESS;
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    *
    */
   GtkWidget *createPage(void)
   {
      GtkWidget *const page = gtk_grid_new();

      gtk_grid_set_column_spacing(GTK_GRID(page), 12);
      gtk_container_set_border_width(GTK_CONTAINER(page), 12);

      return page;
   }

   /*
    *
    */
   GtkWidget *createSlider(double min, double max, double step)
   {
      GtkWidget *const slider = gtk_scale_new_with_range
      (
         GTK_ORIENTATION_HORIZONTAL, min, max, step
      );

      gtk_scale_set_value_pos(GTK_SCALE(slider), GTK_POS_RIGHT);
      gtk_range_set_round_digits(GTK_RANGE(slider), 0); // Select only whole number positions.
      gtk_widget_set_hexpand(slider, TRUE);

      return slider;
   }

   /*
    *
    */
   GtkWidget *createExplanation(const char *text, int indent)
   {
      GtkWidget *const label = gtk_label_new(text);

      gtk_label_set_line_wrap(GTK_LABEL(label), TRUE);
      gtk_label_set_xalign(GTK_LABEL(label), 0.0);
      gtk_label_set_max_width_chars(GTK_LABEL(label), 100);
      gtk_widget_set_margin_start(label, indent);
      gtk_widget_set_margin_bottom(label, 10);
      gtk_style_context_add_class(gtk_widget_get_style_context(label), "dim-label");

      return label;
   }

   /*
    *
    */
   void addSlider(GtkWidget *page, const char *label, GtkWidget *slider, const char *explanation)
   {
      GtkWidget *const name = gtk_label_new(label);

      gtk_label_set_xalign(GTK_LABEL(name), 0.0);
      gtk_grid_attach_next_to(GTK_GRID(page), name, NULL, GTK_POS_BOTTOM, 1, 1);
      gtk_grid_attach_next_to(GTK_GRID(page), slider, name, GTK_POS_RIGHT, 1, 1);

      if (explanation != NULL)
      {
         gtk_grid_attach_next_to
         (
            GTK_GRID(page), createExplanation(explanation, 0), slider, GTK_POS_BOTTOM, 1, 1
         );
      }
   }

   /*
    *
    */
   void addCheckbox(GtkWidget *page, GtkWidget *checkbox, const char *explanation)
   {
      gtk_grid_attach_next_to(GTK_GRID(page), checkbox, NULL, GTK_POS_BOTTOM, 2, 1);

      if (explanation != NULL)
      {
         gtk_grid_attach_next_to
         (
            GTK_GRID(page), createExplanation(explanation, 24), checkbox, GTK_POS_BOTTOM, 2, 1
         );
      }
   }

   /*
    *
    */
   void addSetting(GtkWidget *page, const controlInfo &info)
   {
      const gpointer   id     = GINT_TO_POINTER(info.id);
      GtkWidget *const widget =
      (
         isCheckbox(info.id)?
         gtk_check_button_new_with_label(info.label):
         createSlider(minPosition(info.id), maxPosition(info.id), 1.0)
      );

      settingWidgets[info.id] = widget;

      if (isCheckbox(info.id))
      {
         addCheckbox(page, widget, info.explanation);
         g_signal_connect(widget, "toggled", G_CALLBACK(valueChanged), id);
      }
      else
      {
         addSlider(page, info.label, widget, info.explanation);
         g_signal_connect(widget, "format-value" , G_CALLBACK(formatValue ), id);
         g_signal_connect(widget, "value-changed", G_CALLBACK(valueChanged), id);
      }
   }

   /*
    * Add another to the group of radio buttons for the setting.
    */
   void addRadioButton
   (
      GtkWidget *page, int id, const char *label, const char *explanation, int indent
   )
   {
      std::vector<GtkWidget *> &buttons = radioButtons[id];

      GtkWidget *const button = gtk_radio_button_new_with_label_from_widget
      (
         (buttons.empty())? NULL: GTK_RADIO_BUTTON(buttons[0]), label
      ),
      *const text = createExplanation(explanation, indent + 24);

      gtk_widget_set_margin_start(button, indent);
      gtk_grid_attach_next_to(GTK_GRID(page), button, NULL, GTK_POS_BOTTOM, 2, 1);
      gtk_grid_attach_next_to(GTK_GRID(page), text, button, GTK_POS_BOTTOM, 2, 1);
      buttons.push_back(button);
   }

   /*
    * Add a radio button for each scenario, and for 'Custom'.
    */
   void addScenarios(GtkWidget *page)
   {
      GtkWidget *const introduction = createExplanation
      (
         "Selecting a scenario sets values in the other tabs, which can then be changed.  "
         "Selecting it again undoes the changes.  The settings on the Display tab are not "
         "affected.", 0
      );
      gtk_grid_attach_next_to(GTK_GRID(page), introduction, NULL, GTK_POS_BOTTOM, 2, 1);

      for (int i = 0; i <= nScenarios(); ++i)
      {
         addRadioButton(page, SCENARIO, scenarioName(i), scenarioExplanation(i), 0);

         // (The signal "toggled" would not be sent if the button were already selected.)
         g_signal_connect
         (
            radioButtons[SCENARIO][i], "clicked", G_CALLBACK(scenarioChanged), GINT_TO_POINTER(i)
         );
      }
   }

   /*
    *
    */
   void addGalaxyTypes(GtkWidget *page)
   {
      GtkWidget *const heading = gtk_label_new("Type, from the Hubble sequence:");

      gtk_label_set_xalign(GTK_LABEL(heading), 0.0);
      gtk_widget_set_margin_start(heading, 24);
      gtk_grid_attach_next_to(GTK_GRID(page), heading, NULL, GTK_POS_BOTTOM, 2, 1);

      for (int i = 0; i <= maxPosition(GALAXY_TYPE); ++i)
      {
         const galaxyTypeInfo &info = galaxyTypeInfos[i];

         addRadioButton(page, GALAXY_TYPE, info.name, info.explanation, 24);

         g_signal_connect
         (
            radioButtons[GALAXY_TYPE][i], "toggled", G_CALLBACK(valueChanged),
            GINT_TO_POINTER(GALAXY_TYPE)
         );
      }
   }

   /*
    *
    */
   void addScreensaverControls(GtkWidget *page)
   {
      const int delay = loadDelay();

      autostartCheckbox = gtk_check_button_new_with_label
      (
         "Start the screensaver when the computer is not being used"
      );
      delaySlider = createSlider(minDelay, maxDelay, 1.0);

      addCheckbox
      (
         page, autostartCheckbox,
         "Big Bang Simulator waits in the background, including after you next log in.  It does "
         "not start while a video is playing, and ends when the screen is locked."
      );
      addSlider
      (
         page, "Start after", delaySlider,
         "This must be less than the time after which Ubuntu turns the screen off, which is in the "
         "Power section of Ubuntu's own settings."
      );

      g_signal_connect(autostartCheckbox, "toggled"     , G_CALLBACK(valueChanged), NULL);
      g_signal_connect(delaySlider      , "format-value", G_CALLBACK(formatDelay ), NULL);

      gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(autostartCheckbox), delay > 0);
      gtk_range_set_value(GTK_RANGE(delaySlider), (delay > 0)? delay: defaultDelay);
   }

   /*
    *
    */
   void setPosition(int id, int position)
   {
      if (!radioButtons[id].empty())
      {
         const bool wasUpdating = isUpdating;

         isUpdating = true; // Otherwise this would be treated as a click.
         gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(radioButtons[id][position]), TRUE);
         isUpdating = wasUpdating;
         return;
      }

      GtkWidget *const widget = settingWidgets[id];

      if (isCheckbox(id)) gtk_toggle_button_set_active(GTK_TOGGLE_BUTTON(widget), position == 1);
      else                gtk_range_set_value(GTK_RANGE(widget), position);
   }

   /*
    *
    */
   int getPosition(int id)
   {
      const std::vector<GtkWidget *> &buttons = radioButtons[id];

      if (!buttons.empty())
      {
         int i = 0;

         while
         (
            i < maxPosition(id) && !gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(buttons[i]))
         )
         {
            ++i;
         }

         return i;
      }

      GtkWidget *const widget = settingWidgets[id];

      return
      (
         isCheckbox(id)?
         (gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(widget))? 1: 0):
         (int)(gtk_range_get_value(GTK_RANGE(widget)) + 0.5)
      );
   }

   /*
    *
    */
   void getPositions(int positions[N_SETTINGS])
   {
      for (int id = 0; id < N_SETTINGS; ++id) positions[id] = getPosition(id);
   }

   /*
    * Show which scenario the settings are based on and whether they have been changed since, and
    * prevent settings from being changed if they have no effect.
    */
   void updateControls(void)
   {
      int positions[N_SETTINGS];
      getPositions(positions);

      const int scenario = findScenario(positions);

      setPosition(SCENARIO, scenario);

      for (int i = 0; i <= nScenarios(); ++i)
      {
         std::string name = scenarioName(i);

         if (i == scenario && i < nScenarios() && !matchesScenario(i, positions))
         {
            name += " (changed)";
         }

         gtk_button_set_label(GTK_BUTTON(radioButtons[SCENARIO][i]), name.c_str());

         // 'Custom' cannot be selected by the user, since it has no values of its own.
         gtk_widget_set_sensitive
         (
            radioButtons[SCENARIO][i],
            positions[RANDOMIZE] == 0 && (i < nScenarios() || i == scenario)
         );
      }

      isUpdating = false;

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         if (settingWidgets[id] == NULL) continue;

         gtk_widget_set_sensitive(settingWidgets[id], settingHasEffect(id, positions));
      }

      for (int i = 0; i <= maxPosition(GALAXY_TYPE); ++i)
      {
         gtk_widget_set_sensitive
         (
            radioButtons[GALAXY_TYPE][i], settingHasEffect(GALAXY_TYPE, positions)
         );
      }

      gtk_widget_set_sensitive
      (
         delaySlider, gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(autostartCheckbox))
      );
   }

   /*
    * Return false if unsuccessful.
    */
   bool save(void)
   {
      bool saved = true;

      for (int id = 0; id < N_SETTINGS; ++id)
      {
         if (!savePosition(id, getPosition(id))) saved = false;
      }

      const bool starts = gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(autostartCheckbox));
      const int  delay  = (starts)? (int)(gtk_range_get_value(GTK_RANGE(delaySlider)) + 0.5): 0;

      // If nothing has changed, do not disturb the program that is waiting in the background.
      if (delay != loadDelay() && !saveDelay(delay)) saved = false;

      return saved;
   }

   /*
    * Called to find the text to display beside a slider.  The text is freed by GTK.
    */
   gchar *formatValue(GtkScale *, gdouble value, gpointer data)
   {
      const int id = GPOINTER_TO_INT(data);

      const char *const format = (id == MIN_MASS)? "%.1f kg": settingInfos[id].format;

      return g_strdup_printf(format, valueOfPosition(id, (int)(value + 0.5)));
   }

   /*
    *
    */
   gchar *formatDelay(GtkScale *, gdouble value, gpointer)
   {
      return g_strdup_printf("%.0f min", value);
   }

   /*
    * Called whenever a setting is changed, whether by the user or by this program.
    */
   void valueChanged(GtkWidget *, gpointer data)
   {
      const int id = GPOINTER_TO_INT(data);

      // Ignore changes made before all the controls exist.
      if (settingWidgets[RANDOMIZE] == NULL || isUpdating) return;

      // The minimum mass must not be greater than the maximum, so each pushes the other.
      if (id == MIN_MASS || id == MAX_MASS)
      {
         const int other    = (id == MIN_MASS)? MAX_MASS: MIN_MASS,
                   position = getPosition(id);

         if ((id == MIN_MASS)? getPosition(other) < position: getPosition(other) > position)
         {
            setPosition(other, position);
         }
      }

      updateControls();
   }

   /*
    * Called when a radio button is clicked, and also when it ceases to be selected.
    */
   void scenarioChanged(GtkWidget *button, gpointer data)
   {
      const int scenario = GPOINTER_TO_INT(data);

      if (isUpdating || !gtk_toggle_button_get_active(GTK_TOGGLE_BUTTON(button))) return;

      if (scenario < nScenarios())
      {
         int positions[N_SETTINGS];
         getPositions(positions);

         selectScenario(scenario, positions);

         isUpdating = true;
         for (int id = 0; id < N_SETTINGS; ++id) setPosition(id, positions[id]);
      }

      updateControls();
   }
}

/*******************************************END*OF*FILE********************************************/

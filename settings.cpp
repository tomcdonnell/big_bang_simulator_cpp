/**************************************************************************************************\
*
* "settings.cpp" - Settings that can be changed by the user.
*                  Settings are saved in the Windows registry, or in a file (Linux version).
*
*         Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "settings.h"
#include "universe.h"

#ifdef _WIN32
#include <windows.h>
#else
#include <sys/stat.h>
#endif

#include <algorithm>
#include <fstream>
#include <map>
#include <string>

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

// File Scope Constants and Function Declarations //////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   double defaultValue(int id);

   bool loadValue(int id, double &value);
   bool saveValue(int id, double value);
   bool deleteValue(int id);
}

// Global Constants ////////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   const settingInfo settingInfos[N_SETTINGS] =
   {
      {"Particles"        ,  2, 5000,    1, 1.0 , "%.0f"    }, // Must be a whole number.
      {"MinMass"          ,  1,   20,   10, 1.0 , "%.1f"    },
      {"MaxMass"          ,  1,   20,   10, 1.0 , "%.1f kg" },
      {"UnitRadius"       ,  1,  100,   10, 1.0 , "%.1f m"  },
      {"MaxInitialV"      ,  0,    5,  100, 0.1 , "%.2f m/s"},
      {"InitialRotation"  ,  0,  100,   10, 5.0 , "%.1f%%"  },
      {"CentralMass"      ,  0,   20,   20, 1.0 , "%.2f"    },
      {"GasDrag"          ,  0,    5,  100, 0.1 , "%.2f g/s"},
      {"GasHalfLife"      ,  0,  120,   10, 1.0 , "%.1f min"},
      {"Gravity"          ,  1,   40,   10, 1.0 , "%.1f"    },
      {"ReboundCoeff"     ,  0,    1, 1000, 0.01, "%.3f"    },
      {"SpeedPercent"     , 25,  200,    2, 5.0 , "%.1f%%"  },
      {"RefreshPeriod"    ,  1,   60,   10, 1.0 , "%.1f min"},
      {"Accretion"        ,  0,    1,    1, 1.0 , NULL      },
      {"StellarEvolution" ,  0,    1,    1, 1.0 , NULL      },
      {"WrapEdges"        ,  0,    1,    1, 1.0 , NULL      },
      {"WrapGravity"      ,  0,    1,    1, 1.0 , NULL      },
      {"ShowMasses"       ,  0,    1,    1, 1.0 , NULL      },
      {"Galaxy"           ,  0,    1,    1, 1.0 , NULL      },
      {"GalaxyType"       ,  0,    3,    1, 1.0 , "%.0f"    }, // Displayed as a name.
      {"Randomize"        ,  0,    1,    1, 1.0 , NULL      },
      {"Scenario"         ,  0,    5,    1, 1.0 , "%.0f"    }  // 5 is nScenarios().
   };
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Return the value chosen by the user, or the default if none has been chosen.
    */
   double loadSetting(settingId id)
   {
      const int position = loadPosition(id);

      // The default might be between two slider positions, so must not be calculated from one.
      return (position == defaultPosition(id))? defaultValue(id): valueOfPosition(id, position);
   }

   /*
    * Return the slider position nearest to the value.
    */
   int positionOfValue(int id, double value)
   {
      const double position = floor(value * settingInfos[id].stepsPerUnit + 0.5);

      return (int)std::max((double)minPosition(id), std::min(position, (double)maxPosition(id)));
   }

   /*
    * Write the value as it should be displayed to the user.
    */
   void writeValue(int id, int position, char text[32])
   {
      const double value = valueOfPosition(id, position);

      if (id == GALAXY_TYPE) snprintf(text, 32, "%s", universe::galaxyTypeName((int)value));
      else                   snprintf(text, 32, settingInfos[id].format, value);
   }

   /*
    *
    */
   int defaultPosition(int id)
   {
      return positionOfValue(id, defaultValue(id));
   }

   /*
    * Return the slider position for the saved value, or for the default if none has been saved.
    */
   int loadPosition(int id)
   {
      const settingInfo &info = settingInfos[id];
      double             value;

      // Ignore values that this program could not have saved.  (The form of the condition is such
      // that a value that is not a number is also ignored.)
      if (!loadValue(id, value) || !(value >= info.minValue && value <= info.maxValue))
      {
         return defaultPosition(id);
      }

      return positionOfValue(id, value);
   }

   /*
    * Return false if unsuccessful.
    * Defaults are not saved, so that if they are changed in "universe.h" the change has an effect.
    */
   bool savePosition(int id, int position)
   {
      return
      (
         (position == defaultPosition(id))?
         deleteValue(id): saveValue(id, valueOfPosition(id, position))
      );
   }

   /*
    * Return true if the setting has an effect, given the positions of all of them.  WRAP_GRAVITY
    * has an effect only if WRAP_EDGES is selected, and INITIAL_ROTATION and GAS_DRAG only if it is
    * not.  GAS_DRAG also needs a central body, and GAS_HALF_LIFE needs gas drag.  GALAXY takes the
    * place of most of the others.  If RANDOMIZE is selected, only the settings that
    * chooseRandomSettings() does not change have an effect.
    */
   bool settingHasEffect(int id, const int positions[N_SETTINGS])
   {
      const bool randomize = (positions[RANDOMIZE ] == 1),
                 galaxy    = (positions[GALAXY    ] == 1),
                 wrapEdges = (positions[WRAP_EDGES] == 1),
                 gasOrbits = (!wrapEdges && positions[CENTRAL_MASS] > 0),
                 gasDrags  = (gasOrbits && positions[GAS_DRAG] > 0);

      switch (id)
      {
       case SPEED_PERCENT   :
       case REFRESH_PERIOD  :
       case SHOW_MASSES     :
       case RANDOMIZE       : return true;
       case SCENARIO        :
       case N_PARTICLES     :
       case UNIT_RADIUS     :
       case GRAVITY         :
       case GALAXY          : return !randomize;
       case GALAXY_TYPE     : return !randomize &&  galaxy;
       case WRAP_GRAVITY    : return !randomize && !galaxy &&  wrapEdges;
       case INITIAL_ROTATION: return !randomize && !galaxy && !wrapEdges;
       case GAS_DRAG        : return !randomize && !galaxy &&  gasOrbits;
       case GAS_HALF_LIFE   : return !randomize && !galaxy &&  gasDrags;
       default              : return !randomize && !galaxy;
      }
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * The defaults are those of the universe class, so that they only need to be changed there.
    */
   double defaultValue(int id)
   {
      static const universe U;

      switch (id)
      {
       case N_PARTICLES      : return U.getNParticles();
       case MIN_MASS         : return U.getMinMass();
       case MAX_MASS         : return U.getMaxMass();
       case UNIT_RADIUS      : return U.getUnitRadius();
       case MAX_INITIAL_V    : return U.getMaxInitialV();
       case INITIAL_ROTATION : return U.getInitialRotation() * 100.0;
       case CENTRAL_MASS     : return U.getCentralMass();
       case GAS_DRAG         : return U.getGasDrag() * 1000.0;
       case GAS_HALF_LIFE    : return U.getGasHalfLife() / 60.0;
       case GRAVITY          : return U.getG() * U.getNParticles()
                                    * U.averageMass(U.getMinMass(), U.getMaxMass()) / 100.0;
       case REBOUND_COEFF    : return U.getReboundCoeff();
       case REFRESH_PERIOD   : return U.getRefreshPeriod();
       case ACCRETION        : return U.getAccretion();
       case STELLAR_EVOLUTION: return U.getStellarEvolution();
       case WRAP_EDGES       : return U.getWrapEdges();
       case WRAP_GRAVITY     : return U.getWrapGravity();
       case SHOW_MASSES      : return U.getShowMasses();
       case GALAXY           : return U.getGalaxy();
       case GALAXY_TYPE      : return U.getGalaxyType();
       case SPEED_PERCENT    : return 100.0;
       case SCENARIO         : return settingInfos[id].maxValue; // None has been selected.
       default             : return 0.0; // RANDOMIZE
      }
   }

   /*
    * Convert text to a number.  Return false if it is not one.
    */
   bool readNumber(const char *text, double &value)
   {
      char *end;
      value = strtod(text, &end);

      return end != text && *end == '\0';
   }

   /*
    * The format has enough digits for any value that a slider can select.
    */
   void writeNumber(double value, char text[32])
   {
      snprintf(text, 32, "%.10g", value);
   }

#ifdef _WIN32

   const char registryKey[] = "Software\\Big Bang Simulator";

   /*
    * Return false if there is no saved value.
    */
   bool loadValue(int id, double &value)
   {
      // Values are saved as text.  Earlier versions saved the position, as a number.
      union {char text[32]; DWORD position;} data = {""};
      DWORD size = sizeof(data.text) - 1, // Leave room for a terminating zero.
            type = 0;
      HKEY  key;

      if (RegOpenKeyExA(HKEY_CURRENT_USER, registryKey, 0, KEY_READ, &key) != ERROR_SUCCESS)
      {
         return false;
      }

      const LONG result =
         RegQueryValueExA(key, settingInfos[id].name, NULL, &type, (BYTE *)data.text, &size);

      RegCloseKey(key);

      if (result != ERROR_SUCCESS) return false;

      if (type == REG_SZ) return readNumber(data.text, value);

      value = data.position * settingInfos[id].oldStep;

      return type == REG_DWORD;
   }

   /*
    * Return false if unsuccessful.
    */
   bool saveValue(int id, double value)
   {
      HKEY key;

      if
      (
         RegCreateKeyExA
         (
            HKEY_CURRENT_USER, registryKey, 0, NULL, 0, KEY_WRITE, NULL, &key, NULL
         )
         != ERROR_SUCCESS
      )
      {
         return false;
      }

      char text[32];
      writeNumber(value, text);

      const LONG result = RegSetValueExA
      (
         key, settingInfos[id].name, 0, REG_SZ, (const BYTE *)text, strlen(text) + 1
      );

      RegCloseKey(key);

      return result == ERROR_SUCCESS;
   }

   /*
    * Return false if unsuccessful.  (It is not a failure if there was no saved value.)
    */
   bool deleteValue(int id)
   {
      HKEY       key;
      const LONG opened = RegOpenKeyExA(HKEY_CURRENT_USER, registryKey, 0, KEY_WRITE, &key);

      if (opened != ERROR_SUCCESS) return opened == ERROR_FILE_NOT_FOUND;

      const LONG result = RegDeleteValueA(key, settingInfos[id].name);

      RegCloseKey(key);

      return result == ERROR_SUCCESS || result == ERROR_FILE_NOT_FOUND;
   }

#else

   typedef std::map<std::string, std::string> textMap; // Saved values, indexed by name.

   /*
    * Return the directory in which programs should save their settings (see the "XDG Base Directory
    * Specification").
    */
   std::string configDirectory(void)
   {
      const char *const config = getenv("XDG_CONFIG_HOME"),
                 *const home   = getenv("HOME");

      if (config != NULL && config[0] == '/') return config;

      return std::string((home != NULL)? home: "") + "/.config";
   }

   /*
    *
    */
   std::string settingsFilename(void)
   {
      return configDirectory() + "/big-bang-simulator.conf";
   }

   /*
    * Each line of the file is a name and a value, separated by '='.
    */
   textMap readFile(void)
   {
      std::ifstream file(settingsFilename().c_str());
      std::string   line;
      textMap       values;

      while (std::getline(file, line))
      {
         const size_t i = line.find('=');

         if (i != std::string::npos) values[line.substr(0, i)] = line.substr(i + 1);
      }

      return values;
   }

   /*
    * Return false if unsuccessful, in which case the existing file is unchanged.
    */
   bool writeFile(const textMap &values)
   {
      const std::string filename = settingsFilename(),
                        newName  = filename + ".new";

      mkdir(configDirectory().c_str(), 0700); // Has no effect if it exists.

      std::ofstream file(newName.c_str());

      for (textMap::const_iterator i = values.begin(); i != values.end(); ++i)
      {
         file << i->first << '=' << i->second << '\n';
      }

      file.close();

      return !file.fail() && rename(newName.c_str(), filename.c_str()) == 0;
   }

   /*
    * Return false if there is no saved value.
    */
   bool loadValue(int id, double &value)
   {
      const textMap                 values = readFile();
      const textMap::const_iterator i      = values.find(settingInfos[id].name);

      return i != values.end() && readNumber(i->second.c_str(), value);
   }

   /*
    * Return false if unsuccessful.
    */
   bool saveValue(int id, double value)
   {
      char text[32];
      writeNumber(value, text);

      textMap values = readFile();
      values[settingInfos[id].name] = text;

      return writeFile(values);
   }

   /*
    * Return false if unsuccessful.  (It is not a failure if there was no saved value.)
    */
   bool deleteValue(int id)
   {
      textMap values = readFile();

      return values.erase(settingInfos[id].name) == 0 || writeFile(values);
   }

#endif
}

/*******************************************END*OF*FILE********************************************/

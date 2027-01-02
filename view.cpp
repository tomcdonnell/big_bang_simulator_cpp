/**************************************************************************************************\
*
* "view.cpp" - A universe and the settings used to create it, displayed in a window.
*
*     Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "view.h"

#include "lib_tom_cpp/vector.h"
#include "scenarios.h"

#ifdef _WIN32
#include <windows.h>
#endif

#include <GL/gl.h>

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    *
    */
   view::view(void)
   :
   metresPerPixel(1.0),
   U(NULL)
   {
      for (int id = 0; id < N_SETTINGS; ++id) settings[id] = loadSetting((settingId)id);

      createUniverse();
   }

   /*
    *
    */
   void view::advance(void)
   {
      U->simulate(settings[SPEED_PERCENT] / 100.0);

      if (U->hasEnded()) restartUniverse();
   }

   /*
    *
    */
   void view::reshape(int w, int h)
   {
      if (w <= 0 || h <= 0) return; // Window has been minimised.

      U->setShape((double)w / h);
      metresPerPixel = 2.0 * U->getHalfWorldDim().x / w;

      glViewport(0, 0, w, h);
   }

   /*
    *
    */
   void view::draw(void) const
   {
      glClear(GL_COLOR_BUFFER_BIT);

      setupMatrices();

      U->draw(metresPerPixel);
   }

   /*
    * Replace the universe with a new one, which may have random settings.
    * The functions setShape() and init() of the new one must then be called.
    */
   void view::createUniverse(void)
   {
      const double *s = settings;

      if (s[RANDOMIZE] != 0.0) chooseRandomSettings(settings);

      // All the particles of a galaxy have the same mass, since heavy ones would disturb its arms.
      const bool   galaxy      = (s[GALAXY] != 0.0);
      const double minMass     = (galaxy)? 1.0: s[MIN_MASS],
                   maxMass     = (galaxy)? 1.0: s[MAX_MASS],
                   centralMass = (galaxy)? universe::galaxyCentralMass(): s[CENTRAL_MASS];

      const int nParticles = (int)((galaxy)? 1000.0 * s[GALAXY_STARS] + 0.5: s[N_PARTICLES]);

      // Make the total gravity independent of the total mass (on average, since masses are random).
      const double averageMass = universe::averageMass(minMass, maxMass),
                   totalMass   =
                      (centralMass > 0.0)?
                      averageMass * (nParticles - 1.0) * (1.0 + centralMass):
                      averageMass *  nParticles;

      delete U;

      U = new universe
      (
         s[GRAVITY] * 100.0 / totalMass,
         nParticles,
         s[UNIT_RADIUS],
         s[REBOUND_COEFF],
         s[WRAP_EDGES]   != 0.0,
         s[WRAP_GRAVITY] != 0.0,
         s[MAX_INITIAL_V],
         s[INITIAL_ROTATION] / 100.0,
         centralMass,
         s[ACCRETION] != 0.0,
         s[REFRESH_PERIOD],
         s[GAS_DRAG] / 1000.0,
         s[GAS_HALF_LIFE] * 60.0,
         minMass,
         maxMass,
         s[STELLAR_EVOLUTION] != 0.0,
         s[SHOW_MASSES] != 0.0,
         galaxy,
         (int)s[GALAXY_TYPE]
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

   /*
    * Set up the matrices so that distances are in metres.
    * The origin is at the centre of the window.
    */
   void view::setupMatrices(void) const
   {
      const rec2vector halfWorldDim = U->getHalfWorldDim();

      glMatrixMode(GL_PROJECTION);
      glLoadIdentity();
      glOrtho
      (
         -halfWorldDim.x,  halfWorldDim.x, // Left  , right.
         -halfWorldDim.y,  halfWorldDim.y, // Bottom, top  .
         -1.0             ,  1.0              // Near  , far  .
      );

      glMatrixMode(GL_MODELVIEW);
      glLoadIdentity();
   }
}

/*******************************************END*OF*FILE********************************************/

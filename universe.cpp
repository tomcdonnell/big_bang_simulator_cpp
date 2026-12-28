/**************************************************************************************************\
*
* "universe.cpp" - Member function definitions for class universe ("universe.h")
*
*         Author - Tom McDonnell 2005
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "universe.h"

#include <GL/glut.h>

#include <iostream>

#include <assert.h>

// Global Variable Definitions /////////////////////////////////////////////////////////////////////

namespace bigBang
{
   extern rec2vector
   worldDim,     // Defined in main.cpp.
   halfWorldDim; // Defined in main.cpp.
}

// File Scope Constants and Functions //////////////////////////////////////////////////////////////

namespace
{
   using namespace bigBang;

   // All durations are in simulation steps (approx. 60 per second).
   const int
   fadeInDuration    =   60, // Time taken for a new universe to appear.
   fadeOutDuration   =  120, // Time taken for an old universe to disappear.
   settledDuration   =  300, // Time for which to show a universe after it has become one clump.
   maxLifeTime       = 7200, // Time after which to start again even if not settled.
   clumpTestInterval =   30; // Time between tests for having become one clump.

   /*
    * Set the colour of the particle to a random hue.
    */
   void setRandomColour(particle &p)
   {
      const double hue = random(0.0, 2.0 * M_PI);

      // The three components are one third of a cycle apart.
      p.red   = 0.6 + 0.4 * cos(hue                   );
      p.green = 0.6 + 0.4 * cos(hue - 2.0 * M_PI / 3.0);
      p.blue  = 0.6 + 0.4 * cos(hue + 2.0 * M_PI / 3.0);
   }

   /*
    * Draw a filled circle, shaded from a highlight at upper left to a dark edge at lower right so
    * that it looks like a ball.
    */
   void drawBall(const particle &p, double radius, double brightness)
   {
      const int    nSides    = 32;
      const double highlight = 0.35; // Distance from centre as a fraction of radius.

      glBegin(GL_TRIANGLE_FAN);

      glColor3f
      (
         brightness * (0.5 + 0.5 * p.red  ),
         brightness * (0.5 + 0.5 * p.green),
         brightness * (0.5 + 0.5 * p.blue )
      );
      glVertex2f(p.pos.x - highlight * radius, p.pos.y + highlight * radius);

      for (int i = 0; i <= nSides; ++i)
      {
         const double angle = 2.0 * M_PI * i / nSides,
                      shade = brightness * (0.4 + 0.25 * cos(angle - 0.75 * M_PI));

         glColor3f(shade * p.red, shade * p.green, shade * p.blue);
         glVertex2f(p.pos.x + radius * cos(angle), p.pos.y + radius * sin(angle));
      }

      glEnd();
   }
}

// Class Universe Member Function Definitions //////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Start a new universe.
    */
   void universe::init(void)
   {
      unsigned int i, j;
      bool placed;

      nSteps        = 0;
      nSettledSteps = 0;
      nFadeOutSteps = 0;

      pVectorOld.resize(nParticles);
      pVectorNew.resize(nParticles);

      for (i = 0; i < pVectorOld.size(); ++i)
      {
         placed = false;

         while (!placed)
         {
            // Initialise particle positions to random within range [partRadius, max - partRadius].
            pVectorOld[i].pos.x = random(particleRadius, worldDim.x - particleRadius);
            pVectorOld[i].pos.y = random(particleRadius, worldDim.y - particleRadius);

            placed = true;

            // Detect collisions in initial placement.
            for (j = 0; j < i; ++j)
            {
               if (detectParticleOverlap(pVectorOld[i], pVectorOld[j]))
               {
                  placed = false;
               }
            }
         }

         // Initialise particle velocities to random within range [maxInitialV, -maxInitialV].
         pVectorOld[i].vel.x = random(-maxInitialV, maxInitialV);
         pVectorOld[i].vel.y = random(-maxInitialV, maxInitialV);

         setRandomColour(pVectorOld[i]);
      }
/*
      // Override with test values.
      pVectorOld[0].pos = rec2vector(halfWorldDim.x + 50.0,          100.0);
      pVectorOld[0].vel = rec2vector(                  0.0,            4.0);
      pVectorOld[1].pos = rec2vector(halfWorldDim.x       , halfWorldDim.y);
      pVectorOld[1].vel = rec2vector(                  0.0,           -2.0);
*/
      // Both arrays must be valid, since draw() may be called before the first simulate().
      pVectorNew = pVectorOld;

      glutPostRedisplay();
   }

   /*
    * Draw universe in new position.
    */
   void universe::draw(void)
   {
      for (unsigned int i = 0; i < pVectorOld.size(); ++i)
      {
         drawBall(pVectorOld[i], particleRadius, brightness());
      }
   }

   /*
    * Advance the universe by timeStep.
    */
   void universe::simulate(double timeStep)
   {
      moveParticles(timeStep);
      bounceParticles();
      resolveCollisions();

      // The new state of the universe is now legal so we can swap the new and old particle arrays.
      pVectorOld.swap(pVectorNew);

      updateLifeCycle();
   }

   /*
    * Once all the particles have settled into one clump, or the universe has become too old, fade
    * out and then start a new universe.
    */
   void universe::updateLifeCycle(void)
   {
      ++nSteps;

      if (nFadeOutSteps > 0)
      {
         if (++nFadeOutSteps > fadeOutDuration) init();

         return;
      }

      if (nSteps % clumpTestInterval == 0)
      {
         nSettledSteps = (allInOneClump())? nSettledSteps + clumpTestInterval: 0;
      }

      if (nSettledSteps >= settledDuration || nSteps >= maxLifeTime) nFadeOutSteps = 1;
   }

   /*
    * Return true if every particle is connected to every other by a chain of particles that are
    * touching (or very nearly so).
    */
   bool universe::allInOneClump(void)
   {
      const double maxDistance = 2.2 * particleRadius;

      // Starting with particle 0, repeatedly add the neighbours of the particles found so far.
      std::vector<bool>         found(nParticles, false);
      std::vector<unsigned int> clump(1, 0);
      found[0] = true;

      for (unsigned int i = 0; i < clump.size(); ++i)
      {
         for (unsigned int j = 0; j < nParticles; ++j)
         {
            if (!found[j] && distance(pVectorOld[clump[i]].pos, pVectorOld[j].pos) < maxDistance)
            {
               found[j] = true;
               clump.push_back(j);
            }
         }
      }

      return clump.size() == nParticles;
   }

   /*
    * Return the brightness at which to draw the universe (range [0.0, 1.0]).
    */
   double universe::brightness(void)
   {
      const double fadeIn  = (double)nSteps / fadeInDuration,
                   fadeOut = 1.0 - (double)nFadeOutSteps / fadeOutDuration;

      return std::max(0.0, std::min(1.0, std::min(fadeIn, fadeOut)));
   }

   /*
    * Calculate new position and velocity for all particles,
    * resulting from their acceleration due to the gravitational
    * force between them and all other particles over the small period timeStep.
    * Data from the OLD array is used to produce new data for particle i in the NEW array.
    * This may result in overlap, as collisions are not detected here.
    */
   void universe::moveParticles(const double &timeStep)
   {
      assert(timeStep >= 0.0);

      for (unsigned int i = 0; i < nParticles; ++i)
      {
         rec2vector acc = rec2vector(0, 0);

         // Sum accelerations of particle i due to particles j.
         for (unsigned int j = 0; j < pVectorOld.size(); ++j)
         {
            if (i == j)
            {
               continue;
            }

            acc += convToRec(gravForce(pVectorOld[i], pVectorOld[j]) / particleMass);
         }

         // Set new velocity of particle i.
         pVectorNew[i].vel = pVectorOld[i].vel + acc * timeStep;
      }

      supportTouchingParticles(timeStep);

      // Set new positions.
      for (unsigned int i = 0; i < nParticles; ++i)
      {
         pVectorNew[i].pos = pVectorOld[i].pos + pVectorNew[i].vel * timeStep;
      }
   }

   /*
    * For each pair of particles that are resting against each other (or very nearly so), limit the
    * speed at which they approach each other so that they will just touch at the end of timeStep.
    * This cancels the component of gravity that is opposed by the contact between the particles.
    *
    * This must be done before the particles are moved.  If resting contacts were instead left for
    * resolveCollisions() to correct, clumps of particles would slowly gain energy and spin apart.
    */
   void universe::supportTouchingParticles(const double &timeStep)
   {
      if (timeStep <= 0.0) return;

      const int maxPasses = 20;

      for (int pass = 0; pass < maxPasses; ++pass)
      {
         bool velocityChanged = false;

         for (unsigned int i = 0; i < nParticles; ++i)
         {
            for (unsigned int j = i + 1; j < nParticles; ++j)
            {
               const rec2vector diff = pVectorOld[j].pos - pVectorOld[i].pos;
               const double     d    = magnitude(diff),
                                gap  = std::max(0.0, d - 2.0 * particleRadius);

               if (d == 0.0 || gap > restingSpeed * timeStep) continue;

               const rec2vector unit          = diff / d;
               const double     approachSpeed =
                  vectDotProduct(pVectorNew[i].vel - pVectorNew[j].vel, unit);
               const double     excess        = approachSpeed - gap / timeStep;

               // Faster approaches are real collisions, and are left for resolveCollisions().
               if (excess > 1e-9 && approachSpeed < restingSpeed)
               {
                  pVectorNew[i].vel -= (excess / 2.0) * unit;
                  pVectorNew[j].vel += (excess / 2.0) * unit;
                  velocityChanged = true;
               }
            }
         }

         if (!velocityChanged) break;
      }
   }

   /*
    * Resolve all overlaps between particles in the NEW array.
    * Separating one pair may push a particle into another (or into a wall), so several passes are
    * made.  Any small overlap remaining after the last pass is dealt with in the next time step.
    */
   void universe::resolveCollisions(void)
   {
      const int maxPasses = 20;

      for (int pass = 0; pass < maxPasses; ++pass)
      {
         bool overlapFound = false;

         for (unsigned int i = 0; i < nParticles; ++i)
         {
            for (unsigned int j = i + 1; j < nParticles; ++j)
            {
               if (detectParticleOverlap(pVectorNew[i], pVectorNew[j]))
               {
                  collideParticles(pVectorNew[i], pVectorNew[j]);
                  overlapFound = true;
               }
            }
         }

         if (!overlapFound) break;

         bounceParticles();
      }
   }

   /*
    * Given that p1 & p2 are overlapping, move them apart until they are just touching, and if they
    * are moving towards each other, update their velocities to their post-collision values.
    */
   void universe::collideParticles(particle &p1, particle &p2)
   {
      const double d = distance(p1.pos, p2.pos);

      // Create unit vectors in direction p1->p2 and p2->p1.
      // (If the particles are at the same position any direction will do.)
      rec2vector p1p2 = (d > 0.0)? (p2.pos - p1.pos) / d: rec2vector(1.0, 0.0);
      rec2vector p2p1 = -p1p2;

      // Move each particle half of the overlap distance.
      const double halfOverlap = (2.0 * particleRadius - d) / 2.0;
      p1.pos += halfOverlap * p2p1;
      p2.pos += halfOverlap * p1p2;

      // Calculate the speed at which the particles are approaching each other.
      const double impactVMag = vectDotProduct(p1.vel, p1p2) + vectDotProduct(p2.vel, p2p1);

      if (impactVMag <= 0.0)
      {
         return; // Already moving apart.
      }

      // Slow impacts do not rebound (a coefficient of 0.5 leaves zero relative velocity in the
      // direction of impact).  This allows particles held together by gravity to come to rest
      // against each other, instead of undergoing endless tiny collisions.
      const double reboundVMag = impactVMag * ((impactVMag < restingSpeed)? 0.5: reboundCoeff);

      // Update p1 and p2 velocities.
      p1.vel += reboundVMag * p2p1;
      p2.vel += reboundVMag * p1p2;
   }
}

/*******************************************END*OF*FILE*******************************************/

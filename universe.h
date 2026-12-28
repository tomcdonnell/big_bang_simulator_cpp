/**************************************************************************************************\
*
* "universe.h" -
*
*       Author - Tom McDonnell 2005
*
\**************************************************************************************************/

#ifndef UNIVERSE_H
#define UNIVERSE_H

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "lib_tom_cpp/vector.h"

#include <algorithm>
#include <fstream>
#include <vector>

// Class Definitions ///////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   using namespace TomsLibVector;

   class particle
   {
    public:
      rec2vector pos, vel;
      float      red, green, blue; // Range [0.0, 1.0].
   };

   /*
    *
    */
   class universe
   {
    public:

      /*
       * Constructor.
       */
      universe
      (
         const double _G                 =  5.0  ,
         const int    _nParticles        = 100   ,
         const double _particleRadius    = 18.0  ,
         const double _particleMass      =  1.0  , 
         const double _maxInitialV       =  1.0  ,
         const double _reboundCoeff      =  0.9  ,
         const double _restingSpeed      =  1.0
      )
      :
      nParticles(_nParticles)        ,
      G(_G)                          ,
      particleRadius(_particleRadius),
      particleMass(_particleMass)    ,
      maxInitialV(_maxInitialV)      ,
      reboundCoeff(_reboundCoeff)    ,
      restingSpeed(_restingSpeed)    ,
      nSteps(0)                      ,
      nSettledSteps(0)               ,
      nFadeOutSteps(0)
      {}

      void init(void);
      void draw(void);
      void simulate(double timeStep);

    private:

      inline pol2vector             gravForce(const particle &, const particle &);
      inline bool       detectParticleOverlap(const particle &, const particle &);

      void moveParticles(const double &timeStep);

      inline void bounceParticles(void);
      inline void   wrapParticles(void);

      void supportTouchingParticles(const double &timeStep);
      void resolveCollisions(void);
      void collideParticles(particle &, particle &);

      void   updateLifeCycle(void);
      bool   allInOneClump(void);
      double brightness(void);

      const unsigned int nParticles;

      const double
      G,                 // (Nm^2 / kg^2) universal gravitational constant.
                         //   Chosen arbitrarily, but for consistent velocities,
                         //   needs to be inv-proportional to nParticles
                         //   (fewer particles need stronger gravity).
      particleRadius,    // (m) (see worldDim in "main.cpp")
      particleMass  ,    // (kg)
      maxInitialV   ,    // (m/s)
      reboundCoeff  ,    // Fraction of approach speed given to each particle in a collision.
                         //   (1.0 = perfectly elastic, 0.5 = no rebound).
      restingSpeed;      // (m/s) Particles colliding slower than this do not rebound.

      int
      nSteps,        // Number of steps simulated since the last call to init().
      nSettledSteps, // Number of steps for which all particles have been in one clump.
      nFadeOutSteps; // Number of steps since fading out began (0 if not fading out).

      std::vector<particle>
      pVectorOld, // Old array is always in consistent state (ie. no overlap).
      pVectorNew; // New array is used during simulation to ensure that all inconsistencies are
                  // removed before old becomes new and vice-versa.
   };
}

#endif

// Inline Member Function Definitions /////////////////////////////////////////////////////////////

namespace bigBang
{
   using namespace TomsLibVector;

   /*
    * Calculate the gravitational force on p1 due to the
    * gravitational field interaction between p1 and p2.
    */
   inline pol2vector universe::gravForce(const particle &p1, const particle &p2)
   {
      pol2vector f = convToPol(p2.pos - p1.pos);

      // Particles cannot be closer than touching, so limit r to prevent enormous forces should
      // they overlap (eg. when the window is made too small to contain them all).
      const double r = std::max(f.getR(), 2.0 * particleRadius);

      f.setR((G * 2.0 * particleMass) / pow(r, 2.0));

      return f;
   }

   extern rec2vector worldDim; // defined in "main.cpp"

   /*
    * If particles positions are outside world boundaries,
    * Calculate new positions mirrored about the border line(s) that was(were) exceeded.
    * (result is particles bounce off walls)
    */
   inline void universe::bounceParticles(void)
   {
      for (unsigned int i = 0; i < nParticles; ++i)
      {
         const double &r = particleRadius;
         rec2vector   &p = pVectorNew[i].pos,
                      &v = pVectorNew[i].vel;

         // Bounce x coordinate and velocity.
              if (p.x > worldDim.x - r) {p.x = 2.0 * (worldDim.x - r) - p.x; v.x = -fabs(v.x);}
         else if (p.x <              r) {p.x = 2.0 *               r  - p.x; v.x =  fabs(v.x);}

         // Bounce y coordinate and velocity.
              if (p.y > worldDim.y - r) {p.y = 2.0 * (worldDim.y - r) - p.y; v.y = -fabs(v.y);}
         else if (p.y <              r) {p.y = 2.0 *               r  - p.y; v.y =  fabs(v.y);}

         // Particles may be far outside the boundaries if the window has been made smaller.
         p.x = std::max(r, std::min(p.x, worldDim.x - r));
         p.y = std::max(r, std::min(p.y, worldDim.y - r));
      }
   }

   /*
    * Alternative to bounce().
    * If particles positions are outside world boundaries,
    * Calculate new positions by wrapping coordinates through opposite walls.
    * (result is particles disappear through one wall, and reappear at the opposite one)
    */
   inline void universe::wrapParticles(void)
   {
      for (unsigned int i = 0; i < nParticles; ++i)
      {
         rec2vector   &p = pVectorNew[i].pos;

         // Wrap x coordinate.
              if (p.x > worldDim.x) p.x -= worldDim.x;
         else if (p.x <        0.0) p.x += worldDim.x;

         // Wrap y coordinate.
              if (p.y > worldDim.y) p.y -= worldDim.y;
         else if (p.y <        0.0) p.y += worldDim.y;
      }
   }

   /*
    * Detect overlap between particles p1 & p2.
    */
   inline bool universe::detectParticleOverlap(const particle &p1, const particle &p2)
   {   
      const double &r = particleRadius;

      return
      (
         p1.pos.x + r > p2.pos.x - r &&
         p1.pos.x - r < p2.pos.x + r &&
         p1.pos.y + r > p2.pos.y - r &&
         p1.pos.y - r < p2.pos.y + r &&
         distance(p1.pos, p2.pos) < 2.0 * particleRadius
      );
   }
}

/*******************************************END*OF*FILE********************************************/

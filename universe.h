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
         const double _particleRadius    =  4.0  ,
         const double _reboundCoeff      =  0.4  ,
         const double _particleMass      =  1.0  ,
         const double _maxInitialV       =  1.0  ,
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

      void setShape(double aspectRatio); // Must be called before init().
      void init(void);
      void draw(double minRadius);
      void simulate(double timeStep);

      rec2vector getHalfWorldDim(void)   const {return halfWorldDim  ;}
      double     getG(void)              const {return G             ;}
      int        getNParticles(void)     const {return nParticles    ;}
      double     getParticleRadius(void) const {return particleRadius;}
      double     getReboundCoeff(void)   const {return reboundCoeff  ;}

    private:

      inline pol2vector             gravForce(const particle &, const particle &);
      inline bool       detectParticleOverlap(const particle &, const particle &);

      void moveParticles(const double &timeStep);

      void supportTouchingParticles(const double &timeStep);
      void resolveCollisions(void);
      void collideParticles(particle &, particle &);

      void   updateLifeCycle(void);
      bool   isVisible(const particle &);
      bool   allVisibleInOneClump(void);
      double brightness(void);

      const unsigned int nParticles;

      const double
      G,                 // (Nm^2 / kg^2) universal gravitational constant.
                         //   Chosen arbitrarily, but for consistent velocities,
                         //   needs to be inv-proportional to nParticles
                         //   (fewer particles need stronger gravity).
      particleRadius,    // (m) (see worldArea in "universe.cpp")
      particleMass  ,    // (kg)
      maxInitialV   ,    // (m/s)
      reboundCoeff  ,    // Fraction of approach speed given to each particle in a collision.
                         //   (1.0 = perfectly elastic, 0.5 = no rebound).
      restingSpeed;      // (m/s) Particles colliding slower than this do not rebound.

      rec2vector halfWorldDim; // (m) Distances from the centre of the window to its edges.

      int
      nSteps,        // Number of steps simulated since the last call to init().
      nSettledSteps, // Number of steps for which all visible particles have been in one clump.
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
      // they overlap slightly.
      const double r = std::max(f.getR(), 2.0 * particleRadius);

      f.setR((G * 2.0 * particleMass) / pow(r, 2.0));

      return f;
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

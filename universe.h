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
         const double _reboundCoeff      =  0.5  ,
         const bool   _wrapEdges         = false ,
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
      wrapEdges(_wrapEdges)          ,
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
      bool       getWrapEdges(void)      const {return wrapEdges     ;}

    private:

      inline void                     wrap(rec2vector &) const;
      inline rec2vector       displacement(const particle &, const particle &) const;
      inline pol2vector             gravForce(const particle &, const particle &);
      inline bool       detectParticleOverlap(const particle &, const particle &);

      int  nSubStepsNeeded(double timeStep);
      void moveParticles(const double &timeStep);

      void supportTouchingParticles(const double &timeStep);
      void resolveCollisions(void);
      void collideParticles(particle &, particle &);

      void   updateLifeCycle(void);
      void   drawParticle(const particle &, double radius);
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
                         //   (1.0 = perfectly elastic, 0.5 = no rebound).  Must not be less than
                         //   0.5, or particles would continue to approach after colliding.
      restingSpeed;      // (m/s) Particles colliding slower than this do not rebound.

      const bool wrapEdges; // If true, opposite edges of the window are joined, so that a particle
                            // leaving through one edge returns through the opposite edge, and all
                            // distances are measured by the shortest route (across edges or not).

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
    * Given a position, move it by whole widths and heights of the window so that it is inside.
    * Given a displacement, change it to the shortest equivalent displacement.
    */
   inline void universe::wrap(rec2vector &v) const
   {
      const double w = 2.0 * halfWorldDim.x,
                   h = 2.0 * halfWorldDim.y;

      v.x -= w * floor(v.x / w + 0.5);
      v.y -= h * floor(v.y / h + 0.5);
   }

   /*
    * Return the vector from p1 to p2.
    * All calculations involving the distance between particles must use this function.
    */
   inline rec2vector universe::displacement(const particle &p1, const particle &p2) const
   {
      rec2vector d = p2.pos - p1.pos;

      if (wrapEdges) wrap(d);

      return d;
   }

   /*
    * Calculate the gravitational force on p1 due to the
    * gravitational field interaction between p1 and p2.
    */
   inline pol2vector universe::gravForce(const particle &p1, const particle &p2)
   {
      pol2vector f = convToPol(displacement(p1, p2));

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
      const double     minDistance = 2.0 * particleRadius;
      const rec2vector d           = displacement(p1, p2);

      return fabs(d.x) < minDistance && fabs(d.y) < minDistance && magnitude(d) < minDistance;
   }
}

/*******************************************END*OF*FILE********************************************/

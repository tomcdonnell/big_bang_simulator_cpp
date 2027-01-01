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
#include <utility>
#include <vector>

// Class Definitions ///////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   using namespace TomsLibVector;

   class particle
   {
    public:
      rec2vector pos, vel;
      double     mass,             // (kg)
                 radius;           // (m)
      float      red, green, blue; // Range [0.0, 1.0].
      double     hue;              // (radians) Distinguishes the particle from others.
      double     spin;             // (kg m^2/s) Angular momentum of the particles that it absorbed.
                                   //   Not displayed, but released by a supernova.
      unsigned int nParts;         // Number of the original particles that it contains.

      // At most one of these is true.  See universe::evolveStars().
      bool       isStar,
                 isNeutronStar,
                 isBlackHole;

      double     age;              // Of a star, as a fraction of its lifetime.  Range [0.0, 1.0].

      // These are used only if isBlackHole is true.
      double     radiusPerKg,      // (m/kg) The radius of an event horizon is proportional to mass.
                 absorbedMass;     // (kg) Mass recently absorbed, which makes the gas around glow.
                                   //   Decreases with time (see glowHalfLife in "universe.cpp").
   };

   /*
    * The flash of light from a supernova.
    */
   class flash
   {
    public:
      rec2vector pos, vel;
      double     radius,     // (m)
                 growthRate, // (m/s)
                 brightness; // Range [0.0, 1.0].
   };

   /*
    * Two particles that are touching, or very nearly so.
    */
   class contact
   {
    public:
      unsigned int i, j;             // The particles.
      rec2vector   unit;             // Unit vector in the direction from i to j.
      double       maxApproachSpeed; // Speed at which they will just touch at the end of the step.
      double       push;             // (Ns) Impulse given to each particle to keep them apart.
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
         const double _G                 = 10.0  ,
         const int    _nParticles        = 100   ,
         const double _unitRadius        =  2.0  ,
         const double _reboundCoeff      =  0.0  ,
         const bool   _wrapEdges         = false ,
         const bool   _wrapGravity       = false ,
         const double _maxInitialV       =  1.0  ,
         const double _initialRotation   =  0.0  ,
         const double _centralMass       =  0.0  ,
         const bool   _accretion         = false ,
         const double _refreshPeriod     =  4.0  ,
         const double _gasDrag           =  0.0  ,
         const double _gasHalfLife       =  0.0  ,
         const double _minMass           =  1.0  ,
         const double _maxMass           =  1.0  ,
         const bool   _stellarEvolution  = false ,
         const bool   _showMasses        = true  ,
         const double _restingSpeed      =  1.0
      )
      :
      nParticles(_nParticles)        ,
      G(_G)                          ,
      unitRadius(_unitRadius)        ,
      minMass(_minMass)              ,
      maxMass(_maxMass)              ,
      maxInitialV(_maxInitialV)      ,
      initialRotation(_initialRotation),
      centralMass(_centralMass)      ,
      reboundCoeff(_reboundCoeff)    ,
      restingSpeed(_restingSpeed)    ,
      wrapEdges(_wrapEdges)          ,
      wrapGravity(_wrapGravity)      ,
      accretion(_accretion)          ,
      stellarEvolution(_stellarEvolution),
      showMasses(_showMasses)        ,
      refreshPeriod(_refreshPeriod)  ,
      gasDrag(_gasDrag)              ,
      gasHalfLife(_gasHalfLife)      ,
      gasLeft(1.0)                   ,
      nSteps(0)                      ,
      nSettledSteps(0)               ,
      nFadeOutSteps(0)               ,
      isEvolving(false)              ,
      absorptionsDue(0.0)            ,
      maxAcceleration(0.0)           ,
      previousTimeStep(0.0)          ,
      contactsTimeStep(0.0)
      {}

      // Average of the random initial masses given to particles.
      static double averageMass(double minMass, double maxMass);

      void setShape(double aspectRatio); // Must be called before init().
      void init(void);
      void draw(double metresPerPixel);
      void simulate(double timeStep);
      bool hasEnded(void) const; // If true, either init() should be called, or this deleted.

      rec2vector getHalfWorldDim(void)   const {return halfWorldDim  ;}
      double     getG(void)              const {return G             ;}
      int        getNParticles(void)     const {return nParticles    ;}
      double     getUnitRadius(void)     const {return unitRadius    ;}
      double     getMinMass(void)        const {return minMass       ;}
      double     getMaxMass(void)        const {return maxMass       ;}
      double     getMaxInitialV(void)    const {return maxInitialV   ;}
      double getInitialRotation(void)    const {return initialRotation;}
      double     getCentralMass(void)    const {return centralMass   ;}
      double     getReboundCoeff(void)   const {return reboundCoeff  ;}
      bool       getWrapEdges(void)      const {return wrapEdges     ;}
      bool       getWrapGravity(void)    const {return wrapGravity   ;}
      bool       getAccretion(void)      const {return accretion     ;}
      bool getStellarEvolution(void)     const {return stellarEvolution;}
      bool       getShowMasses(void)     const {return showMasses    ;}
      double     getRefreshPeriod(void)  const {return refreshPeriod ;}
      double     getGasDrag(void)        const {return gasDrag       ;}
      double     getGasHalfLife(void)    const {return gasHalfLife   ;}

      // OpenGL display lists firstDigitList to firstDigitList + 9 must draw the digits 0 to 9 before
      // draw() is called (see createDigits() in "main.cpp").
      enum {firstDigitList = 1};

    private:

      inline void                     wrap(rec2vector &) const;
      inline rec2vector       displacement(const particle &, const particle &) const;
      inline rec2vector             gravForce(const rec2vector &displacement, double massProduct,
                                                  double minDistance) const;
      inline rec2vector           copiesForce(const rec2vector &displacement) const;
      inline bool       detectParticleOverlap(const particle &, const particle &);

      int  nSubStepsNeeded(double timeStep);
      void findForces(void);
      void moveParticles(const double &timeStep);
      void applyGasDrag(double timeStep);

      void setRandomMasses(void);
      void addRotation(void);
      void addOrbitalMotion(void);
      void findCopiesForces(void);

      void findClosePairs(const std::vector<particle> &);
      void updateClosePairs(void);
      bool hasMovedFar(unsigned int i);

      double   radiusOfMass(double mass) const;
      particle newParticle(double mass) const;
      particle newCentralBody(double mass) const;
      void   mergeParticles(void);
      bool   replaceCentralBody
      (
         std::vector<particle> &particles,
         std::vector<bool>     &absorbed,
         unsigned int           i,
         unsigned int           j
      );
      bool   canOverlap(unsigned int i, unsigned int j);
      bool   overlappedEntirely(unsigned int i, unsigned int j);
      void   updateAfterAbsorption(const std::vector<bool> &absorbed);
      void   becomeBlackHole(particle &, double radiusPerKg) const;
      void   becomeRemnant(particle &, bool isHole);
      void   updateRadius(particle &) const;
      void   absorbParticle(particle &, const particle &);
      void   removeParticles(const std::vector<bool> &absorbed);

      void findClumps(std::vector<unsigned int> &clumps);
      void evolveStars(double timeStep);
      void chooseStars
      (
         const std::vector<unsigned int> &clumps,
         const std::vector<double>       &clumpMasses
      );
      void growStars(const std::vector<unsigned int> &clumps, double timeStep);
      void explodeStars(void);
      void explode(unsigned int i);
      void updateFlashes(double timeStep);

      void supportTouchingParticles(const double &timeStep);
      void resolveCollisions(void);
      void collideParticles(particle &, particle &);

      void   updateLifeCycle(void);
      double glowBrightness(const particle &);
      void   drawFlash(const flash &);
      void   drawParticle(const particle &, double metresPerPixel);
      void   drawMass(const particle &, double metresPerPixel);
      void   drawNumber(int n, const particle &, double size, double metresPerPixel);
      bool   isVisible(const particle &);
      bool   allVisibleInOneClump(void);
      double brightness(void);

      const unsigned int nParticles; // When the universe starts.  The number decreases if there is a
                                     // central body, or if accretion is true.

      const double
      G,                 // (Nm^2 / kg^2) universal gravitational constant.
                         //   Chosen arbitrarily, but for consistent velocities,
                         //   needs to be inv-proportional to nParticles
                         //   (fewer particles need stronger gravity).
      unitRadius    ,    // (m)  Radius of a particle with a mass of 1 kg (see also worldArea in
                         //        "universe.cpp").  All particles have the same density,
                         //        except black holes.
      minMass       ,    // (kg) The initial mass of every particle except the central body, if there
      maxMass       ,    // (kg)   is one, is random and between these (see randomMass() in
                         //        "universe.cpp").
      maxInitialV   ,    // (m/s)
      initialRotation,   // Rate at which all the particles initially rotate together about the
                         //   centre, as a fraction of the rate that would balance gravity.
                         //   Has no effect if wrapEdges is true (see addRotation()).
      centralMass   ,    // Initial mass of the central body (particle 0), as a
                         //   multiple of the total mass of the other particles (0.0 = none).
      reboundCoeff  ,    // Speed at which particles separate after a collision, as a fraction of
                         //   the speed at which they approached (1.0 = perfectly elastic,
                         //   0.0 = no rebound).
      restingSpeed;      // (m/s) Particles colliding slower than this do not rebound.

      const bool wrapEdges; // If true, opposite edges of the window are joined, so that a particle
                            // leaving through one edge returns through the opposite edge, and all
                            // distances are measured by the shortest route (across edges or not).

      const bool wrapGravity; // If true, and wrapEdges is true, gravity acts by every possible route
                              // instead of only the shortest (see copiesForce()).

      const bool accretion; // If true, particles pass into each other, unless they approach fast
                            // enough to rebound (see restingSpeed), and merge into one when the
                            // smaller is entirely inside the larger.

      const bool stellarEvolution; // If true, clumps that grow large enough become stars, which may
                                   // explode as supernovas (see evolveStars()).
      const bool showMasses;       // If true, black holes and heavy particles display their masses.

      const double refreshPeriod; // (minutes, real time) Time after which to start a new universe,
                                  // even if the visible particles have not settled into one clump.

      const double gasDrag; // (kg/s) Drag force on a particle with a mass of 1 kg, for each m/s of
                            // its velocity relative to the gas that orbits the central body.  Has no
                            // effect if there is no central body, or if wrapEdges is true.

      const double gasHalfLife; // (s) Simulated time in which the gas drag halves, as the gas
                                // disperses.  If 0.0, it never disperses.
      double       gasLeft;     // Fraction of the gas that has not yet dispersed.

      rec2vector halfWorldDim; // (m) Distances from the centre of the window to its edges.

      int
      nSteps,        // Number of steps simulated since the last call to init().
      nSettledSteps, // Number of steps for which all visible particles have been in one clump.
      nFadeOutSteps; // Number of steps since fading out began (0 if not fading out).

      bool   isEvolving;     // True if any star will explode, or is still absorbing its clump.
      std::vector<flash> flashes; // Of recent supernovas.

      double absorptionsDue; // Number of particles that each star can now absorb.

      std::vector<particle>
      pVectorOld, // Old array is always in consistent state (ie. no overlap).
      pVectorNew; // New array is used during simulation to ensure that all inconsistencies are
                  // removed before old becomes new and vice-versa.

      std::vector<rec2vector> forces;          // (N) Gravitational force on each particle, and the
      double                  maxAcceleration; //   greatest acceleration (m/s^2) due to these forces,
                                               //   when last calculated.

      double previousTimeStep; // Duration of the last (smaller) step simulated, or 0.0 if none.

      // Used only if wrapGravity is true.  Values of copiesForce() for a grid of displacements ranging
      // from -halfWorldDim to halfWorldDim, with nCopiesForcesIntervals intervals in each direction.
      enum {nCopiesForcesIntervals = 192};
      std::vector<rec2vector> copiesForces;
      rec2vector              copiesForcesScale; // Number of intervals per metre.

      // Pairs of particles (i, j) where i < j, in ascending order, that are close enough together
      // that they might touch.  All other pairs can be ignored when dealing with contacts, for as
      // long as no particle has moved far from its position when the pairs were found.
      std::vector<std::pair<unsigned int, unsigned int> > closePairs;
      std::vector<rec2vector>                             closePairsPos;

      // Contacts supported in the previous time step, in ascending order of (i, j).
      std::vector<contact> contacts;
      double               contactsTimeStep;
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
    * Particles are never more than slightly outside the window if wrapEdges is true, so one width
    * and height is the most that need be added.  (This is much faster than calling wrap().)
    */
   inline rec2vector universe::displacement(const particle &p1, const particle &p2) const
   {
      rec2vector d = p2.pos - p1.pos;

      if (wrapEdges)
      {
              if (d.x >  halfWorldDim.x) d.x -= 2.0 * halfWorldDim.x;
         else if (d.x < -halfWorldDim.x) d.x += 2.0 * halfWorldDim.x;

              if (d.y >  halfWorldDim.y) d.y -= 2.0 * halfWorldDim.y;
         else if (d.y < -halfWorldDim.y) d.y += 2.0 * halfWorldDim.y;
      }

      return d;
   }

   /*
    * Calculate the gravitational force on a particle due to the gravitational field interaction
    * between it and another particle, given the vector from the first particle to the second, and
    * the product of their masses.  The force on the second particle is equal and opposite.
    */
   inline rec2vector universe::gravForce
   (
      const rec2vector &displacement, double massProduct, double minDistance
   )
   const
   {
      const double d = magnitude(displacement);

      if (d == 0.0) return rec2vector(0.0, 0.0); // There is no direction in which to act.

      // Particles cannot be closer than touching, so limit r to prevent enormous forces should
      // they overlap slightly.
      const double r = std::max(d, minDistance);

      // The magnitude of the force is (G * massProduct) / (r * r).
      return displacement * ((G * massProduct) / (r * r * d));
   }

   /*
    * If wrapGravity is true, a particle is attracted to another not only by the shortest route, but
    * by every route that crosses the edges of the window any number of times.  This is the same as if
    * the window were surrounded by endless copies of itself.  Return the total force, for each
    * kg^2 of the product of their masses, due to all the copies of the other particle except the
    * nearest, given the shortest displacement to it.
    * This varies smoothly, so can be found accurately from the nearest values in the grid.
    */
   inline rec2vector universe::copiesForce(const rec2vector &displacement) const
   {
      const int    n = nCopiesForcesIntervals;
      const double x = (displacement.x + halfWorldDim.x) * copiesForcesScale.x,
                   y = (displacement.y + halfWorldDim.y) * copiesForcesScale.y;
      const int    i = std::max(0, std::min((int)x, n - 1)),
                   j = std::max(0, std::min((int)y, n - 1));
      const double u = x - i,
                   v = y - j;

      // Find the weighted mean of the values at the four corners of the grid square.
      const rec2vector *f1  = &copiesForces[j * (n + 1) + i],
                       *f2  = f1 + n + 1;
      const double      w11 = (1.0 - u) * (1.0 - v), w12 = u * (1.0 - v),
                        w21 = (1.0 - u) *        v , w22 = u *        v ;

      return rec2vector
      (
         w11 * f1[0].x + w12 * f1[1].x + w21 * f2[0].x + w22 * f2[1].x,
         w11 * f1[0].y + w12 * f1[1].y + w21 * f2[0].y + w22 * f2[1].y
      );
   }

   /*
    * Detect overlap between particles p1 & p2.
    */
   inline bool universe::detectParticleOverlap(const particle &p1, const particle &p2)
   {
      const double     minDistance = p1.radius + p2.radius;
      const rec2vector d           = displacement(p1, p2);

      return fabs(d.x) < minDistance && fabs(d.y) < minDistance && magnitude(d) < minDistance;
   }
}

/*******************************************END*OF*FILE********************************************/

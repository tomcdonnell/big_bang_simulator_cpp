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

#include "gravity_grid.h"

#include "lib_tom_cpp/vector.h"

#include <algorithm>
#include <fstream>
#include <utility>
#include <vector>

// Class Definitions ///////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   using namespace TomsLibVector;

   struct colour
   {
      double red, green, blue; // Range [0.0, 1.0].
   };

   class particle
   {
    public:
      rec2vector pos, vel;
      double     mass,             // (kg)
                 radius;           // (m)
      float      red, green, blue; // Range [0.0, 1.0].
      double     colourPosition;   // Determines its colour as a planet (see colourOfPlanet() in
                                   //   "universe.cpp").  Range [0.0, 1.0].
      double     spin;             // (kg m^2/s) Angular momentum of the particles that it absorbed.
                                   //   Not displayed, but released by a supernova.
      unsigned int nParts;         // Number of the original particles that it contains.

      // At most one of these is true.  See universe::evolveStars().
      bool       isStar,
                 isNeutronStar,
                 isBlackHole;

      double     age;              // Of a star, as a fraction of its lifetime.  Range [0.0, 1.0].

      // This is used only if isBlackHole is true.
      double     absorbedMass;     // (kg) Mass recently absorbed, which makes the gas around glow.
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
    * Working space for calculating the gravity between one particle and each of the n others.  Each
    * quantity has an array of its own, so that the processor can calculate two at once.
    */
   class gravityData
   {
    public:
      gravityData(int n): dx(n), dy(n), strengths(n), us(n), vs(n), corners(n) {}

      std::vector<double> dx, dy,    // (m) Displacement to each of the others.
                          strengths, // (N/m) Force / distance.
                          us, vs;    // Position within a grid square (see sumGravityOfCopies()).
      std::vector<int>    corners;   // Index of one corner of that grid square.
   };

   /*
    * The part of a particle needed by findClosePairs(), which sorts them from left to right.
    */
   class sweepItem
   {
    public:
      rec2vector   pos;
      double       radius,  // (m)
                   sortedX; // (m) The x coordinate, wrapped if necessary to be inside the window.
      unsigned int index;   // Index of the particle.

      bool operator<(const sweepItem &item) const {return sortedX < item.sortedX;}
   };

   /*
    * The part of a particle needed to detect overlaps.  Used by resolveCollisions().
    */
   class outline
   {
    public:
      rec2vector pos;
      double     radius;   // (m)
      int        lastMove; // The pass in which it was last moved, or -1 if it has not been.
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
    * A contact, with the other data needed by adjustPushes().
    */
   class support
   {
    public:
      unsigned int i, j;             // Indices of the velocities of the particles.
      rec2vector   unit;             // These are as in class contact.
      double       maxApproachSpeed,
                   push,
                   inverseMass1,     // (1/kg)
                   inverseMass2,
                   effectiveMass;    // (kg) Push / change in relative velocity.
      unsigned int contactIndex;
   };

   /*
    * The contacts of a clump of touching particles.  Used by adjustPushes().
    */
   class supportClump
   {
    public:
      supportClump(void):
         firstParticle(0), nParticles(0), firstSupport(0), nContacts(0), nPasses(0),
         isConsistent(false), isSteady(false)
      {}

      unsigned int firstParticle, // Index of the first particle.
                   nParticles,
                   firstSupport,  // Index of the first contact.
                   nContacts;
      int          nPasses;       // Number made so far.
      bool         isConsistent,  // True if the last pass made no significant change.
                   isSteady;      // True if it made no change at all, so neither would any other.

      // The largest is first.
      bool operator<(const supportClump &c) const
      {
         return nContacts > c.nContacts;
      }
   };

   /*
    *
    */
   class universe
   {
    public:

      /*
       * Constructor.
       *
       * The default G is that for which the gravitational constant displayed in the settings
       * window, which is for a total mass of 100 kg, is 1.  It must be changed if the default
       * number of particles or range of masses is.
       */
      universe
      (
         const double _G                 = 100.0 / (1000.0 * averageMass(1.0, 20.0)),
         const int    _nParticles        = 1000  ,
         const double _unitRadius        =  2.0  ,
         const double _reboundCoeff      =  0.1  ,
         const bool   _wrapEdges         = true  ,
         const bool   _wrapGravity       = true  ,
         const double _maxInitialV       =  0.0  ,
         const double _initialRotation   =  0.0  ,
         const double _centralMass       =  0.0  ,
         const bool   _accretion         = false ,
         const double _refreshPeriod     =  5.0  ,
         const double _gasDrag           =  0.0  ,
         const double _gasHalfLife       =  0.0  ,
         const double _minMass           =  1.0  ,
         const double _maxMass           = 20.0  ,
         const bool   _stellarEvolution  = true  ,
         const bool   _showMasses        = false ,
         const bool   _galaxy            = false ,
         const int    _galaxyType        =  3    ,
         const double _restingSpeed      =  1.0
      )
      :
      nParticles(_nParticles)        ,
      G(_G)                          ,
      unitRadius(_unitRadius)        ,
      minMass(_minMass)              ,
      maxMass(_maxMass)              ,
      maxInitialV((_galaxy)? 0.0: _maxInitialV),
      initialRotation(_initialRotation),
      centralMass((_galaxy)? galaxyCentralMass(): _centralMass),
      reboundCoeff(_reboundCoeff)    ,
      restingSpeed(_restingSpeed)    ,
      wrapEdges(_wrapEdges && !_galaxy),
      wrapGravity(_wrapGravity)      ,
      accretion(_accretion && !_galaxy),
      stellarEvolution(_stellarEvolution && !_galaxy),
      showMasses(_showMasses)        ,
      galaxy(_galaxy)                ,
      galaxyType(_galaxyType)        ,
      refreshPeriod(_refreshPeriod)  ,
      gasDrag(_gasDrag)              ,
      gasHalfLife((_galaxy)? 0.0: _gasHalfLife),
      gasLeft(1.0)                   ,
      nSteps(0)                      ,
      nSettledSteps(0)               ,
      nFadeOutSteps(0)               ,
      isEvolving(false)              ,
      absorptionsDue(0.0)            ,
      maxAcceleration(0.0)           ,
      previousTimeStep(0.0)          ,
      contactsTimeStep(0.0)          ,
      galaxyRadius(0.0)              ,
      haloCoreRadius(0.0)            ,
      haloSpeedSquared(0.0)          ,
      bulgeCoreRadius(0.0)           ,
      unseenBulgeMass(0.0)           ,
      minGravityDistance(0.0)        ,
      nBulgeParticles(0)
      {}

      // Average of the random initial masses given to particles.
      static double averageMass(double minMass, double maxMass);

      // The value of centralMass for every galaxy.
      static double galaxyCentralMass(void) {return 0.05;}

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
      bool       getGalaxy(void)         const {return galaxy        ;}
      int        getGalaxyType(void)     const {return galaxyType    ;}
      double     getRefreshPeriod(void)  const {return refreshPeriod ;}
      double     getGasDrag(void)        const {return gasDrag       ;}
      double     getGasHalfLife(void)    const {return gasHalfLife   ;}

      // OpenGL display lists, numbered consecutively from firstCharList, must draw the characters
      // from firstChar to lastChar before draw() is called (see createCharacters() in "main.cpp").
      enum {firstCharList = 1, firstChar = '.', lastChar = 'k'};

    private:

      inline void                     wrap(rec2vector &) const;
      inline rec2vector       displacement(const particle &, const particle &) const;
      inline rec2vector       displacement(const rec2vector &, const rec2vector &) const;
      inline rec2vector             gravForce(const rec2vector &displacement, double massProduct,
                                                  double minDistance) const;
      inline bool       detectParticleOverlap(const particle &, const particle &);
      inline bool             outlinesOverlap(const outline &, const outline &) const;
      static inline bool         isCloserThan(double distance, const rec2vector &);

      int  nSubStepsNeeded(double timeStep);
      void findGravity(int i, gravityData &) const;
      void findForces(void);
      void findPairForces(void);
      void findGalaxyForces(void);
      rec2vector sumGravity(int i, const gravityData &) const;
      rec2vector sumGravityOfCopies(int i, gravityData &) const;
      void moveParticles(const double &timeStep);
      void applyGasDrag(double timeStep);

      int  columnOfX(double x) const;
      bool isFree
      (
         const outline &, const std::vector<std::vector<outline> > &columns, double maxRadius
      )
      const;
      void setRandomMasses(void);
      void addRotation(void);
      void addOrbitalMotion(void);
      void findCopiesForces(void);

      void       createHalo(double visibleMass);
      bool       isInBulge(unsigned int i) const {return i >= 1 && i <= nBulgeParticles;}
      rec2vector randomGalaxyPosition(bool inBulge) const;
      colour     randomGalaxyColour(const rec2vector &pos, bool inBulge) const;
      void       addGalaxyRotation(void);
      void       addBulgeMotion(const std::vector<std::pair<double, unsigned int> > &distances);
      double     unseenPull(double distance) const;
      double     orbitalSpeed(double distance, double innerMass) const;
      void       sortByDistance(std::vector<std::pair<double, unsigned int> > &distances) const;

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
      void   becomeBlackHole(particle &) const;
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
      void adjustPushes(void);
      void findSupportClumps
      (
         std::vector<support> &, std::vector<supportClump> &, std::vector<unsigned int> &order
      )
      const;
      static void beginSupport
      (
         const std::vector<support> &, const supportClump &, std::vector<rec2vector> &velocities
      );
      static void makePass
      (
         std::vector<support> &, supportClump &, std::vector<rec2vector> &velocities
      );
      void resolveCollisions(void);
      void collideParticles(particle &, particle &);

      void   updateLifeCycle(void);
      double glowBrightness(const particle &);
      void   drawFlash(const flash &);
      void   drawParticle(const particle &, double metresPerPixel);
      void   drawMass(const particle &, double metresPerPixel);
      void   drawGalaxy(double metresPerPixel);
      void   drawPoints(double diameter, double light);
      void   drawNumber(const char *text, const particle &, double size, double metresPerPixel);
      bool   isVisible(const particle &);
      bool   allVisibleInOneClump(void);
      double brightness(void);

      const unsigned int nParticles; // When the universe starts, if there is room for them all.
                                     // The number decreases if there is a central body, or if
                                     // accretion is true.

      double G; // (Nm^2 / kg^2) universal gravitational constant.
                //   Chosen arbitrarily, but for consistent velocities, needs to be inv-proportional
                //   to nParticles (fewer particles need stronger gravity).

      const double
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
                              // instead of only the shortest (see sumGravityOfCopies()).

      const bool accretion; // If true, particles pass into each other, unless they approach fast
                            // enough to rebound (see restingSpeed), and merge into one when the
                            // smaller is entirely inside the larger.

      const bool stellarEvolution; // If true, clumps that grow large enough become stars, which may
                                   // explode as supernovas (see evolveStars()).
      const bool showMasses;       // If true, black holes and heavy particles display their masses.

      const bool galaxy; // If true, each particle stands for many stars, so that particles pass
                         // through each other, and they begin as a rotating disc inside a halo of
                         // dark matter (see createHalo()).  Takes the place of the settings that
                         // would conflict with this.
      const int  galaxyType; // 0 to 3, for S0, Sa, Sb and Sc.  See galaxyTypes[] in "universe.cpp".

      const double refreshPeriod; // (minutes, real time) Time after which to start a new universe,
                                  // even if the visible particles have not settled into one clump.

      double gasDrag;       // (kg/s) Drag force on a particle with a mass of 1 kg, for each m/s of
                            // its velocity relative to the gas that orbits the central body.  Has no
                            // effect if there is no central body, or if wrapEdges is true.
                            // Calculated by addGalaxyRotation() if galaxy is true.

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

      // Copies of data from the OLD array, for use by findPairForces().
      std::vector<double> positionsX, positionsY, masses, radii;

      double previousTimeStep; // Duration of the last (smaller) step simulated, or 0.0 if none.

      // Used only if wrapGravity is true.  For each of a grid of displacements between two particles,
      // the total force on one, for each kg^2 of the product of their masses, due to all the copies
      // of the other except the nearest (see sumGravityOfCopies()).  The displacements range from
      // -halfWorldDim to halfWorldDim, with nCopiesForcesIntervals intervals in each direction.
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

      // These are 0.0 unless galaxy is true (see createHalo()).
      double galaxyRadius,       // (m) Greatest initial distance of a particle from the centre.
             haloCoreRadius,     // (m) Most of the increase in the halo's pull is within this.
             haloSpeedSquared,   // (m^2/s^2) For orbits far from the centre, due to the halo alone.
             bulgeCoreRadius,    // (m) As for haloCoreRadius.
             unseenBulgeMass,    // (kg) Mass of the part of the bulge that has no particles.
             minGravityDistance; // (m) Gravity between particles closer than this is as if they were
                                 //   this far apart, since each is a group of stars, not a point.

      gravityGrid grid; // Used by findGalaxyForces().

      unsigned int nBulgeParticles; // These follow the central black hole in the arrays.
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
      return displacement(p1.pos, p2.pos);
   }

   /*
    * As above, given only the positions of the particles.
    */
   inline rec2vector universe::displacement(const rec2vector &pos1, const rec2vector &pos2) const
   {
      rec2vector d = pos2 - pos1;

      if (wrapEdges)
      {
         if      (d.x >  halfWorldDim.x) d.x -= 2.0 * halfWorldDim.x;
         else if (d.x < -halfWorldDim.x) d.x += 2.0 * halfWorldDim.x;

         if      (d.y >  halfWorldDim.y) d.y -= 2.0 * halfWorldDim.y;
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
    * Detect overlap between particles p1 & p2.
    */
   inline bool universe::detectParticleOverlap(const particle &p1, const particle &p2)
   {
      return isCloserThan(p1.radius + p2.radius, displacement(p1.pos, p2.pos));
   }

   /*
    * As above, given only the outlines of the particles.
    */
   inline bool universe::outlinesOverlap(const outline &o1, const outline &o2) const
   {
      return isCloserThan(o1.radius + o2.radius, displacement(o1.pos, o2.pos));
   }

   /*
    * Return true if the length of displacement d is less than distance.
    */
   inline bool universe::isCloserThan(double distance, const rec2vector &d)
   {
      // Calculate the exact length only if it is not clearly too great, as square roots are slow.
      return d.x * d.x + d.y * d.y < 1.000001 * distance * distance && magnitude(d) < distance;
   }
}

/*******************************************END*OF*FILE********************************************/

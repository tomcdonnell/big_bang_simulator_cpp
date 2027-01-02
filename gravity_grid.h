/**************************************************************************************************\
*
* "gravity_grid.h" - Class for calculating the gravity between very many particles quickly
*
*         Author - Tom McDonnell 2027
*
\**************************************************************************************************/

#ifndef GRAVITY_GRID_H
#define GRAVITY_GRID_H

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "lib_tom_cpp/vector.h"

#include <complex>
#include <vector>

// Class Definitions ///////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   using TomsLibVector::rec2vector;

   /*
    * Calculates the gravity between particles that are inside a square region.
    *
    * The mass of the particles is shared between the nearest points of a grid, and the gravity due
    * to all the points is found at each of them.  That at each particle is then found from the
    * nearest points.  The time needed is almost independent of the number of particles, whereas the
    * time needed to consider every pair of particles is proportional to the square of that number.
    *
    * This is accurate only if the strength of gravity varies little between neighbouring points.
    * The points must therefore be much closer together than minDistance, which is the distance
    * within which gravity does not become any stronger.
    */
   class gravityGrid
   {
    public:

      gravityGrid(void): halfWidth(0.0), minDistance(0.0), spacing(0.0) {}

      // The region is centred on the origin.  This does nothing if neither value has changed.
      void setShape(double halfWidth, double minDistance);

      bool contains(double x, double y) const
      {
         return x >= -halfWidth && x < halfWidth && y >= -halfWidth && y < halfWidth;
      }

      // Call addMass() for each particle, then findGravity(), then gravityAt() for each particle.
      // All positions must be inside the region.
      void       clear(void);
      void       addMass(double x, double y, double mass);
      void       findGravity(int nThreads);
      rec2vector gravityAt(double x, double y) const; // (kg/m^2) Multiply by G for acceleration.

    private:

      typedef std::complex<double> complex;

      // The transforms treat the grid as if it were surrounded by copies of itself.  Only a quarter
      // of the grid is used for the region, so that no copy is close enough to have any effect.
      // (The size must be a power of two.)
      enum {size = 256, usedSize = size / 2};

      struct cell
      {
         int    i;              // Index of the point at the corner that is nearest to (-x, -y).
         double weights[2][2];  // Of the points at the corners, indexed by row and then column.
      };

      cell findCell(double x, double y) const;
      void transform(std::vector<complex> &, int nThreads) const;
      void transformLine(complex line[size]) const;

      double halfWidth,   // (m)
             minDistance, // (m)
             spacing;     // (m) Distance between neighbouring points.

      std::vector<complex> values, // First the mass at each point (kg), and then the gravity.
                           pull,   // The transform of the gravity due to a mass of 1 kg.
                           roots;  // exp(-2 * pi * i * k / size) for each k.
   };
}

#endif

/*******************************************END*OF*FILE********************************************/

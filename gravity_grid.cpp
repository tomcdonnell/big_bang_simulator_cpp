/**************************************************************************************************\
*
* "gravity_grid.cpp" - Member function definitions for class gravityGrid ("gravity_grid.h")
*
*         Author - Tom McDonnell 2027
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "gravity_grid.h"

#include <algorithm>

#include <math.h>

// Member Function Definitions /////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Calculate everything that does not depend on the positions of the particles.
    */
   void gravityGrid::setShape(double _halfWidth, double _minDistance)
   {
      if (halfWidth == _halfWidth && minDistance == _minDistance) return;

      halfWidth   = _halfWidth;
      minDistance = _minDistance;
      spacing     = 2.0 * halfWidth / (usedSize - 1);

      roots.resize(size);

      for (int k = 0; k < size; ++k) roots[k] = std::polar(1.0, -2.0 * M_PI * k / size);

      pull.assign(size * size, complex(0.0, 0.0));

      // Find the gravity at each displacement from a mass of 1 kg.  Its x and y components are the
      // real and imaginary parts.  Negative displacements are at the far side of the grid.
      for (int row = 1 - usedSize; row < usedSize; ++row)
      {
         for (int col = 1 - usedSize; col < usedSize; ++col)
         {
            const double x = col * spacing,
                         y = row * spacing,
                         d = sqrt(x * x + y * y),
                         r = std::max(d, minDistance);

            if (d == 0.0) continue; // There is no direction in which to act.

            pull[((row + size) % size) * size + (col + size) % size] =
               -complex(x, y) / (r * r * d);
         }
      }

      transform(pull, 1);
   }

   /*
    *
    */
   void gravityGrid::clear(void)
   {
      values.assign(size * size, complex(0.0, 0.0));
   }

   /*
    * Share the mass between the four nearest points, with most given to the nearest.
    */
   void gravityGrid::addMass(double x, double y, double mass)
   {
      const cell c = findCell(x, y);

      for (int row = 0; row < 2; ++row)
      {
         for (int col = 0; col < 2; ++col)
         {
            values[c.i + row * size + col] += mass * c.weights[row][col];
         }
      }
   }

   /*
    * Replace the mass at each point with the gravity due to the mass at all the points.
    *
    * The gravity is the sum, over all the points, of the mass at each multiplied by the pull at the
    * displacement from it.  Such a sum is a convolution, and the Fourier transform of a convolution
    * of two functions is the product of their transforms.
    */
   void gravityGrid::findGravity(int nThreads)
   {
      transform(values, nThreads);

      // The transform of the conjugate of a transform is the conjugate of the original grid,
      // multiplied by the number of points, so there is no need for an inverse transform.
      // (The * operator for complex numbers would be slower, as it allows for infinities.)
      const double scale = 1.0 / (size * size);

      for (int i = 0; i < size * size; ++i)
      {
         const complex a = values[i],
                       b = pull[i];

         values[i] = complex
         (
             (a.real() * b.real() - a.imag() * b.imag()) * scale,
            -(a.real() * b.imag() + a.imag() * b.real()) * scale
         );
      }

      transform(values, nThreads);
   }

   /*
    * Return the average of the gravity at the four nearest points, with the same weights as are
    * used to share mass.  The forces between any two particles are therefore equal and opposite, and
    * a particle exerts no force on itself.
    */
   rec2vector gravityGrid::gravityAt(double x, double y) const
   {
      const cell c = findCell(x, y);
      rec2vector sum(0.0, 0.0);

      for (int row = 0; row < 2; ++row)
      {
         for (int col = 0; col < 2; ++col)
         {
            const complex &value = values[c.i + row * size + col];

            // (See findGravity() for why this is the conjugate.)
            sum += rec2vector(value.real(), -value.imag()) * c.weights[row][col];
         }
      }

      return sum;
   }

   /*
    * Find the four points that surround a position inside the region.
    */
   gravityGrid::cell gravityGrid::findCell(double x, double y) const
   {
      const double column = (x + halfWidth) / spacing,
                   row    = (y + halfWidth) / spacing;

      // The limits are needed only in case of a rounding error at the edge of the region.
      const int i = std::min((int)column, usedSize - 2),
                j = std::min((int)row   , usedSize - 2);

      const double u = column - i,
                   v = row    - j;

      const cell c =
      {
         j * size + i, {{(1.0 - u) * (1.0 - v), u * (1.0 - v)}, {(1.0 - u) * v, u * v}}
      };

      return c;
   }

   /*
    * Replace the grid with its Fourier transform.  This is done by transforming every row, and then
    * every column.  The result does not depend on nThreads.
    */
   void gravityGrid::transform(std::vector<complex> &grid, int nThreads) const
   {
      const int nColumns = 8; // Number to copy at a time, as neighbours are together in memory.

      #pragma omp parallel num_threads(nThreads)
      {
         std::vector<complex> lines(nColumns * size);

         #pragma omp for
         for (int row = 0; row < size; ++row) transformLine(&grid[row * size]);

         #pragma omp for
         for (int first = 0; first < size; first += nColumns)
         {
            for (int row = 0; row < size; ++row)
            {
               for (int k = 0; k < nColumns; ++k)
               {
                  lines[k * size + row] = grid[row * size + first + k];
               }
            }

            for (int k = 0; k < nColumns; ++k) transformLine(&lines[k * size]);

            for (int row = 0; row < size; ++row)
            {
               for (int k = 0; k < nColumns; ++k)
               {
                  grid[row * size + first + k] = lines[k * size + row];
               }
            }
         }
      }
   }

   /*
    * Replace a row or column with its Fourier transform, by the fast method of Cooley and Tukey
    * (1965).  The transform of a line is found from those of its even and odd numbered values, which
    * are found in the same way.
    */
   void gravityGrid::transformLine(complex line[size]) const
   {
      // Put the values in the order of their numbers with the binary digits reversed, so that the
      // even numbered ones are in the first half, and so on within each half.
      for (int i = 1, j = 0; i < size; ++i)
      {
         int bit = size / 2;

         for (; (j & bit) != 0; bit /= 2) j ^= bit;

         j ^= bit;

         if (i < j) std::swap(line[i], line[j]);
      }

      // Combine pairs of transforms of length half, until there is just one.
      for (int half = 1; half < size; half *= 2)
      {
         const int rootStep = size / (2 * half);

         for (int start = 0; start < size; start += 2 * half)
         {
            for (int k = 0; k < half; ++k)
            {
               complex      &even = line[start + k],
                            &odd  = line[start + k + half];
               const complex root = roots[k * rootStep],
                             a    = even,
                             b
                             (
                                odd.real() * root.real() - odd.imag() * root.imag(),
                                odd.real() * root.imag() + odd.imag() * root.real()
                             );

               even = a + b;
               odd  = a - b;
            }
         }
      }
   }
}

/*******************************************END*OF*FILE********************************************/

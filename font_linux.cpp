/**************************************************************************************************\
*
* "font_linux.cpp" - Creates the characters used to draw numbers (Linux version).
*
*           Author - Tom McDonnell 2026
*
\**************************************************************************************************/

// Includes ////////////////////////////////////////////////////////////////////////////////////////

#include "font_linux.h"

#include "universe.h"

#include <GL/gl.h>

#include <fontconfig/fontconfig.h>

#include <ft2build.h>
#include FT_FREETYPE_H
#include FT_OUTLINE_H

#include <algorithm>
#include <string>
#include <vector>

// File Scope Type Definitions and Function Declarations ///////////////////////////////////////////

namespace
{
   using namespace bigBang;

   // Width of a digit in the characters created by Windows, with which those created here must
   // agree (see digitWidth in "universe.cpp").
   const double digitWidth = 0.498;

   const int nLinesPerCurve = 6;

   struct point
   {
      point(double _x, double _y): x(_x), y(_y) {}

      double x, y;
   };

   /*
    * Part of the outline of a character.  Point a is never above point b.
    */
   struct line
   {
      line(const point &p, const point &q): a((p.y < q.y)? p: q), b((p.y < q.y)? q: p) {}

      double xAt(double y) const {return a.x + (b.x - a.x) * (y - a.y) / (b.y - a.y);}

      point a, b;
   };

   /*
    * The outline of a character, as it is being read from the font.
    */
   struct glyphOutline
   {
      glyphOutline(void): position(0.0, 0.0) {}

      void lineTo(const point &p)
      {
         if (p.y != position.y) lines.push_back(line(position, p)); // Level lines are not needed.
         position = p;
      }

      point             position;
      std::vector<line> lines;
   };

   std::string findFont(void);

   int moveTo(const FT_Vector *, void *);
   int lineTo(const FT_Vector *, void *);
   int conicTo(const FT_Vector *, const FT_Vector *, void *);
   int cubicTo(const FT_Vector *, const FT_Vector *, const FT_Vector *, void *);

   void drawOutline(const std::vector<line> &, double scale);
}

// Function Definitions ////////////////////////////////////////////////////////////////////////////

namespace bigBang
{
   /*
    * Create the display lists that universe::draw() uses to draw numbers.
    * The characters are filled shapes, so they can be drawn at any size.
    * If no font can be found, no numbers are drawn.
    */
   void createCharacters(void)
   {
      FT_Library library;
      FT_Face    face;

      if (FT_Init_FreeType(&library) != 0) return;

      if (FT_New_Face(library, findFont().c_str(), 0, &face) == 0)
      {
         FT_Outline_Funcs functions = {moveTo, lineTo, conicTo, cubicTo, 0, 0};

         if (FT_Load_Char(face, '0', FT_LOAD_NO_SCALE) == 0 && face->glyph->metrics.horiAdvance > 0)
         {
            const double scale = digitWidth / face->glyph->metrics.horiAdvance;

            for (int c = universe::firstChar; c <= universe::lastChar; ++c)
            {
               if (FT_Load_Char(face, c, FT_LOAD_NO_SCALE) != 0) continue;

               glyphOutline o;
               FT_Outline_Decompose(&face->glyph->outline, &functions, &o);

               glNewList(universe::firstCharList + c - universe::firstChar, GL_COMPILE);
               drawOutline(o.lines, scale);

               // Move to where the next character begins.
               glTranslated(scale * face->glyph->metrics.horiAdvance, 0.0, 0.0);

               glEndList();
            }
         }

         FT_Done_Face(face);
      }

      FT_Done_FreeType(library);
   }
}

// File Scope Function Definitions /////////////////////////////////////////////////////////////////

namespace
{
   /*
    * Return the filename of the installed font that is most like the one used in Windows.
    */
   std::string findFont(void)
   {
      std::string filename;
      FcPattern  *wanted = FcNameParse((const FcChar8 *)"Arial:bold:scalable=true");

      FcConfigSubstitute(NULL, wanted, FcMatchPattern);
      FcDefaultSubstitute(wanted);

      FcResult   result;
      FcPattern *found = FcFontMatch(NULL, wanted, &result);

      if (found != NULL)
      {
         FcChar8 *name;

         if (FcPatternGetString(found, FC_FILE, 0, &name) == FcResultMatch)
         {
            filename = (const char *)name;
         }

         FcPatternDestroy(found);
      }

      FcPatternDestroy(wanted);

      return filename;
   }

   /*
    * The following four functions are called by FT_Outline_Decompose() for each part of an outline.
    * Curves are replaced by short lines.
    */
   int moveTo(const FT_Vector *p, void *o)
   {
      ((glyphOutline *)o)->position = point(p->x, p->y);
      return 0;
   }

   int lineTo(const FT_Vector *p, void *o)
   {
      ((glyphOutline *)o)->lineTo(point(p->x, p->y));
      return 0;
   }

   int conicTo(const FT_Vector *c, const FT_Vector *p, void *o)
   {
      const point start = ((glyphOutline *)o)->position;

      for (int i = 1; i <= nLinesPerCurve; ++i)
      {
         const double t = (double)i / nLinesPerCurve,
                      s = 1.0 - t;

         ((glyphOutline *)o)->lineTo
         (
            point
            (
               s * s * start.x + 2.0 * s * t * c->x + t * t * p->x,
               s * s * start.y + 2.0 * s * t * c->y + t * t * p->y
            )
         );
      }

      return 0;
   }

   int cubicTo(const FT_Vector *c1, const FT_Vector *c2, const FT_Vector *p, void *o)
   {
      const point start = ((glyphOutline *)o)->position;

      for (int i = 1; i <= nLinesPerCurve; ++i)
      {
         const double t = (double)i / nLinesPerCurve,
                      s = 1.0 - t,
                      a = s * s * s,
                      b = 3.0 * s * s * t,
                      c = 3.0 * s * t * t,
                      d = t * t * t;

         ((glyphOutline *)o)->lineTo
         (
            point
            (
               a * start.x + b * c1->x + c * c2->x + d * p->x,
               a * start.y + b * c1->y + c * c2->y + d * p->y
            )
         );
      }

      return 0;
   }

   /*
    * Return true if line i is to the left of line j, where both cross the same level.
    */
   struct isLeftOf
   {
      isLeftOf(double _y): y(_y) {}

      bool operator()(const line *i, const line *j) const {return i->xAt(y) < j->xAt(y);}

      double y;
   };

   /*
    * Fill the space inside an outline.
    * It is divided into level strips at the height of every point, so that no line begins or ends
    * inside a strip.  In each strip, the spaces between alternate pairs of lines are inside.
    */
   void drawOutline(const std::vector<line> &lines, double scale)
   {
      std::vector<double> levels;

      for (unsigned int i = 0; i < lines.size(); ++i)
      {
         levels.push_back(lines[i].a.y);
         levels.push_back(lines[i].b.y);
      }

      std::sort(levels.begin(), levels.end());
      levels.erase(std::unique(levels.begin(), levels.end()), levels.end());

      glBegin(GL_QUADS);

      for (unsigned int i = 0; i + 1 < levels.size(); ++i)
      {
         const double bottom = levels[i],
                      top    = levels[i + 1];

         std::vector<const line *> crossing;

         for (unsigned int j = 0; j < lines.size(); ++j)
         {
            if (lines[j].a.y <= bottom && lines[j].b.y >= top) crossing.push_back(&lines[j]);
         }

         std::sort(crossing.begin(), crossing.end(), isLeftOf((bottom + top) / 2.0));

         for (unsigned int j = 0; j + 1 < crossing.size(); j += 2)
         {
            glVertex2d(scale * crossing[j    ]->xAt(bottom), scale * bottom);
            glVertex2d(scale * crossing[j + 1]->xAt(bottom), scale * bottom);
            glVertex2d(scale * crossing[j + 1]->xAt(top   ), scale * top   );
            glVertex2d(scale * crossing[j    ]->xAt(top   ), scale * top   );
         }
      }

      glEnd();
   }
}

/*******************************************END*OF*FILE********************************************/
